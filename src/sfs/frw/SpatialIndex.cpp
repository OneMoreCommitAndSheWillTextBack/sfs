#include "SpatialIndex.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace sfs::frw {

double signed_linf_dist(Point3D p, const Box3D& box) {
  const double dx = std::max(box.xl - p.x, p.x - box.xr);
  const double dy = std::max(box.yl - p.y, p.y - box.yr);
  const double dz = std::max(box.zl - p.z, p.z - box.zr);
  return std::max({dx, dy, dz});
}

SpatialIndex3D::SpatialIndex3D(const Scene3D& scene,
                               bool ground_bottom,
                               double kill_radius_factor)
    : _ground_bottom(ground_bottom) {
  double min_x = std::numeric_limits<double>::infinity();
  double max_x = -std::numeric_limits<double>::infinity();
  double min_y = std::numeric_limits<double>::infinity();
  double max_y = -std::numeric_limits<double>::infinity();
  double min_z = std::numeric_limits<double>::infinity();
  double max_z = -std::numeric_limits<double>::infinity();
  double gnd_z = std::numeric_limits<double>::infinity();

  for (const DielectricLayer& layer : scene.dielectric_layers) {
    gnd_z = std::min(gnd_z, layer.z0);
    min_z = std::min(min_z, layer.z0);
    max_z = std::max(max_z, layer.z1);
  }

  const int n_cond = static_cast<int>(scene.conductors.size());
  for (int cid = 0; cid < n_cond; ++cid) {
    for (const Box3D& b : scene.conductors[cid].blocks) {
      _boxes.push_back({b, cid});
      min_x = std::min(min_x, b.xl);
      max_x = std::max(max_x, b.xr);
      min_y = std::min(min_y, b.yl);
      max_y = std::max(max_y, b.yr);
      min_z = std::min(min_z, b.zl);
      max_z = std::max(max_z, b.zr);
      gnd_z = std::min(gnd_z, b.zl);
    }
  }

  if (!_boxes.empty()) {
    _ground_z = std::isfinite(gnd_z) ? gnd_z : min_z;
    _scene_center = {
        0.5 * (min_x + max_x),
        0.5 * (min_y + max_y),
        0.5 * (min_z + max_z),
    };
    const double max_span = std::max({max_x - min_x, max_y - min_y, max_z - min_z, 1.0});
    _kill_radius = kill_radius_factor * max_span;
  }

  // 提取按高度升序排列的相邻异质介质跳变分界面及去重介质对
  if (scene.dielectric_layers.size() > 1) {
    std::vector<DielectricLayer> sorted_layers = scene.dielectric_layers;
    std::sort(sorted_layers.begin(), sorted_layers.end(),
              [](const DielectricLayer& a, const DielectricLayer& b) { return a.z0 < b.z0; });

    auto register_pair = [&](double er_lo, double er_hi) -> int {
      const double rho = er_hi / er_lo;
      for (std::size_t i = 0; i < _diel_pairs.size(); ++i) {
        const double existing_rho = _diel_pairs[i].er_above / _diel_pairs[i].er_below;
        if (std::abs(existing_rho - rho) <= 1e-6 * std::max(1.0, rho)) {
          return static_cast<int>(i);
        }
      }
      _diel_pairs.push_back({er_lo, er_hi});
      return static_cast<int>(_diel_pairs.size() - 1);
    };

    for (std::size_t i = 0; i + 1 < sorted_layers.size(); ++i) {
      const DielectricLayer& lo = sorted_layers[i];
      const DielectricLayer& hi = sorted_layers[i + 1];
      if (std::abs(hi.z0 - lo.z1) <= 1e-7 && std::abs(hi.er - lo.er) > 1e-9) {
        const double z_int = 0.5 * (lo.z1 + hi.z0);
        const int pid = register_pair(lo.er, hi.er);
        _interfaces.push_back({z_int, lo.er, hi.er, pid});
      }
    }
  }
}

CubeQueryResult SpatialIndex3D::query_max_empty_cube(Point3D p, int exclude_cond) const {
  CubeQueryResult res;

  const double dist_center = std::max({
      std::abs(p.x - _scene_center.x),
      std::abs(p.y - _scene_center.y),
      std::abs(p.z - _scene_center.z),
  });
  if (dist_center > _kill_radius) {
    res.escaped = true;
    return res;
  }

  double min_d = std::numeric_limits<double>::infinity();
  int nearest_cid = -1;

  for (const FlatBox& fb : _boxes) {
    if (fb.cond_id == exclude_cond) continue;
    const double d = signed_linf_dist(p, fb.box);
    if (d < min_d) {
      min_d = d;
      nearest_cid = fb.cond_id;
    }
  }

  bool hit_gnd = false;
  if (_ground_bottom) {
    const double dz_gnd = p.z - _ground_z;
    if (dz_gnd < min_d) {
      min_d = dz_gnd;
      nearest_cid = -1;
      hit_gnd = true;
    }
  }

  res.half_side = std::max(0.0, min_d);
  res.nearest_cond_id = nearest_cid;
  res.hit_ground = hit_gnd;
  return res;
}

TransitionCubeQuery SpatialIndex3D::query_transition_cube(Point3D p,
                                                          int diel_z_slots,
                                                          int exclude_cond) const {
  TransitionCubeQuery out;
  out.base = query_max_empty_cube(p, exclude_cond);
  if (out.base.escaped || out.base.half_side <= 0.0 || _interfaces.empty()) {
    return out;
  }

  const int nz = std::max(4, diel_z_slots);
  const double inv_nz = 1.0 / static_cast<double>(nz);

  // 定位离 p.z 最近的第 1 道界面 idx1 (距离 d1) 与第 2 道界面距离 d2
  int idx1 = 0;
  double d1 = std::abs(p.z - _interfaces[0].z);
  double d2 = std::numeric_limits<double>::infinity();

  for (std::size_t i = 1; i < _interfaces.size(); ++i) {
    const double d = std::abs(p.z - _interfaces[i].z);
    if (d < d1) {
      d2 = d1;
      d1 = d;
      idx1 = static_cast<int>(i);
    } else if (d < d2) {
      d2 = d;
    }
  }

  const double r_orig = out.base.half_side;
  double r = r_orig;
  if (d2 < r) {
    // 被第 2 道介质界面限幅挡住，确保过渡立方体内至多包含 1 道界面
    r = d2;
    out.base.half_side = r;
    out.base.nearest_cond_id = -1;
    out.base.hit_ground = false;
  }

  if (d1 >= r) {
    // 盒内完全不含介质跳变界面 -> 直接使用解析均匀表
    return out;
  }

  const DielectricInterface& iface = _interfaces[static_cast<std::size_t>(idx1)];
  const double z1 = iface.z;
  const double eta = 0.5 + (z1 - p.z) / (2.0 * r);

  // 1. 界面仅擦过盒子最外侧 < 1/N_z 边缘：微缩至刚巧贴住界面而不跨界（最多仅缩 1/8），走均匀快速路径
  if (eta < inv_nz || eta > 1.0 - inv_nz) {
    out.base.half_side = d1;
    out.base.nearest_cond_id = -1;
    out.base.hit_ground = false;
    out.is_layered = false;
    return out;
  }

  // 2. 界面位于中心极窄带 |eta - 0.5| < 1/N_z：保持满尺寸大盒子不缩格，做中心两档线性混合防芝诺卡死
  const int mid = nz / 2;
  if (std::abs(eta - 0.5) < inv_nz) {
    out.is_layered = true;
    out.pair_id = iface.pair_id;
    const double pos = eta * static_cast<double>(nz);
    if (std::abs(pos - static_cast<double>(mid)) <= 1e-12) {
      out.slot_lo = mid;
      out.slot_hi = mid;
      out.blend_alpha = 0.0;
    } else if (pos < static_cast<double>(mid)) {
      out.slot_lo = mid - 1;
      out.slot_hi = mid;
      out.blend_alpha = pos - static_cast<double>(mid - 1);
    } else {
      out.slot_lo = mid;
      out.slot_hi = mid + 1;
      out.blend_alpha = pos - static_cast<double>(mid);
    }
    return out;
  }

  // 3. 常规缩格对齐 (Cube Shrinking)：微缩边长使界面精确卡入 k / N_z 预计算槽位（零插值误差！）
  int k = mid;
  double r_shrunk = r;
  if (z1 < p.z) {
    k = static_cast<int>(std::floor(eta * static_cast<double>(nz) + 1e-12));
    k = std::clamp(k, 1, mid - 1);
    r_shrunk = (p.z - z1) / (1.0 - 2.0 * static_cast<double>(k) * inv_nz);
  } else {
    k = static_cast<int>(std::ceil(eta * static_cast<double>(nz) - 1e-12));
    k = std::clamp(k, mid + 1, nz - 1);
    r_shrunk = (z1 - p.z) / (2.0 * static_cast<double>(k) * inv_nz - 1.0);
  }

  r_shrunk = std::min(r, r_shrunk);
  out.base.half_side = r_shrunk;
  if (r_shrunk < r_orig - 1e-12) {
    out.base.nearest_cond_id = -1;
    out.base.hit_ground = false;
  }
  out.is_layered = true;
  out.pair_id = iface.pair_id;
  out.slot_lo = k;
  out.slot_hi = k;
  out.blend_alpha = 0.0;
  return out;
}

}  // namespace sfs::frw
