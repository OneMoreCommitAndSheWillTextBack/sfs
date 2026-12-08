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
  double cond_max_z = -std::numeric_limits<double>::infinity();
  double gnd_z = std::numeric_limits<double>::infinity();

  for (const DielectricLayer& layer : scene.dielectric_layers) {
    gnd_z = std::min(gnd_z, layer.z0);
    min_z = std::min(min_z, layer.z0);
    max_z = std::max(max_z, layer.z1);
  }

  _boxes.reserve(scene.total_conductor_blocks() + scene.ground_shields.size());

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
      cond_max_z = std::max(cond_max_z, b.zr);
      gnd_z = std::min(gnd_z, b.zl);
    }
  }

  // 压入 0V 接地屏蔽几何块（内部标记 cond_id = -2，区别于 exclude_cond 默认值 -1）
  for (const Box3D& g : scene.ground_shields) {
    _boxes.push_back({g, -2});
    min_x = std::min(min_x, g.xl);
    max_x = std::max(max_x, g.xr);
    min_y = std::min(min_y, g.yl);
    max_y = std::max(max_y, g.yr);
    min_z = std::min(min_z, g.zl);
    max_z = std::max(max_z, g.zr);
    cond_max_z = std::max(cond_max_z, g.zr);
    gnd_z = std::min(gnd_z, g.zl);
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

    if (_boxes.size() >= 48) {
      build_pruned_grid(min_x, max_x, min_y, max_y, _ground_z, cond_max_z);
    }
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

void SpatialIndex3D::build_pruned_grid(
    double min_x, double max_x, double min_y, double max_y, double min_z, double max_z) {
  const double raw_sx = std::max(0.5, max_x - min_x);
  const double raw_sy = std::max(0.5, max_y - min_y);
  const double raw_sz = std::max(0.5, max_z - min_z);
  const double pad_xy = 0.10 * std::max(raw_sx, raw_sy);
  const double pad_z = std::max(0.5, 0.20 * raw_sz);

  _g_xl = min_x - pad_xy;
  _g_xr = max_x + pad_xy;
  _g_yl = min_y - pad_xy;
  _g_yr = max_y + pad_xy;
  _g_zl = _ground_bottom ? _ground_z : (min_z - pad_z);
  _g_zr = max_z + pad_z;

  const double sx = std::max(1e-3, _g_xr - _g_xl);
  const double sy = std::max(1e-3, _g_yr - _g_yl);
  const double sz = std::max(1e-3, _g_zr - _g_zl);

  const double target_cells =
      static_cast<double>(std::clamp<std::size_t>(_boxes.size() * 2, 128, 16384));
  const double unit_h = std::cbrt((sx * sy * sz) / target_cells);

  _nx = std::clamp(static_cast<int>(std::round(sx / unit_h)), 2, 32);
  _ny = std::clamp(static_cast<int>(std::round(sy / unit_h)), 2, 32);
  _nz = std::clamp(static_cast<int>(std::round(sz / unit_h)), 2, 24);

  const double dx = sx / static_cast<double>(_nx);
  const double dy = sy / static_cast<double>(_ny);
  const double dz = sz / static_cast<double>(_nz);
  _inv_dx = 1.0 / dx;
  _inv_dy = 1.0 / dy;
  _inv_dz = 1.0 / dz;

  const int n_cells = _nx * _ny * _nz;
  std::vector<std::vector<int>> cell_lists(static_cast<std::size_t>(n_cells));
  const int n_boxes = static_cast<int>(_boxes.size());

  #pragma omp parallel for schedule(static)
  for (int cid = 0; cid < n_cells; ++cid) {
    const int ix = cid % _nx;
    const int iy = (cid / _nx) % _ny;
    const int iz = cid / (_nx * _ny);

    const double cx0 = _g_xl + static_cast<double>(ix) * dx;
    const double cx1 = cx0 + dx;
    const double cy0 = _g_yl + static_cast<double>(iy) * dy;
    const double cy1 = cy0 + dy;
    const double cz0 = _g_zl + static_cast<double>(iz) * dz;
    const double cz1 = cz0 + dz;

    // 定理 11.2 精确上界: cell 内任意点到某障碍物的最大可能 L_inf 距离的全局最小值
    double u_bound = _ground_bottom ? std::max(0.0, cz1 - _ground_z)
                                    : std::numeric_limits<double>::infinity();
    for (int bi = 0; bi < n_boxes; ++bi) {
      const Box3D& b = _boxes[static_cast<std::size_t>(bi)].box;
      const double ub_x = std::max(b.xl - cx0, cx1 - b.xr);
      const double ub_y = std::max(b.yl - cy0, cy1 - b.yr);
      const double ub_z = std::max(b.zl - cz0, cz1 - b.zr);
      const double d_ub = std::max({ub_x, ub_y, ub_z});
      if (d_ub < u_bound) {
        u_bound = d_ub;
      }
    }

    // 凡是到 cell 最小 L_inf 距离 > u_bound 的远端导体块，对 cell 内任意点数学上绝不可能是最近邻！
    auto& list = cell_lists[static_cast<std::size_t>(cid)];
    const double prune_thresh = u_bound + 1e-9;
    for (int bi = 0; bi < n_boxes; ++bi) {
      const Box3D& b = _boxes[static_cast<std::size_t>(bi)].box;
      const double lb_x = std::max({b.xl - cx1, cx0 - b.xr, 0.0});
      const double lb_y = std::max({b.yl - cy1, cy0 - b.yr, 0.0});
      const double lb_z = std::max({b.zl - cz1, cz0 - b.zr, 0.0});
      const double d_lb = std::max({lb_x, lb_y, lb_z});
      if (d_lb <= prune_thresh) {
        list.push_back(bi);
      }
    }
  }

  _cell_offsets.resize(static_cast<std::size_t>(n_cells + 1), 0);
  for (int cid = 0; cid < n_cells; ++cid) {
    _cell_offsets[static_cast<std::size_t>(cid + 1)] =
        _cell_offsets[static_cast<std::size_t>(cid)] +
        static_cast<int>(cell_lists[static_cast<std::size_t>(cid)].size());
  }
  _cell_cands.reserve(static_cast<std::size_t>(_cell_offsets.back()));
  for (int cid = 0; cid < n_cells; ++cid) {
    const auto& list = cell_lists[static_cast<std::size_t>(cid)];
    _cell_cands.insert(_cell_cands.end(), list.begin(), list.end());
  }
  _use_grid = true;
}

double SpatialIndex3D::avg_candidates_per_cell() const {
  if (!_use_grid || _cell_offsets.size() <= 1) {
    return static_cast<double>(_boxes.size());
  }
  const double n_cells = static_cast<double>(_cell_offsets.size() - 1);
  return static_cast<double>(_cell_cands.size()) / n_cells;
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
  int nearest_tag = 0;
  bool hit_gnd = false;

  if (_use_grid && exclude_cond < 0 && p.x >= _g_xl && p.x < _g_xr && p.y >= _g_yl &&
      p.y < _g_yr && p.z >= _g_zl && p.z < _g_zr) {
    const int ix = std::clamp(static_cast<int>((p.x - _g_xl) * _inv_dx), 0, _nx - 1);
    const int iy = std::clamp(static_cast<int>((p.y - _g_yl) * _inv_dy), 0, _ny - 1);
    const int iz = std::clamp(static_cast<int>((p.z - _g_zl) * _inv_dz), 0, _nz - 1);
    const int cell_id = (iz * _ny + iy) * _nx + ix;
    const int beg = _cell_offsets[static_cast<std::size_t>(cell_id)];
    const int end = _cell_offsets[static_cast<std::size_t>(cell_id + 1)];

    for (int k = beg; k < end; ++k) {
      const FlatBox& fb = _boxes[static_cast<std::size_t>(_cell_cands[static_cast<std::size_t>(k)])];
      const double d = signed_linf_dist(p, fb.box);
      if (d < min_d) {
        min_d = d;
        if (fb.cond_id >= 0) {
          nearest_cid = fb.cond_id;
          nearest_tag = fb.box.tag;
          hit_gnd = false;
        } else {
          nearest_cid = -1;
          nearest_tag = fb.box.tag;
          hit_gnd = true;
        }
      }
    }
  } else {
    for (const FlatBox& fb : _boxes) {
      if (fb.cond_id == exclude_cond) continue;
      const double d = signed_linf_dist(p, fb.box);
      if (d < min_d) {
        min_d = d;
        if (fb.cond_id >= 0) {
          nearest_cid = fb.cond_id;
          nearest_tag = fb.box.tag;
          hit_gnd = false;
        } else {
          nearest_cid = -1;
          nearest_tag = fb.box.tag;
          hit_gnd = true;
        }
      }
    }
  }

  if (_ground_bottom) {
    const double dz_gnd = p.z - _ground_z;
    if (dz_gnd < min_d) {
      min_d = dz_gnd;
      nearest_cid = -1;
      nearest_tag = 0;
      hit_gnd = true;
    }
  }

  res.half_side = std::max(0.0, min_d);
  res.nearest_cond_id = nearest_cid;
  res.nearest_tag = nearest_tag;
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
    r = d2;
    out.base.half_side = r;
    out.base.nearest_cond_id = -1;
    out.base.nearest_tag = 0;
    out.base.hit_ground = false;
  }

  if (d1 >= r) {
    return out;
  }

  const DielectricInterface& iface = _interfaces[static_cast<std::size_t>(idx1)];
  const double z1 = iface.z;
  const double eta = 0.5 + (z1 - p.z) / (2.0 * r);

  if (eta < inv_nz || eta > 1.0 - inv_nz) {
    out.base.half_side = d1;
    out.base.nearest_cond_id = -1;
    out.base.nearest_tag = 0;
    out.base.hit_ground = false;
    out.is_layered = false;
    return out;
  }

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
    out.base.nearest_tag = 0;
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
