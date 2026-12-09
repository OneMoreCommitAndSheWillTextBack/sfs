#include "GaussianSurface.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace sfs::frw {

namespace {

double lookup_eps_at_z_3d(
    const std::vector<DielectricLayer>& layers, double z, double background_er) {
  for (const DielectricLayer& layer : layers) {
    if (z >= layer.z0 && z <= layer.z1) {
      return EPS0 * layer.er;
    }
  }
  if (!layers.empty()) {
    double min_z0 = layers.front().z0;
    double er_bot = layers.front().er;
    for (const DielectricLayer& layer : layers) {
      if (layer.z0 < min_z0) {
        min_z0 = layer.z0;
        er_bot = layer.er;
      }
    }
    if (z < min_z0) {
      return EPS0 * er_bot;
    }
  }
  return EPS0 * background_er;
}

struct Rect2D {
  double u0 = 0.0;
  double u1 = 0.0;
  double v0 = 0.0;
  double v1 = 0.0;
};

// 从二维矩形列表 rects 中精确裁剪掉被遮挡矩形 [cu0, cu1] x [cv0, cv1]（用于多块连线网并集外表面提取）
void subtract_rect_2d(std::vector<Rect2D>& rects, double b_u0, double b_u1, double b_v0, double b_v1) {
  constexpr double kEps = 1e-11;
  std::vector<Rect2D> next;
  next.reserve(rects.size() + 3);

  for (const Rect2D& r : rects) {
    const double cu0 = std::max(r.u0, b_u0);
    const double cu1 = std::min(r.u1, b_u1);
    const double cv0 = std::max(r.v0, b_v0);
    const double cv1 = std::min(r.v1, b_v1);

    if (cu1 <= cu0 + kEps || cv1 <= cv0 + kEps) {
      next.push_back(r);
      continue;
    }

    if (cu0 > r.u0 + kEps) next.push_back({r.u0, cu0, r.v0, r.v1});
    if (r.u1 > cu1 + kEps) next.push_back({cu1, r.u1, r.v0, r.v1});
    if (cv0 > r.v0 + kEps) next.push_back({cu0, cu1, r.v0, cv0});
    if (r.v1 > cv1 + kEps) next.push_back({cu0, cu1, cv1, r.v1});
  }
  rects = std::move(next);
}

}  // namespace

GaussianSurface3D::GaussianSurface3D(const Scene3D& scene,
                                     int master_id,
                                     bool ground_bottom,
                                     double default_inflate,
                                     const SpatialIndex3D* spatial_idx) {
  const int n_cond = static_cast<int>(scene.conductors.size());
  if (master_id < 0 || master_id >= n_cond) {
    throw std::out_of_range("sfs::frw::GaussianSurface3D: master_id out of range");
  }

  double z_min = std::numeric_limits<double>::infinity();
  if (spatial_idx != nullptr && spatial_idx->num_boxes() > 0) {
    z_min = spatial_idx->ground_z();
  } else {
    for (const DielectricLayer& layer : scene.dielectric_layers) {
      z_min = std::min(z_min, layer.z0);
    }
    for (const Conductor3D& cond : scene.conductors) {
      for (const Box3D& b : cond.blocks) {
        z_min = std::min(z_min, b.zl);
      }
    }
    for (const Box3D& g : scene.ground_shields) {
      z_min = std::min(z_min, g.zl);
    }
  }

  // 1. 对主导体的每个子块做中距膨胀（Mid-Distance Inflation）
  const auto& master_blocks = scene.conductors[master_id].blocks;
  _inflated_boxes.reserve(master_blocks.size());
  const double base_d = 2.0 * std::max(1e-3, default_inflate);

  for (const Box3D& b : master_blocks) {
    double d_xn = base_d;
    double d_xp = base_d;
    double d_yn = base_d;
    double d_yp = base_d;
    double d_zn = base_d;
    double d_zp = base_d;

    if (ground_bottom) {
      d_zn = std::min(d_zn, b.zl - z_min);
    }

    auto clamp_by_obstacle = [&](const Box3D& o) {
      const double gap_xn = b.xl - o.xr;
      const double gap_xp = o.xl - b.xr;
      const double gap_yn = b.yl - o.yr;
      const double gap_yp = o.yl - b.yr;
      const double gap_zn = b.zl - o.zr;
      const double gap_zp = o.zl - b.zr;

      const double sep = std::max({gap_xn, gap_xp, gap_yn, gap_yp, gap_zn, gap_zp});
      if (sep > 0.0) {
        if (gap_xn == sep) d_xn = std::min(d_xn, gap_xn);
        if (gap_xp == sep) d_xp = std::min(d_xp, gap_xp);
        if (gap_yn == sep) d_yn = std::min(d_yn, gap_yn);
        if (gap_yp == sep) d_yp = std::min(d_yp, gap_yp);
        if (gap_zn == sep) d_zn = std::min(d_zn, gap_zn);
        if (gap_zp == sep) d_zp = std::min(d_zp, gap_zp);
      }
    };

    if (spatial_idx != nullptr && spatial_idx->num_boxes() > 0) {
      // 仅检索主导体子块外扩 base_d 邻域内的局部障碍物：O(log N) 微秒级完成，与全芯片规模脱钩
      const Box3D search_region(
          b.xl - base_d,
          b.yl - base_d,
          b.zl - base_d,
          b.xr + base_d,
          b.yr + base_d,
          b.zr + base_d);
      spatial_idx->query_aabb(
          search_region, [&](const Box3D& /*piece*/, int cid, int orig_block_idx) {
            if (cid == master_id) return;
            if (cid >= 0) {
              clamp_by_obstacle(
                  scene.conductors[static_cast<std::size_t>(cid)]
                      .blocks[static_cast<std::size_t>(orig_block_idx)]);
            } else {
              clamp_by_obstacle(scene.ground_shields[static_cast<std::size_t>(orig_block_idx)]);
            }
          });
    } else {
      for (int cid = 0; cid < n_cond; ++cid) {
        if (cid == master_id) continue;
        for (const Box3D& o : scene.conductors[cid].blocks) {
          clamp_by_obstacle(o);
        }
      }
      for (const Box3D& g : scene.ground_shields) {
        clamp_by_obstacle(g);
      }
    }

    _inflated_boxes.emplace_back(
        b.xl - 0.5 * d_xn,
        b.yl - 0.5 * d_yn,
        b.zl - 0.5 * d_zn,
        b.xr + 0.5 * d_xp,
        b.yr + 0.5 * d_yp,
        b.zr + 0.5 * d_zp);
  }

  // 2. 将每个膨胀盒的 6 个表面按介质层 Z 分界面切分，并裁剪掉落入兄弟膨胀盒内部的重叠面
  auto emit_clipped_panels = [&](int owner, AxisDir dir, double fixed_c, Rect2D init_r, double eps) {
    std::vector<Rect2D> pieces{init_r};
    constexpr double kEps = 1e-11;

    for (std::size_t j = 0; j < _inflated_boxes.size(); ++j) {
      if (static_cast<int>(j) == owner) continue;
      const Box3D& sb = _inflated_boxes[j];
      const bool is_pos = (dir == AxisDir::XP || dir == AxisDir::YP || dir == AxisDir::ZP);
      const bool j_has_priority = (static_cast<int>(j) < owner);

      auto should_clip = [&](double sb_lo, double sb_hi) -> bool {
        // 1. 严格埋入兄弟膨胀盒内部
        if (fixed_c > sb_lo + kEps && fixed_c < sb_hi - kEps) return true;
        // 2. 与兄弟膨胀盒反向贴合的内部隔墙（两侧外法向相对抵消）
        if (is_pos && std::abs(fixed_c - sb_lo) <= kEps) return true;
        if (!is_pos && std::abs(fixed_c - sb_hi) <= kEps) return true;
        // 3. 与兄弟膨胀盒同向共面的外墙重叠区（按 j < owner 唯一归属，杜绝面积重复累加！）
        if (j_has_priority && is_pos && std::abs(fixed_c - sb_hi) <= kEps) return true;
        if (j_has_priority && !is_pos && std::abs(fixed_c - sb_lo) <= kEps) return true;
        return false;
      };

      if (dir == AxisDir::XN || dir == AxisDir::XP) {
        if (should_clip(sb.xl, sb.xr)) {
          subtract_rect_2d(pieces, sb.yl, sb.yr, sb.zl, sb.zr);
        }
      } else if (dir == AxisDir::YN || dir == AxisDir::YP) {
        if (should_clip(sb.yl, sb.yr)) {
          subtract_rect_2d(pieces, sb.xl, sb.xr, sb.zl, sb.zr);
        }
      } else {
        if (should_clip(sb.zl, sb.zr)) {
          subtract_rect_2d(pieces, sb.xl, sb.xr, sb.yl, sb.yr);
        }
      }
    }

    for (const Rect2D& r : pieces) {
      const double area = (r.u1 - r.u0) * (r.v1 - r.v0);
      if (area <= 1e-15) continue;

      Box3D rect_box;
      if (dir == AxisDir::XN || dir == AxisDir::XP) {
        rect_box = Box3D(fixed_c, r.u0, r.v0, fixed_c, r.u1, r.v1);
      } else if (dir == AxisDir::YN || dir == AxisDir::YP) {
        rect_box = Box3D(r.u0, fixed_c, r.v0, r.u1, fixed_c, r.v1);
      } else {
        rect_box = Box3D(r.u0, r.v0, fixed_c, r.u1, r.v1, fixed_c);
      }
      _panels.push_back({rect_box, dir, eps, area, owner, master_blocks[static_cast<std::size_t>(owner)].tag});
    }
  };

  for (std::size_t bi = 0; bi < _inflated_boxes.size(); ++bi) {
    const Box3D& gb = _inflated_boxes[bi];
    const int owner = static_cast<int>(bi);

    // 收集落在 (gb.zl, gb.zr) 内部的所有介质层分界面高度
    std::vector<double> z_cuts{gb.zl, gb.zr};
    for (const DielectricLayer& layer : scene.dielectric_layers) {
      if (layer.z0 > gb.zl + 1e-9 && layer.z0 < gb.zr - 1e-9) z_cuts.push_back(layer.z0);
      if (layer.z1 > gb.zl + 1e-9 && layer.z1 < gb.zr - 1e-9) z_cuts.push_back(layer.z1);
    }
    std::sort(z_cuts.begin(), z_cuts.end());
    std::vector<double> z_bands;
    for (double zc : z_cuts) {
      if (z_bands.empty() || zc - z_bands.back() > 1e-9) {
        z_bands.push_back(zc);
      }
    }

    // 底面 (-Z) 与顶面 (+Z)
    const double eps_bot =
        lookup_eps_at_z_3d(scene.dielectric_layers, gb.zl + 1e-9, scene.background_er);
    const double eps_top =
        lookup_eps_at_z_3d(scene.dielectric_layers, gb.zr - 1e-9, scene.background_er);
    emit_clipped_panels(owner, AxisDir::ZN, gb.zl, {gb.xl, gb.xr, gb.yl, gb.yr}, eps_bot);
    emit_clipped_panels(owner, AxisDir::ZP, gb.zr, {gb.xl, gb.xr, gb.yl, gb.yr}, eps_top);

    // 四个竖直侧面按介质层高度带逐层切分
    for (std::size_t k = 0; k + 1 < z_bands.size(); ++k) {
      const double za = z_bands[k];
      const double zb = z_bands[k + 1];
      const double eps_mid =
          lookup_eps_at_z_3d(scene.dielectric_layers, 0.5 * (za + zb), scene.background_er);

      emit_clipped_panels(owner, AxisDir::XN, gb.xl, {gb.yl, gb.yr, za, zb}, eps_mid);
      emit_clipped_panels(owner, AxisDir::XP, gb.xr, {gb.yl, gb.yr, za, zb}, eps_mid);
      emit_clipped_panels(owner, AxisDir::YN, gb.yl, {gb.xl, gb.xr, za, zb}, eps_mid);
      emit_clipped_panels(owner, AxisDir::YP, gb.yr, {gb.xl, gb.xr, za, zb}, eps_mid);
    }
  }

  if (_panels.empty()) {
    throw std::runtime_error("sfs::frw::GaussianSurface3D: constructed zero valid panels");
  }

  // 3. 计算总介电通量面积因子 F = \sum (\varepsilon_k * A_k) 并构建归一化 CDF
  _total_flux_factor = 0.0;
  _panel_cdf.resize(_panels.size(), 0.0);
  for (std::size_t i = 0; i < _panels.size(); ++i) {
    _total_flux_factor += _panels[i].eps * _panels[i].area;
    _panel_cdf[i] = _total_flux_factor;
  }
  for (double& c : _panel_cdf) {
    c /= _total_flux_factor;
  }
  _panel_cdf.back() = 1.0;
}

GaussSample3D GaussianSurface3D::sample_point(Rng& rng) const {
  const double u = rng.uniform01();
  const auto it = std::lower_bound(_panel_cdf.begin(), _panel_cdf.end(), u);
  const std::size_t idx =
      std::min<std::size_t>(static_cast<std::size_t>(it - _panel_cdf.begin()), _panels.size() - 1);

  const GaussPanel& gp = _panels[idx];
  const Box3D& r = gp.rect;

  Point3D pos{
      (r.xr > r.xl) ? rng.uniform(r.xl, r.xr) : r.xl,
      (r.yr > r.yl) ? rng.uniform(r.yl, r.yr) : r.yl,
      (r.zr > r.zl) ? rng.uniform(r.zl, r.zr) : r.zl,
  };
  return {pos, gp.normal_dir, gp.src_tag};
}

}  // namespace sfs::frw
