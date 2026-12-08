#include "GreenTable.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace sfs::frw {

UnitCubeGreenTable::UnitCubeGreenTable(int panels_per_edge)
    : _np(std::max(2, panels_per_edge)) {
  constexpr double kPi = std::numbers::pi;
  constexpr int kNumModes = 23;  // 奇模态 m = 1, 3, ..., 45，衰减达 e^{-70} < 1e-30 机器精度

  // 1. 预计算 [-0.5, 0.5] 均分 _np 段的一维网格区间及解析三角积分
  std::vector<double> grid(_np + 1, 0.0);
  for (int i = 0; i <= _np; ++i) {
    grid[i] = -0.5 + static_cast<double>(i) / static_cast<double>(_np);
  }

  // cos_int[a * _np + i] = \int_{grid[i]}^{grid[i+1]} \cos((2a+1) \pi u) du
  std::vector<double> cos_int(kNumModes * _np, 0.0);
  for (int a = 0; a < kNumModes; ++a) {
    const double m = static_cast<double>(2 * a + 1);
    const double inv_mpi = 1.0 / (m * kPi);
    for (int i = 0; i < _np; ++i) {
      cos_int[a * _np + i] =
          (std::sin(m * kPi * grid[i + 1]) - std::sin(m * kPi * grid[i])) * inv_mpi;
    }
  }

  // sin_diff[(k-1) * _np + i] = (2k\pi) * \int_{grid[i]}^{grid[i+1]} \sin(2k\pi v) dv
  //                           = \cos(2k\pi v_0) - \cos(2k\pi v_1)
  std::vector<double> sin_diff(kNumModes * _np, 0.0);
  for (int idx_k = 0; idx_k < kNumModes; ++idx_k) {
    const double two_k_pi = 2.0 * static_cast<double>(idx_k + 1) * kPi;
    for (int i = 0; i < _np; ++i) {
      sin_diff[idx_k * _np + i] =
          std::cos(two_k_pi * grid[i]) - std::cos(two_k_pi * grid[i + 1]);
    }
  }

  // 2. 利用立方体对称性，仅在单面 (_np x _np) 上预计算 3 类面元积分模板：
  //    - tile_prob   : 任意面中心转移概率 P_i (每面总和 = 1/6)
  //    - tile_w_top  : 顶面 (+Z) 沿局部 +Z 的梯度积分 W_top > 0 (底面 -Z 取反号)
  //    - tile_w_side : 四个侧面 (-X, +X, -Y, +Y) 沿局部 +Z 的梯度积分 (v > 0 为正，v < 0 为负)
  const int n_tiles = _np * _np;
  std::vector<double> tile_prob(n_tiles, 0.0);
  std::vector<double> tile_w_top(n_tiles, 0.0);
  std::vector<double> tile_w_side(n_tiles, 0.0);

  for (int a = 0; a < kNumModes; ++a) {
    const double m = static_cast<double>(2 * a + 1);
    for (int b = 0; b < kNumModes; ++b) {
      const double n = static_cast<double>(2 * b + 1);
      const double gamma = kPi * std::hypot(m, n);
      const double em_half = std::exp(-0.5 * gamma);
      const double em_full = em_half * em_half;

      const double coeff_p = 4.0 * (em_half / (1.0 + em_full));
      const double coeff_w_top = 4.0 * gamma * (em_half / (1.0 - em_full));

      for (int iu = 0; iu < _np; ++iu) {
        const double cu = cos_int[a * _np + iu];
        for (int iv = 0; iv < _np; ++iv) {
          const double cu_cv = cu * cos_int[b * _np + iv];
          tile_prob[iu * _np + iv] += coeff_p * cu_cv;
          tile_w_top[iu * _np + iv] += coeff_w_top * cu_cv;
        }
      }
    }

    for (int idx_k = 0; idx_k < kNumModes; ++idx_k) {
      const double two_k = 2.0 * static_cast<double>(idx_k + 1);
      const double gamma = kPi * std::hypot(m, two_k);
      const double em_half = std::exp(-0.5 * gamma);
      const double em_full = em_half * em_half;
      const double coeff_w_side = 4.0 * (em_half / (1.0 + em_full));

      for (int iu = 0; iu < _np; ++iu) {
        const double cu = cos_int[a * _np + iu];
        for (int iv = 0; iv < _np; ++iv) {
          tile_w_side[iu * _np + iv] += coeff_w_side * cu * sin_diff[idx_k * _np + iv];
        }
      }
    }
  }

  // 3. 组装全部 6 个面的面元几何、GFT 概率表与 IS 正负半区前缀 CDF 表
  const int total_panels = 6 * n_tiles;
  _panels.reserve(total_panels);
  _panel_probs.reserve(total_panels);
  _panel_grad_z.reserve(total_panels);

  const AxisDir faces[6] = {
      AxisDir::XN, AxisDir::XP, AxisDir::YN, AxisDir::YP, AxisDir::ZN, AxisDir::ZP,
  };

  double sum_p = 0.0;
  double sum_neg_w = 0.0;
  double sum_pos_w = 0.0;

  for (AxisDir f : faces) {
    for (int iu = 0; iu < _np; ++iu) {
      for (int iv = 0; iv < _np; ++iv) {
        const int tid = iu * _np + iv;
        const int pid = static_cast<int>(_panels.size());

        _panels.push_back({f, grid[iu], grid[iu + 1], grid[iv], grid[iv + 1]});

        const double p_val = std::max(0.0, tile_prob[tid]);
        double w_val = 0.0;
        if (f == AxisDir::ZP) {
          w_val = +tile_w_top[tid];
        } else if (f == AxisDir::ZN) {
          w_val = -tile_w_top[tid];
        } else {
          w_val = tile_w_side[tid];
        }

        _panel_probs.push_back(p_val);
        _panel_grad_z.push_back(w_val);
        sum_p += p_val;

        if (w_val > 1e-15) {
          // dP/dz > 0 (跳向局部 +Z 外侧)，高斯首跳权重带负号 -> 负权重半区
          _neg_w_panels.push_back(pid);
          sum_neg_w += w_val;
          _neg_w_cdf.push_back(sum_neg_w);
        } else if (w_val < -1e-15) {
          // dP/dz < 0 (跳向局部 -Z 内侧)，高斯首跳权重负负得正 -> 正权重半区
          _pos_w_panels.push_back(pid);
          sum_pos_w += (-w_val);
          _pos_w_cdf.push_back(sum_pos_w);
        }
      }
    }
  }

  _k_unit = sum_neg_w + sum_pos_w;

  // 归一化三条 CDF，确保末尾严格为 1.0
  _gft_cdf.resize(total_panels, 0.0);
  double acc_p = 0.0;
  for (int i = 0; i < total_panels; ++i) {
    acc_p += _panel_probs[i];
    _gft_cdf[i] = acc_p / sum_p;
  }
  _gft_cdf.back() = 1.0;

  for (double& c : _neg_w_cdf) c /= sum_neg_w;
  if (!_neg_w_cdf.empty()) _neg_w_cdf.back() = 1.0;

  for (double& c : _pos_w_cdf) c /= sum_pos_w;
  if (!_pos_w_cdf.empty()) _pos_w_cdf.back() = 1.0;
}

Point3D UnitCubeGreenTable::local_panel_center(int panel_idx) const {
  const PanelGeom& pg = _panels.at(static_cast<std::size_t>(panel_idx));
  const double um = 0.5 * (pg.u0 + pg.u1);
  const double vm = 0.5 * (pg.v0 + pg.v1);
  switch (pg.face) {
    case AxisDir::XN: return {-0.5, um, vm};
    case AxisDir::XP: return {+0.5, um, vm};
    case AxisDir::YN: return {um, -0.5, vm};
    case AxisDir::YP: return {um, +0.5, vm};
    case AxisDir::ZN: return {um, vm, -0.5};
    case AxisDir::ZP: return {um, vm, +0.5};
  }
  return {};
}

Point3D UnitCubeGreenTable::sample_surface_hop(Point3D center, double side_len, Rng& rng) const {
  const double u_cdf = rng.uniform01();
  const auto it = std::lower_bound(_gft_cdf.begin(), _gft_cdf.end(), u_cdf);
  const std::size_t idx =
      std::min<std::size_t>(static_cast<std::size_t>(it - _gft_cdf.begin()), _panels.size() - 1);

  const PanelGeom& pg = _panels[idx];
  const double u = rng.uniform(pg.u0, pg.u1);
  const double v = rng.uniform(pg.v0, pg.v1);

  Point3D lp{};
  switch (pg.face) {
    case AxisDir::XN: lp = {-0.5, u, v}; break;
    case AxisDir::XP: lp = {+0.5, u, v}; break;
    case AxisDir::YN: lp = {u, -0.5, v}; break;
    case AxisDir::YP: lp = {u, +0.5, v}; break;
    case AxisDir::ZN: lp = {u, v, -0.5}; break;
    case AxisDir::ZP: lp = {u, v, +0.5}; break;
  }

  return {
      center.x + side_len * lp.x,
      center.y + side_len * lp.y,
      center.z + side_len * lp.z,
  };
}

Point3D UnitCubeGreenTable::sample_first_hop(Point3D center,
                                             double side_len,
                                             AxisDir normal_dir,
                                             bool positive_weight_half,
                                             Rng& rng) const {
  const std::vector<double>& cdf = positive_weight_half ? _pos_w_cdf : _neg_w_cdf;
  const std::vector<int>& panel_ids = positive_weight_half ? _pos_w_panels : _neg_w_panels;

  const double u_cdf = rng.uniform01();
  const auto it = std::lower_bound(cdf.begin(), cdf.end(), u_cdf);
  const std::size_t sub_idx =
      std::min<std::size_t>(static_cast<std::size_t>(it - cdf.begin()), panel_ids.size() - 1);
  const PanelGeom& pg = _panels[static_cast<std::size_t>(panel_ids[sub_idx])];

  const double u = rng.uniform(pg.u0, pg.u1);
  const double v = rng.uniform(pg.v0, pg.v1);

  Point3D lp{};
  switch (pg.face) {
    case AxisDir::XN: lp = {-0.5, u, v}; break;
    case AxisDir::XP: lp = {+0.5, u, v}; break;
    case AxisDir::YN: lp = {u, -0.5, v}; break;
    case AxisDir::YP: lp = {u, +0.5, v}; break;
    case AxisDir::ZN: lp = {u, v, -0.5}; break;
    case AxisDir::ZP: lp = {u, v, +0.5}; break;
  }

  // 将局部外法向 +Z (0, 0, +1) 正交旋转对齐至真实高斯面外法向 normal_dir
  Point3D rot{};
  switch (normal_dir) {
    case AxisDir::ZP: rot = {+lp.x, +lp.y, +lp.z}; break;
    case AxisDir::ZN: rot = {+lp.x, -lp.y, -lp.z}; break;
    case AxisDir::XP: rot = {+lp.z, +lp.y, -lp.x}; break;
    case AxisDir::XN: rot = {-lp.z, +lp.y, +lp.x}; break;
    case AxisDir::YP: rot = {+lp.x, +lp.z, -lp.y}; break;
    case AxisDir::YN: rot = {+lp.x, -lp.z, +lp.y}; break;
  }

  return {
      center.x + side_len * rot.x,
      center.y + side_len * rot.y,
      center.z + side_len * rot.z,
  };
}

}  // namespace sfs::frw
