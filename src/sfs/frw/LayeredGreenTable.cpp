#include "LayeredGreenTable.hpp"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace sfs::frw {

TwoLayerCubeTable::TwoLayerCubeTable(double er_below,
                                     double er_above,
                                     int slot_k,
                                     int z_slots,
                                     int panels_per_edge)
    : _np(panels_per_edge),
      _z_slots(z_slots),
      _slot_k(slot_k),
      _z_interface(-0.5 + static_cast<double>(slot_k) / static_cast<double>(z_slots)),
      _er_below(er_below),
      _er_above(er_above) {
  if (_np < 4 || (_np % 2) != 0 || _z_slots < 2 || (_np % _z_slots) != 0) {
    throw std::invalid_argument(
        "sfs::frw::TwoLayerCubeTable: panels_per_edge must be even and divisible by z_slots");
  }
  if (_slot_k <= 0 || _slot_k >= _z_slots) {
    throw std::out_of_range("sfs::frw::TwoLayerCubeTable: slot_k must be in [1, z_slots - 1]");
  }

  if (_er_below <= 0.0 || _er_above <= 0.0) {
    throw std::invalid_argument("sfs::frw::TwoLayerCubeTable: permittivity must be positive");
  }

  // =========================================================================
  // 【6.1 Step 1: 定义单位立方体 [-0.5, 0.5]^3 均匀网格、无量纲介电分布与编号映射】
  // =========================================================================
  const double h = 1.0 / static_cast<double>(_np);
  const int k_I = _slot_k * (_np / _z_slots);  // 介质分界面所在的偶数网格层平面下标 (2 .. _np-2)
  const double rho = _er_above / _er_below;    // 无量纲上下层介电常数比值

  // 第 kz 层网格单元 [z_{kz}, z_{kz+1}] (kz in 0 .. _np-1) 的无量纲相对介电常数
  auto er_cell = [&](int kz) -> double {
    return (kz < k_I) ? 1.0 : rho;
  };

  // 内部未知节点 i, j, k in {1, ..., _np - 1}，共 num_dofs = (_np - 1)^3 个自由度
  const int n_int = _np - 1;
  const int num_dofs = n_int * n_int * n_int;
  const int ic = _np / 2;
  const int jc = _np / 2;
  const int kc = _np / 2;

  auto dof_id = [&](int i, int j, int k) -> int {
    return ((k - 1) * n_int + (j - 1)) * n_int + (i - 1);
  };

  // 预生成 [-0.5, 0.5] 一维切分坐标及全部 6 * _np^2 个外表面面元几何
  std::vector<double> grid(_np + 1, 0.0);
  for (int idx = 0; idx <= _np; ++idx) {
    grid[idx] = -0.5 + static_cast<double>(idx) * h;
  }

  const int total_panels = 6 * _np * _np;
  _panels.reserve(total_panels);
  const AxisDir faces[6] = {
      AxisDir::XN, AxisDir::XP, AxisDir::YN, AxisDir::YP, AxisDir::ZN, AxisDir::ZP,
  };
  for (AxisDir f : faces) {
    for (int iu = 0; iu < _np; ++iu) {
      for (int iv = 0; iv < _np; ++iv) {
        _panels.push_back({f, grid[iu], grid[iu + 1], grid[iv], grid[iv + 1]});
      }
    }
  }
  _panel_probs.assign(total_panels, 0.0);
  _panel_grad_z.assign(total_panels, 0.0);
  _panel_grad_x.assign(total_panels, 0.0);

  // 面元定位辅助函数: 给定面枚举 f 与切向面元下标 (iu, iv) in [0, _np-1]^2，返回全局面元编号
  auto panel_id = [&](AxisDir f, int iu, int iv) -> int {
    return (static_cast<int>(f) * _np + iu) * _np + iv;
  };

  // =========================================================================
  // 【Step 2: 组装对称正定 7 点控制体积刚度矩阵 A_II (消去公因子 h 后)】
  // =========================================================================
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(static_cast<std::size_t>(7 * num_dofs));

  for (int k = 1; k < _np; ++k) {
    const double gz_neg = er_cell(k - 1);
    const double gz_pos = er_cell(k);
    const double g_xy = 0.5 * (gz_neg + gz_pos);
    const double diag = 4.0 * g_xy + gz_neg + gz_pos;

    for (int j = 1; j < _np; ++j) {
      for (int i = 1; i < _np; ++i) {
        const int row = dof_id(i, j, k);
        triplets.emplace_back(row, row, diag);
        if (i > 1) triplets.emplace_back(row, dof_id(i - 1, j, k), -g_xy);
        if (i < _np - 1) triplets.emplace_back(row, dof_id(i + 1, j, k), -g_xy);
        if (j > 1) triplets.emplace_back(row, dof_id(i, j - 1, k), -g_xy);
        if (j < _np - 1) triplets.emplace_back(row, dof_id(i, j + 1, k), -g_xy);
        if (k > 1) triplets.emplace_back(row, dof_id(i, j, k - 1), -gz_neg);
        if (k < _np - 1) triplets.emplace_back(row, dof_id(i, j, k + 1), -gz_pos);
      }
    }
  }

  Eigen::SparseMatrix<double> A_II(num_dofs, num_dofs);
  A_II.setFromTriplets(triplets.begin(), triplets.end());

  // =========================================================================
  // 【Step 3: 仅预条件分解 1 次 A_II，求解 3 个伴随右端项 A_II * g = b】
  // =========================================================================
  Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                           Eigen::Lower | Eigen::Upper,
                           Eigen::IncompleteCholesky<double>>
      solver;
  solver.setTolerance(1e-12);
  solver.setMaxIterations(1000);
  solver.compute(A_II);
  if (solver.info() != Eigen::Success) {
    throw std::runtime_error("sfs::frw::TwoLayerCubeTable: IncompleteCholesky factorization failed");
  }

  // 右端项 1: 中心单位点源 -> 表面转移概率 GFT
  Eigen::VectorXd b0 = Eigen::VectorXd::Zero(num_dofs);
  b0[dof_id(ic, jc, kc)] = 1.0;
  const Eigen::VectorXd g0 = solver.solve(b0);

  // 右端项 2: 中心水平 +X 差分偶极子 -> 四个竖直侧面法向首跳梯度表
  Eigen::VectorXd bx = Eigen::VectorXd::Zero(num_dofs);
  bx[dof_id(ic + 1, jc, kc)] = +0.5 / h;
  bx[dof_id(ic - 1, jc, kc)] = -0.5 / h;
  const Eigen::VectorXd gx = solver.solve(bx);

  // 右端项 3: 中心竖直 +Z 电位移通量一致偶极子 -> 顶/底水平面法向首跳梯度表
  const double er_c = (kc < k_I) ? 1.0 : ((kc > k_I) ? rho : 0.5 * (1.0 + rho));
  Eigen::VectorXd bz = Eigen::VectorXd::Zero(num_dofs);
  bz[dof_id(ic, jc, kc + 1)] = +0.5 * er_cell(kc) / (h * er_c);
  bz[dof_id(ic, jc, kc)] = 0.5 * (er_cell(kc - 1) - er_cell(kc)) / (h * er_c);
  bz[dof_id(ic, jc, kc - 1)] = -0.5 * er_cell(kc - 1) / (h * er_c);
  const Eigen::VectorXd gz = solver.solve(bz);

  // =========================================================================
  // 【Step 4: 提取 6 面外墙通量分配至 6 * _np^2 个面元并构建归一化 CDF】
  // =========================================================================
  auto distribute_wall_flux = [&](const Eigen::VectorXd& sol, std::vector<double>& out_panel) {
    // 1. 底面 ZN (k = 1 连向 k = 0) 与顶面 ZP (k = _np - 1 连向 k = _np)
    const double g_bot = er_cell(0);
    const double g_top = er_cell(_np - 1);
    for (int i = 1; i < _np; ++i) {
      for (int j = 1; j < _np; ++j) {
        const double q_bot = 0.25 * g_bot * sol[dof_id(i, j, 1)];
        out_panel[panel_id(AxisDir::ZN, i - 1, j - 1)] += q_bot;
        out_panel[panel_id(AxisDir::ZN, i, j - 1)] += q_bot;
        out_panel[panel_id(AxisDir::ZN, i - 1, j)] += q_bot;
        out_panel[panel_id(AxisDir::ZN, i, j)] += q_bot;

        const double q_top = 0.25 * g_top * sol[dof_id(i, j, _np - 1)];
        out_panel[panel_id(AxisDir::ZP, i - 1, j - 1)] += q_top;
        out_panel[panel_id(AxisDir::ZP, i, j - 1)] += q_top;
        out_panel[panel_id(AxisDir::ZP, i - 1, j)] += q_top;
        out_panel[panel_id(AxisDir::ZP, i, j)] += q_top;
      }
    }

    // 2. 四个竖直侧面: 按下半控制体 er_cell(k-1) 与上半控制体 er_cell(k) 严格归属对应介质面元
    for (int k = 1; k < _np; ++k) {
      const double g_lo = 0.5 * er_cell(k - 1);
      const double g_hi = 0.5 * er_cell(k);

      for (int m = 1; m < _np; ++m) {
        // XN (i = 1, u = Y = m, v = Z = k) & XP (i = _np - 1, u = Y = m, v = Z = k)
        const double v_xn = sol[dof_id(1, m, k)];
        out_panel[panel_id(AxisDir::XN, m - 1, k - 1)] += 0.5 * g_lo * v_xn;
        out_panel[panel_id(AxisDir::XN, m, k - 1)] += 0.5 * g_lo * v_xn;
        out_panel[panel_id(AxisDir::XN, m - 1, k)] += 0.5 * g_hi * v_xn;
        out_panel[panel_id(AxisDir::XN, m, k)] += 0.5 * g_hi * v_xn;

        const double v_xp = sol[dof_id(_np - 1, m, k)];
        out_panel[panel_id(AxisDir::XP, m - 1, k - 1)] += 0.5 * g_lo * v_xp;
        out_panel[panel_id(AxisDir::XP, m, k - 1)] += 0.5 * g_lo * v_xp;
        out_panel[panel_id(AxisDir::XP, m - 1, k)] += 0.5 * g_hi * v_xp;
        out_panel[panel_id(AxisDir::XP, m, k)] += 0.5 * g_hi * v_xp;

        // YN (j = 1, u = X = m, v = Z = k) & YP (j = _np - 1, u = X = m, v = Z = k)
        const double v_yn = sol[dof_id(m, 1, k)];
        out_panel[panel_id(AxisDir::YN, m - 1, k - 1)] += 0.5 * g_lo * v_yn;
        out_panel[panel_id(AxisDir::YN, m, k - 1)] += 0.5 * g_lo * v_yn;
        out_panel[panel_id(AxisDir::YN, m - 1, k)] += 0.5 * g_hi * v_yn;
        out_panel[panel_id(AxisDir::YN, m, k)] += 0.5 * g_hi * v_yn;

        const double v_yp = sol[dof_id(m, _np - 1, k)];
        out_panel[panel_id(AxisDir::YP, m - 1, k - 1)] += 0.5 * g_lo * v_yp;
        out_panel[panel_id(AxisDir::YP, m, k - 1)] += 0.5 * g_lo * v_yp;
        out_panel[panel_id(AxisDir::YP, m - 1, k)] += 0.5 * g_hi * v_yp;
        out_panel[panel_id(AxisDir::YP, m, k)] += 0.5 * g_hi * v_yp;
      }
    }
  };

  distribute_wall_flux(g0, _panel_probs);
  distribute_wall_flux(gz, _panel_grad_z);
  distribute_wall_flux(gx, _panel_grad_x);

  // 构建 GFT CDF 与 Z / X 两个法向的正负半区重要性采样 CDF
  _gft_cdf.resize(total_panels, 0.0);
  double sum_p = 0.0;
  double sum_z_pos = 0.0;
  double sum_z_neg = 0.0;
  double sum_x_pos = 0.0;
  double sum_x_neg = 0.0;

  for (int pid = 0; pid < total_panels; ++pid) {
    _panel_probs[pid] = std::max(0.0, _panel_probs[pid]);
    sum_p += _panel_probs[pid];
    _gft_cdf[pid] = sum_p;

    const double wz = _panel_grad_z[pid];
    if (wz > 1e-15) {
      _z_grad_pos_panels.push_back(pid);
      sum_z_pos += wz;
      _z_grad_pos_cdf.push_back(sum_z_pos);
    } else if (wz < -1e-15) {
      _z_grad_neg_panels.push_back(pid);
      sum_z_neg += (-wz);
      _z_grad_neg_cdf.push_back(sum_z_neg);
    }

    const double wx = _panel_grad_x[pid];
    if (wx > 1e-15) {
      _x_grad_pos_panels.push_back(pid);
      sum_x_pos += wx;
      _x_grad_pos_cdf.push_back(sum_x_pos);
    } else if (wx < -1e-15) {
      _x_grad_neg_panels.push_back(pid);
      sum_x_neg += (-wx);
      _x_grad_neg_cdf.push_back(sum_x_neg);
    }
  }

  _k_unit_z = sum_z_pos + sum_z_neg;
  _k_unit_x = sum_x_pos + sum_x_neg;

  for (double& c : _gft_cdf) c /= sum_p;
  if (!_gft_cdf.empty()) _gft_cdf.back() = 1.0;

  for (double& c : _z_grad_pos_cdf) c /= sum_z_pos;
  if (!_z_grad_pos_cdf.empty()) _z_grad_pos_cdf.back() = 1.0;
  for (double& c : _z_grad_neg_cdf) c /= sum_z_neg;
  if (!_z_grad_neg_cdf.empty()) _z_grad_neg_cdf.back() = 1.0;

  for (double& c : _x_grad_pos_cdf) c /= sum_x_pos;
  if (!_x_grad_pos_cdf.empty()) _x_grad_pos_cdf.back() = 1.0;
  for (double& c : _x_grad_neg_cdf) c /= sum_x_neg;
  if (!_x_grad_neg_cdf.empty()) _x_grad_neg_cdf.back() = 1.0;
}

Point3D TwoLayerCubeTable::local_panel_center(int panel_idx) const {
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

Point3D TwoLayerCubeTable::sample_surface_hop(Point3D center, double side_len, Rng& rng) const {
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

Point3D TwoLayerCubeTable::sample_first_hop_with_u(Point3D center,
                                                   double side_len,
                                                   AxisDir normal_dir,
                                                   bool positive_weight_half,
                                                   double u_cdf,
                                                   double u_jit,
                                                   double v_jit) const {
  const std::vector<double>* cdf_ptr = nullptr;
  const std::vector<int>* panels_ptr = nullptr;

  if (normal_dir == AxisDir::ZP) {
    // 外法向 +Z：向外跳 (负权重 false) 对应 +W^(z) > 0；向内跳 (正权重 true) 对应 +W^(z) < 0
    cdf_ptr = positive_weight_half ? &_z_grad_neg_cdf : &_z_grad_pos_cdf;
    panels_ptr = positive_weight_half ? &_z_grad_neg_panels : &_z_grad_pos_panels;
  } else if (normal_dir == AxisDir::ZN) {
    // 外法向 -Z：法向导数为 -W^(z)，直接反选正负梯度表而不翻转 Z 坐标，保持水平介质层上下方向不变！
    cdf_ptr = positive_weight_half ? &_z_grad_pos_cdf : &_z_grad_neg_cdf;
    panels_ptr = positive_weight_half ? &_z_grad_pos_panels : &_z_grad_neg_panels;
  } else {
    // 四个水平法向 (±X, ±Y)：使用局部 +X 梯度表，随后绕竖直 Z 轴做水平正交旋转
    cdf_ptr = positive_weight_half ? &_x_grad_neg_cdf : &_x_grad_pos_cdf;
    panels_ptr = positive_weight_half ? &_x_grad_neg_panels : &_x_grad_pos_panels;
  }

  const auto it = std::lower_bound(cdf_ptr->begin(), cdf_ptr->end(), u_cdf);
  const std::size_t sub_idx = std::min<std::size_t>(
      static_cast<std::size_t>(it - cdf_ptr->begin()), panels_ptr->size() - 1);
  const PanelGeom& pg = _panels[static_cast<std::size_t>((*panels_ptr)[sub_idx])];

  const double u = pg.u0 + (pg.u1 - pg.u0) * u_jit;
  const double v = pg.v0 + (pg.v1 - pg.v0) * v_jit;

  Point3D lp{};
  switch (pg.face) {
    case AxisDir::XN: lp = {-0.5, u, v}; break;
    case AxisDir::XP: lp = {+0.5, u, v}; break;
    case AxisDir::YN: lp = {u, -0.5, v}; break;
    case AxisDir::YP: lp = {u, +0.5, v}; break;
    case AxisDir::ZN: lp = {u, v, -0.5}; break;
    case AxisDir::ZP: lp = {u, v, +0.5}; break;
  }

  Point3D rot = lp;
  switch (normal_dir) {
    case AxisDir::ZP:
    case AxisDir::ZN:
      rot = lp;
      break;
    case AxisDir::XP:
      rot = {+lp.x, +lp.y, +lp.z};
      break;
    case AxisDir::XN:
      rot = {-lp.x, -lp.y, +lp.z};
      break;
    case AxisDir::YP:
      rot = {-lp.y, +lp.x, +lp.z};
      break;
    case AxisDir::YN:
      rot = {+lp.y, -lp.x, +lp.z};
      break;
  }

  return {
      center.x + side_len * rot.x,
      center.y + side_len * rot.y,
      center.z + side_len * rot.z,
  };
}

LayeredGreenTableSet::LayeredGreenTableSet(const std::vector<DielectricPair>& pairs,
                                           int z_slots,
                                           int panels_per_edge)
    : _z_slots(z_slots) {
  if (pairs.empty()) {
    return;
  }

  static std::mutex cache_mutex;
  static std::unordered_map<std::string, std::unique_ptr<std::vector<TwoLayerCubeTable>>> cache;

  _pair_tables.resize(pairs.size(), nullptr);

  for (std::size_t i = 0; i < pairs.size(); ++i) {
    const double rho = pairs[i].er_above / pairs[i].er_below;
    const std::int64_t rho_key = static_cast<std::int64_t>(std::llround(rho * 1e6));
    const std::string key = std::to_string(panels_per_edge) + "_" + std::to_string(z_slots) +
                            "_" + std::to_string(rho_key);

    {
      std::lock_guard<std::mutex> lk(cache_mutex);
      const auto found = cache.find(key);
      if (found != cache.end()) {
        _pair_tables[i] = found->second.get();
        continue;
      }
    }

    auto built = std::make_unique<std::vector<TwoLayerCubeTable>>(
        static_cast<std::size_t>(z_slots));

    #pragma omp parallel for schedule(dynamic)
    for (int k = 1; k < z_slots; ++k) {
      (*built)[static_cast<std::size_t>(k)] =
          TwoLayerCubeTable(1.0, rho, k, z_slots, panels_per_edge);
    }

    {
      std::lock_guard<std::mutex> lk(cache_mutex);
      auto [it, inserted] = cache.emplace(key, std::move(built));
      (void)inserted;
      _pair_tables[i] = it->second.get();
    }
  }
}

const TwoLayerCubeTable& LayeredGreenTableSet::table(int pair_id, int slot_k) const {
  return _pair_tables.at(static_cast<std::size_t>(pair_id))->at(static_cast<std::size_t>(slot_k));
}

}  // namespace sfs::frw
