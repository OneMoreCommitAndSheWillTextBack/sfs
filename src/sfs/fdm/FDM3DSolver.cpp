#include "sfs/fdm/FDM3DSolver.hpp"

#include <algorithm>
#include <chrono>
#include <limits>
#include <stdexcept>

#include "LinearSolver3D.hpp"
#include "TensorGrid.hpp"

namespace sfs::fdm {

FDM3DSolver::FDM3DSolver() {
  _config.h_min = 0.015;
}

FDM3DSolver::FDM3DSolver(const FDMConfig& config) : _config(config) {}

double FDM3DSolver::compute_padding_xy(double z_span) const {
  if (_config.padding_xy <= 0.0) {
    return 0.0;
  }
  return std::max(_config.padding_xy, 3.0 * z_span);
}

SolveResult FDM3DSolver::solve(const Scene3D& scene, int master_id) const {
  using Clock = std::chrono::steady_clock;
  const auto t_start = Clock::now();

  scene.validate();
  const int n_cond = static_cast<int>(scene.conductors.size());
  if (master_id < 0 || master_id >= n_cond) {
    throw std::out_of_range("sfs::fdm::FDM3DSolver::solve(): master_id out of range");
  }

  // ========== Step 1: 收集三维硬切分线并生成张量积网格轴 X, Y, Z ==========
  std::vector<double> x_anchors;
  std::vector<double> y_anchors;
  std::vector<double> z_anchors;

  double min_xl = std::numeric_limits<double>::infinity();
  double max_xr = -std::numeric_limits<double>::infinity();
  double min_yl = std::numeric_limits<double>::infinity();
  double max_yr = -std::numeric_limits<double>::infinity();
  double max_cond_zr = -std::numeric_limits<double>::infinity();

  for (const Conductor3D& cond : scene.conductors) {
    for (const Box3D& b : cond.blocks) {
      x_anchors.push_back(b.xl);
      x_anchors.push_back(b.xr);
      y_anchors.push_back(b.yl);
      y_anchors.push_back(b.yr);
      z_anchors.push_back(b.zl);
      z_anchors.push_back(b.zr);

      min_xl = std::min(min_xl, b.xl);
      max_xr = std::max(max_xr, b.xr);
      min_yl = std::min(min_yl, b.yl);
      max_yr = std::max(max_yr, b.yr);
      max_cond_zr = std::max(max_cond_zr, b.zr);
    }
  }
  for (const Box3D& g : scene.ground_shields) {
    x_anchors.push_back(g.xl);
    x_anchors.push_back(g.xr);
    y_anchors.push_back(g.yl);
    y_anchors.push_back(g.yr);
    z_anchors.push_back(g.zl);
    z_anchors.push_back(g.zr);

    min_xl = std::min(min_xl, g.xl);
    max_xr = std::max(max_xr, g.xr);
    min_yl = std::min(min_yl, g.yl);
    max_yr = std::max(max_yr, g.yr);
    max_cond_zr = std::max(max_cond_zr, g.zr);
  }

  double min_diel_z0 = std::numeric_limits<double>::infinity();
  double max_diel_z1 = -std::numeric_limits<double>::infinity();
  for (const DielectricLayer& layer : scene.dielectric_layers) {
    z_anchors.push_back(layer.z0);
    z_anchors.push_back(layer.z1);
    min_diel_z0 = std::min(min_diel_z0, layer.z0);
    max_diel_z1 = std::max(max_diel_z1, layer.z1);
  }

  if (_config.padding_z_top > 0.0 && max_diel_z1 < max_cond_zr + _config.padding_z_top) {
    max_diel_z1 = max_cond_zr + _config.padding_z_top;
    z_anchors.push_back(max_diel_z1);
  }

  const double pad_xy = compute_padding_xy(max_cond_zr - min_diel_z0);
  if (pad_xy > 0.0) {
    x_anchors.push_back(min_xl - pad_xy);
    x_anchors.push_back(max_xr + pad_xy);
    y_anchors.push_back(min_yl - pad_xy);
    y_anchors.push_back(max_yr + pad_xy);
  }

  const std::vector<double> X = build_axis_1d(x_anchors, _config);
  const std::vector<double> Y = build_axis_1d(y_anchors, _config);
  const std::vector<double> Z = build_axis_1d(z_anchors, _config);
  const int Nx = static_cast<int>(X.size());
  const int Ny = static_cast<int>(Y.size());
  const int Nz = static_cast<int>(Z.size());

  // ========== Step 2: 预计算层介电常数 & 分类标记三维网格节点 ==========
  std::vector<double> layer_eps(std::max(0, Nz - 1), 0.0);
  for (int k = 0; k < Nz - 1; ++k) {
    layer_eps[k] = lookup_eps_at_z(scene.dielectric_layers, 0.5 * (Z[k] + Z[k + 1]));
  }

  auto dx_at = [&](int i) -> double { return (i >= 0 && i < Nx - 1) ? (X[i + 1] - X[i]) : 0.0; };
  auto dy_at = [&](int j) -> double { return (j >= 0 && j < Ny - 1) ? (Y[j + 1] - Y[j]) : 0.0; };
  auto dz_at = [&](int k) -> double { return (k >= 0 && k < Nz - 1) ? (Z[k + 1] - Z[k]) : 0.0; };
  auto eps_at = [&](int i, int j, int k) -> double {
    return (i >= 0 && i < Nx - 1 && j >= 0 && j < Ny - 1 && k >= 0 && k < Nz - 1) ? layer_eps[k]
                                                                                   : 0.0;
  };

  const int total_nodes = Nx * Ny * Nz;
  std::vector<int> node_cond(total_nodes, -1);
  std::vector<int> dof_id(total_nodes, -1);
  std::vector<double> fixed_volt(total_nodes, 0.0);

  const double tol = _config.coord_eps;
  auto find_enclosing_conductor = [&](double x, double y, double z) -> int {
    for (int cid = 0; cid < n_cond; ++cid) {
      for (const Box3D& b : scene.conductors[cid].blocks) {
        if (x >= b.xl - tol && x <= b.xr + tol && y >= b.yl - tol && y <= b.yr + tol &&
            z >= b.zl - tol && z <= b.zr + tol) {
          return cid;
        }
      }
    }
    return -1;
  };

  auto is_in_ground_shield = [&](double x, double y, double z) -> bool {
    for (const Box3D& g : scene.ground_shields) {
      if (x >= g.xl - tol && x <= g.xr + tol && y >= g.yl - tol && y <= g.yr + tol &&
          z >= g.zl - tol && z <= g.zr + tol) {
        return true;
      }
    }
    return false;
  };

  int num_unk = 0;
  for (int k = 0; k < Nz; ++k) {
    for (int j = 0; j < Ny; ++j) {
      for (int i = 0; i < Nx; ++i) {
        const int p = (k * Ny + j) * Nx + i;
        const int cid = find_enclosing_conductor(X[i], Y[j], Z[k]);
        if (cid >= 0) {
          node_cond[p] = cid;
          fixed_volt[p] = (cid == master_id) ? 1.0 : 0.0;
        } else if ((_config.ground_bottom && k == 0) || is_in_ground_shield(X[i], Y[j], Z[k])) {
          node_cond[p] = -2;
          fixed_volt[p] = 0.0;
        } else {
          dof_id[p] = num_unk++;
        }
      }
    }
  }

  // ========== Step 3: 四象限控制体分解组装七点扁平 CSR 稀疏系统 ==========
  auto calc_Gx = [&](int i, int j, int k) -> double {
    if (i < 0 || i >= Nx - 1) return 0.0;
    double num = 0.0;
    for (int b = 0; b <= 1; ++b) {
      for (int c = 0; c <= 1; ++c) {
        num += eps_at(i, j - b, k - c) * dy_at(j - b) * dz_at(k - c);
      }
    }
    return num / (4.0 * dx_at(i));
  };
  auto calc_Gy = [&](int i, int j, int k) -> double {
    if (j < 0 || j >= Ny - 1) return 0.0;
    double num = 0.0;
    for (int a = 0; a <= 1; ++a) {
      for (int c = 0; c <= 1; ++c) {
        num += eps_at(i - a, j, k - c) * dx_at(i - a) * dz_at(k - c);
      }
    }
    return num / (4.0 * dy_at(j));
  };
  auto calc_Gz = [&](int i, int j, int k) -> double {
    if (k < 0 || k >= Nz - 1) return 0.0;
    double num = 0.0;
    for (int a = 0; a <= 1; ++a) {
      for (int b = 0; b <= 1; ++b) {
        num += eps_at(i - a, j - b, k) * dx_at(i - a) * dy_at(j - b);
      }
    }
    return num / (4.0 * dz_at(k));
  };

  struct Neighbor3D {
    int ni;
    int nj;
    int nk;
    double G;
  };

  FlatCSRSystem sys;
  sys.num_rows = num_unk;
  sys.row_nnz.assign(static_cast<std::size_t>(num_unk), 0);
  sys.row_indices.resize(static_cast<std::size_t>(num_unk));
  sys.rhs.assign(static_cast<std::size_t>(num_unk), 0.0);
  sys.cols.reserve(static_cast<std::size_t>(num_unk) * 7);
  sys.vals.reserve(static_cast<std::size_t>(num_unk) * 7);

  for (int k = 0; k < Nz; ++k) {
    for (int j = 0; j < Ny; ++j) {
      for (int i = 0; i < Nx; ++i) {
        const int p = (k * Ny + j) * Nx + i;
        const int row = dof_id[p];
        if (row < 0) continue;

        sys.row_indices[row] = row;
        const Neighbor3D nbrs[6] = {
            {i + 1, j, k, calc_Gx(i, j, k)},
            {i - 1, j, k, calc_Gx(i - 1, j, k)},
            {i, j + 1, k, calc_Gy(i, j, k)},
            {i, j - 1, k, calc_Gy(i, j - 1, k)},
            {i, j, k + 1, calc_Gz(i, j, k)},
            {i, j, k - 1, calc_Gz(i, j, k - 1)},
        };

        double diag = 0.0;
        int nnz = 1;
        const std::size_t diag_pos = sys.vals.size();
        sys.cols.push_back(row);
        sys.vals.push_back(0.0);

        for (const Neighbor3D& nb : nbrs) {
          if (nb.G == 0.0) continue;
          diag += nb.G;
          const int q = (nb.nk * Ny + nb.nj) * Nx + nb.ni;
          if (dof_id[q] >= 0) {
            sys.cols.push_back(dof_id[q]);
            sys.vals.push_back(-nb.G);
            ++nnz;
          } else {
            sys.rhs[row] += nb.G * fixed_volt[q];
          }
        }
        sys.vals[diag_pos] = diag;
        sys.row_nnz[row] = nnz;
      }
    }
  }
  const auto t_setup_done = Clock::now();

  // ========== Step 4: 调用 3D 稀疏线性求解器 (HYPRE AMG-PCG / Eigen ICCG) ==========
  std::vector<double> u_sol;
  const std::size_t iters = solve_spd_system_3d(sys, _config, u_sol);
  const auto t_solve_done = Clock::now();

  std::vector<double> phi(total_nodes, 0.0);
  for (int p = 0; p < total_nodes; ++p) {
    phi[p] = (dof_id[p] >= 0) ? u_sol[dof_id[p]] : fixed_volt[p];
  }

  // ========== Step 5: 对偶半步高斯面六方向通量求和提取电容 ==========
  SolveResult result;
  result.master_id = master_id;
  result.capacitances.assign(static_cast<std::size_t>(n_cond), 0.0);
  result.std_errors.assign(static_cast<std::size_t>(n_cond), 0.0);

  for (int k = 0; k < Nz; ++k) {
    for (int j = 0; j < Ny; ++j) {
      for (int i = 0; i < Nx; ++i) {
        const int p = (k * Ny + j) * Nx + i;
        const int cid = node_cond[p];
        if (cid < 0) continue;

        const Neighbor3D nbrs[6] = {
            {i + 1, j, k, calc_Gx(i, j, k)},
            {i - 1, j, k, calc_Gx(i - 1, j, k)},
            {i, j + 1, k, calc_Gy(i, j, k)},
            {i, j - 1, k, calc_Gy(i, j - 1, k)},
            {i, j, k + 1, calc_Gz(i, j, k)},
            {i, j, k - 1, calc_Gz(i, j, k - 1)},
        };

        for (const Neighbor3D& nb : nbrs) {
          if (nb.G == 0.0) continue;
          const int q = (nb.nk * Ny + nb.nj) * Nx + nb.ni;
          if (node_cond[q] != cid) {
            result.capacitances[cid] += nb.G * (phi[p] - phi[q]);
          }
        }
      }
    }
  }

  const auto t_end = Clock::now();
  result.stats.setup_ms = std::chrono::duration<double, std::milli>(t_setup_done - t_start).count();
  result.stats.solve_ms =
      std::chrono::duration<double, std::milli>(t_solve_done - t_setup_done).count();
  result.stats.total_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
  result.stats.num_unknowns = static_cast<std::size_t>(num_unk);
  result.stats.iterations = iters;
  return result;
}

}  // namespace sfs::fdm
