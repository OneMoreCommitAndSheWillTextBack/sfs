#include "sfs/fdm/FDM3DSolver.hpp"

#include <algorithm>
#include <chrono>
#include <limits>

#include "LinearSolver3D.hpp"
#include "TensorGrid.hpp"

namespace sfs::fdm {

FDM3DSolver::FDM3DSolver(const FDM3DConfig& config) : _config(config) {
  _config.validate();
}

FDM3DSolver::FDM3DSolver(const ParamTable& table) {
  _config.set_config(table);
}

void FDM3DSolver::set_config(const FDM3DConfig& config) {
  config.validate();
  _config = config;
}

double FDM3DSolver::compute_open_padding_xy(double z_span) const noexcept {
  if (_config.grid.open_padding_xy <= 0.0) {
    return 0.0;
  }
  return std::max(_config.grid.open_padding_xy, 3.0 * z_span);
}

SolveResult FDM3DSolver::solve(const Scene3D& scene, int master_id) const {
  using Clock = std::chrono::steady_clock;
  const auto t_start = Clock::now();

  ensure_ok(check_support(scene));
  _config.validate();

  const int n_cond = static_cast<int>(scene.conductors.size());
  if (master_id < 0 || master_id >= n_cond) {
    throw_status_error(Status::error(
        ErrorCode::IndexOutOfRange,
        "sfs::fdm::FDM3DSolver::solve(): master_id out of range"));
  }

  const DomainBoundary3D& bnd = scene.boundary;

  // ========== Step 1: 收集三维硬切分线并按六向物理外边界生成张量积网格轴 X, Y, Z ==========
  std::vector<double> x_anchors;
  std::vector<double> y_anchors;
  std::vector<double> z_anchors;

  double min_xl = std::numeric_limits<double>::infinity();
  double max_xr = -std::numeric_limits<double>::infinity();
  double min_yl = std::numeric_limits<double>::infinity();
  double max_yr = -std::numeric_limits<double>::infinity();
  double min_cond_zl = std::numeric_limits<double>::infinity();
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
      min_cond_zl = std::min(min_cond_zl, b.zl);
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
    min_cond_zl = std::min(min_cond_zl, g.zl);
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

  if (bnd.explicit_domain.has_value()) {
    const Box3D& dom = *bnd.explicit_domain;
    x_anchors.push_back(dom.xl);
    x_anchors.push_back(dom.xr);
    y_anchors.push_back(dom.yl);
    y_anchors.push_back(dom.yr);
    z_anchors.push_back(dom.zl);
    z_anchors.push_back(dom.zr);
    min_xl = std::min(min_xl, dom.xl);
    max_xr = std::max(max_xr, dom.xr);
    min_yl = std::min(min_yl, dom.yl);
    max_yr = std::max(max_yr, dom.yr);
    min_diel_z0 = std::min(min_diel_z0, dom.zl);
    max_diel_z1 = std::max(max_diel_z1, dom.zr);
    min_cond_zl = std::min(min_cond_zl, dom.zl);
    max_cond_zr = std::max(max_cond_zr, dom.zr);
  }

  const double z_base_ref = std::min(min_diel_z0, min_cond_zl);
  const double pad_z = _config.grid.open_padding_z;

  if (bnd.zr == BoundaryMode::Open && pad_z > 0.0 && max_diel_z1 < max_cond_zr + pad_z) {
    z_anchors.push_back(max_cond_zr + pad_z);
  }
  if (bnd.zl == BoundaryMode::Open && pad_z > 0.0 && z_base_ref > min_cond_zl - pad_z) {
    z_anchors.push_back(min_cond_zl - pad_z);
  }

  const double pad_xy = compute_open_padding_xy(max_cond_zr - min_diel_z0);
  if (bnd.xl == BoundaryMode::Open && pad_xy > 0.0) {
    x_anchors.push_back(min_xl - pad_xy);
  }
  if (bnd.xr == BoundaryMode::Open && pad_xy > 0.0) {
    x_anchors.push_back(max_xr + pad_xy);
  }
  if (bnd.yl == BoundaryMode::Open && pad_xy > 0.0) {
    y_anchors.push_back(min_yl - pad_xy);
  }
  if (bnd.yr == BoundaryMode::Open && pad_xy > 0.0) {
    y_anchors.push_back(max_yr + pad_xy);
  }

  if (bnd.explicit_domain.has_value()) {
    const Box3D& dom = *bnd.explicit_domain;
    auto clip_vec = [](std::vector<double>& v, bool clip_lo, double lo, bool clip_hi, double hi) {
      for (double& c : v) {
        if (clip_lo && c < lo) c = lo;
        if (clip_hi && c > hi) c = hi;
      }
    };
    clip_vec(x_anchors, bnd.xl != BoundaryMode::Open, dom.xl, bnd.xr != BoundaryMode::Open, dom.xr);
    clip_vec(y_anchors, bnd.yl != BoundaryMode::Open, dom.yl, bnd.yr != BoundaryMode::Open, dom.yr);
    clip_vec(z_anchors, bnd.zl != BoundaryMode::Open, dom.zl, bnd.zr != BoundaryMode::Open, dom.zr);
  }

  const std::vector<double> X = build_axis_1d(x_anchors, _config.grid);
  const std::vector<double> Y = build_axis_1d(y_anchors, _config.grid);
  const std::vector<double> Z = build_axis_1d(z_anchors, _config.grid);
  const int Nx = static_cast<int>(X.size());
  const int Ny = static_cast<int>(Y.size());
  const int Nz = static_cast<int>(Z.size());

  // ========== Step 2: 预计算层介电常数 & 分类标记三维网格节点 ==========
  std::vector<double> layer_eps(std::max(0, Nz - 1), 0.0);
  for (int k = 0; k < Nz - 1; ++k) {
    layer_eps[k] =
        lookup_eps_at_z(scene.dielectric_layers, 0.5 * (Z[k] + Z[k + 1]), scene.background_er);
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

  const double tol = _config.grid.coord_eps;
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

  auto is_on_grounded_wall = [&](int i, int j, int k) -> bool {
    return (bnd.zl == BoundaryMode::Grounded && k == 0) ||
           (bnd.zr == BoundaryMode::Grounded && k == Nz - 1) ||
           (bnd.xl == BoundaryMode::Grounded && i == 0) ||
           (bnd.xr == BoundaryMode::Grounded && i == Nx - 1) ||
           (bnd.yl == BoundaryMode::Grounded && j == 0) ||
           (bnd.yr == BoundaryMode::Grounded && j == Ny - 1);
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
        } else if (is_on_grounded_wall(i, j, k) || is_in_ground_shield(X[i], Y[j], Z[k])) {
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

  const bool has_any_grounded_wall =
      (bnd.xl == BoundaryMode::Grounded) || (bnd.xr == BoundaryMode::Grounded) ||
      (bnd.yl == BoundaryMode::Grounded) || (bnd.yr == BoundaryMode::Grounded) ||
      (bnd.zl == BoundaryMode::Grounded) || (bnd.zr == BoundaryMode::Grounded);
  const double cond_cx = 0.5 * (min_xl + max_xr);
  const double cond_cy = 0.5 * (min_yl + max_yr);
  const double cond_cz = 0.5 * (min_cond_zl + max_cond_zr);

  // 当六面均无 0V 接地边壁（如全开放自由空间 open_space）时，在 Open 截断远场边壁施加三维单极子渐近辐射
  // Robin 边界条件: -eps * d(phi)/dn = eps * ((r - r_c) . n_hat / |r - r_c|^2) * phi -> phi(inf) = 0
  auto calc_open_robin_G = [&](int i, int j, int k) -> double {
    if (has_any_grounded_wall) {
      return 0.0;
    }
    const bool on_open =
        (i == 0 && bnd.xl == BoundaryMode::Open) ||
        (i == Nx - 1 && bnd.xr == BoundaryMode::Open) ||
        (j == 0 && bnd.yl == BoundaryMode::Open) ||
        (j == Ny - 1 && bnd.yr == BoundaryMode::Open) ||
        (k == 0 && bnd.zl == BoundaryMode::Open) ||
        (k == Nz - 1 && bnd.zr == BoundaryMode::Open);
    if (!on_open) {
      return 0.0;
    }

    const double rx = X[i] - cond_cx;
    const double ry = Y[j] - cond_cy;
    const double rz = Z[k] - cond_cz;
    const double r2 = rx * rx + ry * ry + rz * rz;
    if (!(r2 > 1e-18)) {
      return 0.0;
    }

    double g_inf = 0.0;
    if (i == 0 && bnd.xl == BoundaryMode::Open && Nx > 1) {
      const double eps_area = calc_Gx(0, j, k) * dx_at(0);
      g_inf += eps_area * std::max(0.0, -rx) / r2;
    }
    if (i == Nx - 1 && bnd.xr == BoundaryMode::Open && Nx > 1) {
      const double eps_area = calc_Gx(Nx - 2, j, k) * dx_at(Nx - 2);
      g_inf += eps_area * std::max(0.0, +rx) / r2;
    }
    if (j == 0 && bnd.yl == BoundaryMode::Open && Ny > 1) {
      const double eps_area = calc_Gy(i, 0, k) * dy_at(0);
      g_inf += eps_area * std::max(0.0, -ry) / r2;
    }
    if (j == Ny - 1 && bnd.yr == BoundaryMode::Open && Ny > 1) {
      const double eps_area = calc_Gy(i, Ny - 2, k) * dy_at(Ny - 2);
      g_inf += eps_area * std::max(0.0, +ry) / r2;
    }
    if (k == 0 && bnd.zl == BoundaryMode::Open && Nz > 1) {
      const double eps_area = calc_Gz(i, j, 0) * dz_at(0);
      g_inf += eps_area * std::max(0.0, -rz) / r2;
    }
    if (k == Nz - 1 && bnd.zr == BoundaryMode::Open && Nz > 1) {
      const double eps_area = calc_Gz(i, j, Nz - 2) * dz_at(Nz - 2);
      g_inf += eps_area * std::max(0.0, +rz) / r2;
    }
    return g_inf;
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

        double diag = calc_open_robin_G(i, j, k);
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
  const LinearSolveReport3D lin_rep = solve_spd_system_3d(sys, _config, u_sol);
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
  result.stats.iterations = lin_rep.iterations;
  result.stats.converged = lin_rep.converged;
  result.stats.achieved_error = lin_rep.relative_residual;
  result.stats.warning_flags = lin_rep.warning_flags;
  return result;
}

}  // namespace sfs::fdm
