#pragma once

#include <string_view>

#include "sfs/core/Config.hpp"
#include "sfs/core/Status.hpp"

namespace sfs::fdm {

enum class LinearSolver3D {
  AUTO,           // 若启用了 HYPRE 则优先使用 BoomerAMG+PCG，否则自动使用 Eigen ICCG
  HYPRE_AMG_PCG,  // HYPRE BoomerAMG + PCG 代数多重网格
  EIGEN_ICCG,     // Eigen ConjugateGradient + IncompleteCholesky
  EIGEN_LDLT      // Eigen SimplicialLDLT 直接分解（适合中小规模网格验证）
};

Status parse_linear_solver_3d(std::string_view text, LinearSolver3D& out) noexcept;
std::string_view linear_solver_3d_name(LinearSolver3D solver) noexcept;

/**
 * 张量积网格生成公共参数（仅控制网格离散度与开放边界 Open 的外扩近似距离，不含任何物理边界条件）
 */
struct GridConfig {
  bool use_uniform_grid = false;  // true: 均匀切分; false: 双侧等比拉伸切分
  double h_min = 0.005;           // 导体边缘起始最小步长 (um)
  double stretch_ratio = 1.3;     // 相邻步长等比拉伸系数 (>= 1.0)
  double h_max = 1.0;             // 远端稀疏网格最大步长上限 (um)
  double open_padding_xy = 5.0;   // 侧面为 BoundaryMode::Open 时的外截断留白基准 (um)
  double open_padding_z = 5.0;    // 顶/底面为 BoundaryMode::Open 时的额外空气留白 (um)
  double coord_eps = 1e-6;        // 硬切分线去重容差 (um)

  Status check() const noexcept;
  void validate() const { ensure_ok(check()); }

  constexpr bool operator==(const GridConfig&) const = default;
};

/**
 * 2D 有限差分求解器配置（默认 h_min = 0.005 um，不含无意义的 3D 迭代求解器字段）
 */
struct FDM2DConfig {
  GridConfig grid{};
  ExecutionConfig exec{};

  static FDM2DConfig from_preset(AccuracyPreset preset) noexcept;
  static FDM2DConfig fast() noexcept { return from_preset(AccuracyPreset::Fast); }
  static FDM2DConfig balanced() noexcept { return from_preset(AccuracyPreset::Balanced); }
  static FDM2DConfig signoff() noexcept { return from_preset(AccuracyPreset::Signoff); }

  Status apply(const ParamTable& table) noexcept;
  void set_config(const ParamTable& table) { ensure_ok(apply(table)); }
  ParamTable to_table() const;

  Status check() const noexcept;
  void validate() const { ensure_ok(check()); }

  constexpr bool operator==(const FDM2DConfig&) const = default;
};

/**
 * 3D 有限差分求解器配置（结构体级显式默认 grid.h_min = 0.015 um，彻底消除构造函数隐式覆写陷阱）
 */
struct FDM3DConfig {
  static constexpr GridConfig default_grid_3d() noexcept {
    GridConfig g{};
    g.h_min = 0.015;
    return g;
  }

  GridConfig grid = default_grid_3d();
  LinearSolver3D linear_solver = LinearSolver3D::AUTO;
  double rtol = 1e-8;     // 迭代法相对残差阈值
  int max_iters = 500;    // 最大迭代步数
  ExecutionConfig exec{};

  static FDM3DConfig from_preset(AccuracyPreset preset) noexcept;
  static FDM3DConfig fast() noexcept { return from_preset(AccuracyPreset::Fast); }
  static FDM3DConfig balanced() noexcept { return from_preset(AccuracyPreset::Balanced); }
  static FDM3DConfig signoff() noexcept { return from_preset(AccuracyPreset::Signoff); }

  Status apply(const ParamTable& table) noexcept;
  void set_config(const ParamTable& table) { ensure_ok(apply(table)); }
  ParamTable to_table() const;

  Status check() const noexcept;
  void validate() const { ensure_ok(check()); }

  constexpr bool operator==(const FDM3DConfig&) const = default;
};

}  // namespace sfs::fdm
