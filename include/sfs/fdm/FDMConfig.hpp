#pragma once

namespace sfs::fdm {

enum class LinearSolver3D {
  AUTO,           // 若启用了 HYPRE 则优先使用 BoomerAMG+PCG，否则自动使用 Eigen ICCG
  HYPRE_AMG_PCG,  // HYPRE BoomerAMG + PCG 代数多重网格
  EIGEN_ICCG,     // Eigen ConjugateGradient + IncompleteCholesky
  EIGEN_LDLT      // Eigen SimplicialLDLT 直接分解（适合小网格验证）
};

struct FDMConfig {
  // --- 网格生成控制参数 ---
  bool use_uniform_grid = false;  // true: 均匀切分; false: 双侧等比拉伸切分
  double h_min = 0.005;           // 导体边缘起始最小步长 (um)，3D 求解器构造默认设为 0.015
  double stretch_ratio = 1.3;     // 相邻步长等比拉伸系数
  double h_max = 1.0;             // 远端稀疏网格最大步长上限 (um)
  double padding_xy = 5.0;        // 侧面外截断边界留白基准 (um)
  double padding_z_top = 5.0;     // 顶面高空额外空气留白 (um)
  double coord_eps = 1e-6;        // 硬切分线去重容差 (um)

  // --- 外边界条件开关 ---
  bool ground_bottom = true;      // true: 底面 z = Z_min 接地 0V; false: 底面齐次 Neumann

  // --- 3D 线性求解器参数 ---
  LinearSolver3D solver_3d = LinearSolver3D::AUTO;
  double rtol = 1e-8;             // 迭代法相对残差阈值
  int max_iters = 500;            // 最大迭代步数
};

}  // namespace sfs::fdm
