#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "sfs/core/Result.hpp"
#include "sfs/fdm/FDMConfig.hpp"

namespace sfs::fdm {

/**
 * 扁平 CSR 行组装缓冲，既可零拷贝喂入 HYPRE IJMatrix，也可快速转为 Eigen::SparseMatrix
 */
struct FlatCSRSystem {
  int num_rows = 0;
  std::vector<int> row_nnz;
  std::vector<int> row_indices;
  std::vector<int> cols;
  std::vector<double> vals;
  std::vector<double> rhs;
};

struct LinearSolveReport3D {
  std::size_t iterations = 0;
  double relative_residual = 0.0;
  bool converged = true;
  std::uint32_t warning_flags = SolveWarning::kNone;
};

/**
 * 求解 3D 对称正定稀疏线性系统 A * u = rhs，返回迭代步数、残差与收敛状态
 */
LinearSolveReport3D solve_spd_system_3d(const FlatCSRSystem& sys,
                                        const FDM3DConfig& config,
                                        std::vector<double>& out_u);

bool has_hypre_backend() noexcept;

}  // namespace sfs::fdm
