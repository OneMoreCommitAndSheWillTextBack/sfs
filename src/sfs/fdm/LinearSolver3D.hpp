#pragma once

#include <cstddef>
#include <vector>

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

/**
 * 求解 3D 对称正定稀疏线性系统 A * u = rhs，返回实际迭代步数
 */
std::size_t solve_spd_system_3d(const FlatCSRSystem& sys,
                                const FDMConfig& config,
                                std::vector<double>& out_u);

bool has_hypre_backend();

}  // namespace sfs::fdm
