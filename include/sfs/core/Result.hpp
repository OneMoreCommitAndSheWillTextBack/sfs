#pragma once

#include <cstddef>
#include <vector>

namespace sfs {

struct SolveStats {
  double setup_ms = 0.0;          // 网格/矩阵组装或空间索引构建耗时 (ms)
  double solve_ms = 0.0;          // 线性系统求解或随机游走采样耗时 (ms)
  double total_ms = 0.0;          // 端到端总耗时 (ms)
  std::size_t num_unknowns = 0;   // FDM 待求自由度个数
  std::size_t num_walks = 0;      // FRW 实际执行的随机游走路径条数
  std::size_t iterations = 0;     // 迭代法步数
};

/**
 * 统一电容提取输出结构（兼容确定性 FDM 与蒙特卡洛 FRW）
 */
struct SolveResult {
  int master_id = 0;
  // Maxwell 电容矩阵第 master_id 行: C_{master, 0}, ..., C_{master, N-1}
  // 2D 单位: fF/um; 3D 单位: fF
  std::vector<double> capacitances;

  // 统计标准差 (FDM 恒为全 0; FRW 返回各电容估计值的蒙特卡洛标准误)
  std::vector<double> std_errors;

  SolveStats stats{};
};

}  // namespace sfs
