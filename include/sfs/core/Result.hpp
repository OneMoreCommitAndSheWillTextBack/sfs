#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace sfs {

struct SolveStats {
  double setup_ms = 0.0;          // 网格/矩阵组装或空间索引构建耗时 (ms)
  double solve_ms = 0.0;          // 线性系统求解或随机游走采样耗时 (ms)
  double total_ms = 0.0;          // 端到端总耗时 (ms)
  std::size_t num_unknowns = 0;   // FDM 待求自由度个数
  std::size_t num_walks = 0;      // FRW 实际执行的随机游走路径条数
  std::size_t iterations = 0;     // 迭代法步数 / 采样批次数
};

/**
 * 细粒度子块标签 (Box::tag) 稀疏电容耦合条目（开启 enable_tag_attribution 时填充）
 *
 * 物理含义与精确守恒律：
 *   - src_tag     : 主导体 (master_id) 上电通量发出的子块 tag
 *   - dst_cond    : 吸收终点导体编号（>= 0 为信号导体；-1 代表底面衬底 / ground_shields / 无穷远 0V 参考地）
 *   - dst_tag     : 终点子块 tag（当 dst_cond == -1 时：命中 ground_shields 为该屏蔽块 tag，衬底/无穷远为 0）
 *   - capacitance : Maxwell 电容分量 (2D: fF/um; 3D: fF)
 *                   * 对固定 dst_cond >= 0 求和 sum_{src_tag, dst_tag} == capacitances[dst_cond]
 *                   * 当 dst_cond != master_id (含 dst_cond == -1) 时期望为负值，电路正值耦合电容为 -capacitance
 */
struct TagCoupling {
  int src_tag = 0;
  int dst_cond = -1;
  int dst_tag = 0;
  double capacitance = 0.0;
  double std_error = 0.0;
};

/**
 * 统一电容提取输出结构（兼容确定性 FDM 与蒙特卡洛 FRW，同时提供 Maxwell 矩阵视图与电路网表视图）
 */
struct SolveResult {
  int master_id = 0;

  // Maxwell 电容矩阵第 master_id 行: C_{master, 0}, ..., C_{master, N-1}
  // (对角元 C_{m,m} > 0，非对角元 C_{m,j} <= 0；2D 单位: fF/um, 3D 单位: fF)
  std::vector<double> capacitances;

  // 统计标准误 (FDM 恒为全 0; FRW 返回各电容估计值的 1-sigma 蒙特卡洛标准误)
  std::vector<double> std_errors;

  // 可选细粒度子块标签电容归属表（默认关闭时为空，零额外开销）
  std::vector<TagCoupling> tag_couplings;

  SolveStats stats{};

  // --- 纯物理电路等效视图辅助函数（零文件格式耦合，直接服务下游电路/RC 建模） ---

  // 主导体总自电容 C_{m, m} (> 0)
  double total_self_capacitance() const {
    if (master_id < 0 || static_cast<std::size_t>(master_id) >= capacitances.size()) {
      throw std::out_of_range("sfs::SolveResult::total_self_capacitance(): invalid master_id");
    }
    return capacitances[static_cast<std::size_t>(master_id)];
  }

  // 主导体对 0V 参考地（底面衬底 + ground_shields + 远场）的纯对地电容: C_gnd = C_{m,m} + sum_{j != m} C_{m,j}
  double ground_capacitance() const {
    double sum_row = 0.0;
    for (double c : capacitances) {
      sum_row += c;
    }
    return std::max(0.0, sum_row);
  }

  // 主导体与信号电极 cond_id (cond_id != master_id) 之间的正值电路耦合电容: C_couple = -C_{m, cond_id} >= 0
  double coupling_capacitance(int cond_id) const {
    if (cond_id < 0 || static_cast<std::size_t>(cond_id) >= capacitances.size()) {
      throw std::out_of_range("sfs::SolveResult::coupling_capacitance(): cond_id out of range");
    }
    if (cond_id == master_id) {
      return 0.0;
    }
    return std::max(0.0, -capacitances[static_cast<std::size_t>(cond_id)]);
  }
};

}  // namespace sfs
