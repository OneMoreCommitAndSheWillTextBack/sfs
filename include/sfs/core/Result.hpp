#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "sfs/core/Status.hpp"

namespace sfs {

/**
 * 运行期非致命算法诊断警告位掩码（正常返回 SolveResult，供宿主工具记录日志或决策）
 */
namespace SolveWarning {
inline constexpr std::uint32_t kNone                   = 0u;
inline constexpr std::uint32_t kMaxItersReached        = 1u << 0;  // 迭代线性求解达到 max_iters 未达 rtol
inline constexpr std::uint32_t kMaxWalksReached        = 1u << 1;  // FRW 达到 max_walks 未达目标相对标准误
inline constexpr std::uint32_t kWalkHopsTruncated      = 1u << 2;  // 存在随机游走超过 max_hops_per_walk 截断
inline constexpr std::uint32_t kFallbackPreconditioner = 1u << 3;  // 3D ICCG 分解回退至对角预条件 CG
}  // namespace SolveWarning

/**
 * 细粒度电通量吸收终点物理类别（彻底区分信号导体、电源地屏蔽条、底面硅衬底与无穷远/Halo 逃逸）
 */
enum class CouplingSink : std::uint8_t {
  SignalConductor = 0,  // 命中信号电极 (dst_cond >= 0)
  GroundShield = 1,     // 命中 ground_shields 中的 0V 屏蔽金属 (dst_cond == -1, dst_tag 为该屏蔽块 tag)
  BoundaryGround = 2,   // 命中外边界 Grounded 0V 墙 / 底面硅衬底 (dst_cond == -1, dst_tag == 0)
  FarFieldOrHalo = 3    // 开放无穷远逃逸、Halo 屏蔽框截断或最大步数截断 (dst_cond == -1, dst_tag == 0)
};

struct SolveStats {
  double setup_ms = 0.0;              // 网格/矩阵组装或空间索引构建耗时 (ms)
  double solve_ms = 0.0;              // 线性系统求解或随机游走采样耗时 (ms)
  double total_ms = 0.0;              // 端到端总耗时 (ms)
  std::size_t num_unknowns = 0;       // FDM 待求自由度个数
  std::size_t num_walks = 0;          // FRW 实际执行的随机游走路径总条数
  std::size_t iterations = 0;         // 迭代法步数 / 采样批次数

  bool converged = true;              // 是否在预算上限内达到目标精度 (rtol 或目标相对误差)
  double achieved_error = 0.0;        // FDM: 最终相对残差; FRW: 主导体 C_mm 最终 1-sigma 相对标准误
  std::size_t truncated_walks = 0;    // FRW 超过 max_hops_per_walk 被迫截断的路径条数
  std::uint32_t warning_flags = 0;    // SolveWarning 位掩码组合

  constexpr bool has_warning(std::uint32_t flag) const noexcept {
    return (warning_flags & flag) != 0u;
  }
};

/**
 * 细粒度子节点标签 (Box::tag) 稀疏电容耦合条目（开启 report_subnode_couplings 时填充）
 *
 * 物理含义与精确守恒律：
 *   - src_tag     : 主导体 (master_id) 上电通量发出的子块 tag
 *   - dst_cond    : 吸收终点导体编号（>= 0 为信号导体；-1 代表 0V 参考地归宿，具体类别见 sink）
 *   - dst_tag     : 终点子块 tag（当 sink == GroundShield 时为该屏蔽块 tag；衬底与远场为 0）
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
  CouplingSink sink = CouplingSink::SignalConductor;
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
      throw_status_error(Status::error(
          ErrorCode::IndexOutOfRange,
          "sfs::SolveResult::total_self_capacitance(): invalid master_id"));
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
      throw_status_error(Status::error(
          ErrorCode::IndexOutOfRange,
          "sfs::SolveResult::coupling_capacitance(): cond_id out of range"));
    }
    if (cond_id == master_id) {
      return 0.0;
    }
    return std::max(0.0, -capacitances[static_cast<std::size_t>(cond_id)]);
  }
};

}  // namespace sfs
