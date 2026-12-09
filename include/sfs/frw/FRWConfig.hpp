#pragma once

#include <cstddef>
#include <cstdint>

#include "sfs/core/Config.hpp"
#include "sfs/core/Status.hpp"

namespace sfs::frw {

/**
 * FRW 场景预编译配置（绑定 CompiledScene3D：控制空间索引构建、预特征化格林表精度与开放空间逃逸半径）
 *
 * 与单网求解配置 FRWSolveConfig 在类型上严格解耦，杜绝全芯片一次编译后逐网提取时的参数冲突与静默失效。
 */
struct FRWCompileConfig {
  bool enable_layered_diel = true;        // true: 构建跨水平介质分界面双层伴随 FDM 格林表
  int unit_cube_panels = 32;              // 3D 单位立方体单边离散面元数 N_p (偶数且被 diel_z_slots 整除)
  int diel_z_slots = 16;                  // 双层立方体界面高度分档数 N_z (偶数 >= 4)
  double open_kill_radius_factor = 15.0;  // 开放空间 (BoundaryMode::Open) 远场 0V 逃逸截断半径倍数
  int octree_max_depth = 8;               // 自适应四叉/八叉树最大细分深度
  int octree_leaf_max_cands = 12;         // 八叉树叶节点停止分裂的目标候选盒阈值
  ExecutionConfig exec{};                 // 控制预计算多层格林表时的并行线程数 (默认 num_threads = 1)

  static FRWCompileConfig from_preset(AccuracyPreset preset) noexcept;
  static FRWCompileConfig fast() noexcept { return from_preset(AccuracyPreset::Fast); }
  static FRWCompileConfig balanced() noexcept { return from_preset(AccuracyPreset::Balanced); }
  static FRWCompileConfig signoff() noexcept { return from_preset(AccuracyPreset::Signoff); }

  Status apply(const ParamTable& table) noexcept;
  void set_config(const ParamTable& table) { ensure_ok(apply(table)); }
  ParamTable to_table() const;

  Status check() const noexcept;
  void validate() const { ensure_ok(check()); }

  constexpr bool operator==(const FRWCompileConfig&) const = default;
};

/**
 * FRW 逐网采样求解配置（绑定 FRW3DSolver / FRW2DSolver::solve：支持同一 CompiledScene3D 按关键网/普通网弹性调参）
 */
struct FRWSolveConfig {
  // --- 蒙特卡洛收敛准则与采样预算 ---
  double target_rel_error = 0.01;           // 主导体自电容 C_mm 的 1-sigma 相对标准误停止阈值 (0 表示跑满 max_walks)
  double target_coupling_rel_error = 0.0;   // > 0 时启用显著耦合邻居 C_mj 联合相对标准误监控
  double coupling_min_ratio = 0.05;         // 显著耦合邻居判定比值阈值: |C_mj| >= coupling_min_ratio * C_mm
  std::size_t min_walks = 4096;             // 最少采样组数（防止极小样本偶然提前触发停止）
  std::size_t max_walks = 2000000;          // 最大采样组数上限（若 use_antithetic=true，1 组含正负对偶 2 条路径）
  std::size_t batch_size = 4096;            // 每批并行归约与在线收敛检查的样本粒度
  std::uint64_t seed = 20261207ULL;         // 确定性随机数种子

  // --- 方差缩减、细粒度输出与游走护栏 ---
  bool use_antithetic = true;               // true: 开启广义对偶负相关采样 (S1+ 与 S1- 成对抵消方差)
  bool report_subnode_couplings = false;    // true: 输出按 Box::tag 细分的稀疏子节点耦合表 tag_couplings
  double absorb_eps = 1e-6;                 // 贴靠导体/接地表面的真实吸收距离容差 (um)
  double default_inflate = 0.5;             // 某方向外侧无邻近导体时的默认高斯面外扩基准距离 (um)
  int max_hops_per_walk = 500;              // 单条马尔可夫路径最大跳跃步数护栏
  double halo_margin = 0.0;                 // > 0 时启用以主导体包围盒外扩 halo_margin (um) 的局部电屏蔽截断框
  double open_kill_radius_factor = 15.0;    // 供无预编译场景的 FRW2DSolver 使用的开放空间逃逸半径倍数

  ExecutionConfig exec{};                   // 采样并行线程控制 (默认 num_threads = 1)

  static FRWSolveConfig from_preset(AccuracyPreset preset) noexcept;
  static FRWSolveConfig fast() noexcept { return from_preset(AccuracyPreset::Fast); }
  static FRWSolveConfig balanced() noexcept { return from_preset(AccuracyPreset::Balanced); }
  static FRWSolveConfig signoff() noexcept { return from_preset(AccuracyPreset::Signoff); }

  Status apply(const ParamTable& table) noexcept;
  void set_config(const ParamTable& table) { ensure_ok(apply(table)); }
  ParamTable to_table() const;

  Status check() const noexcept;
  void validate() const { ensure_ok(check()); }

  constexpr bool operator==(const FRWSolveConfig&) const = default;
};

}  // namespace sfs::frw
