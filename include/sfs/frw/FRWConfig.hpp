#pragma once

#include <cstddef>
#include <cstdint>

namespace sfs::frw {

/**
 * 悬浮随机行走法 (FRW) 求解配置参数
 * 对应《FRW悬浮随机行走电容求解原理与实现指南.md》2.4 节与第 4 部分
 */
struct FRWConfig {
  // --- 蒙特卡洛收敛与采样规模控制（指南 2.4 节） ---
  double target_rel_error = 0.01;     // 主导体自电容 C_mm 的 1-sigma 相对标准误停止阈值 (默认 1%)
  std::size_t min_walks = 4096;       // 最少采样数（防止极小样本偶然提前触发停止）
  std::size_t max_walks = 2000000;    // 最大采样数上限（若开启 use_antithetic，1 次采样含正负配对 2 条路径）
  std::size_t batch_size = 4096;      // 每批 OpenMP 并行归约与收敛检查的样本粒度
  std::uint64_t seed = 20261207ULL;   // 确定性随机数基础种子（与线程数无关，100% 可复现）

  // --- 方差缩减与多层异质介质开关（指南 3.3 & 4.2 节） ---
  bool use_antithetic = true;         // true: 开启 2026 广义对偶采样 (S1+ 与 S1- 成对反向抵消方差)
  bool enable_layered_diel = true;    // true: 启用跨介质分界面双层预特征化格林表 + 缩格对齐
  int diel_z_slots = 16;              // 双层单位立方体界面高度分档数 N_z (需为偶数且整除 unit_cube_panels)

  // --- 几何、边界与细粒度输出开关（指南 3.4 & 4.1 & 4.3 节） ---
  bool ground_bottom = true;          // true: 底面 z = Z_min 视为 0V 接地吸收平面
  bool enable_tag_attribution = false;// true: 输出按 Box::tag 细分的稀疏子节点耦合电容表 (默认关闭零开销)
  int unit_cube_panels = 32;          // 3D 单位立方体单边离散面元数 N_p (取偶数使 z=0 恰为侧面分割线)
  double absorb_eps = 1e-6;           // 贴靠导体表面的吸收距离容差 (um)
  double default_inflate = 0.5;       // 某方向外侧无邻居导体时的默认高斯面外扩距离 (um)
  double kill_radius_factor = 15.0;   // 开放空间无穷远 0V 逃逸截断半径倍数 (乘以场景特征尺寸)
  int max_hops_per_walk = 500;        // 单条路径最大跳跃步数护栏

  // --- 大规模空间加速与局部电屏蔽 Halo 截断参数 ---
  double halo_margin = 0.0;           // > 0 时启用以主导体包围盒外扩 halo_margin (um) 为边界的局部电屏蔽逃逸框
  int octree_max_depth = 8;           // 自适应四叉/八叉树最大细分深度 (扁平区 XY 四叉 + 立体区八叉)
  int octree_leaf_max_cands = 12;     // 八叉树叶节点停止分裂的目标候选盒阈值
};

}  // namespace sfs::frw
