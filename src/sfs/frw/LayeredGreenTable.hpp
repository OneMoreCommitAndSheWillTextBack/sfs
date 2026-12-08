#pragma once

#include <cstddef>
#include <vector>

#include "Rng.hpp"
#include "SpatialIndex.hpp"

namespace sfs::frw {

/**
 * 含单道水平介质分界面 (z_I = -0.5 + slot_k / z_slots) 的三维单位立方体 [-0.5, 0.5]^3 格林表
 *
 * 对应《FRW悬浮随机行走电容求解原理与实现指南.md》3.3 节（实验 Milestone 6）：
 *   - 下层 z in [-0.5, z_I) 相对介电常数为 er_below，上层 z in (z_I, +0.5] 为 er_above
 *   - 利用三维控制体积分 FDM 的矩阵对称性 (A_II^T = A_II)，仅需在 (N_p-1)^3 迷你内部网格上求解
 *     3 次伴随稀疏线性方程组，即可一次性提取全部 6 * N_p^2 个表面面元的精确数据：
 *       1) 中心点源伴随解 -> GFT 表面转移概率 P_i (总和严格 = 1.0)
 *       2) 中心 Z 向电位移通量差分偶极子 -> 顶/底水平高斯面 (±Z 法向) 首跳重要性采样表与 K_unit^(z)
 *       3) 中心 X 向差分偶极子 -> 四个竖直高斯面 (±X, ±Y 法向绕 Z 轴水平旋转复用) 首跳表与 K_unit^(x)
 */
class TwoLayerCubeTable {
 public:
  TwoLayerCubeTable() = default;
  TwoLayerCubeTable(double er_below,
                    double er_above,
                    int slot_k,
                    int z_slots = 16,
                    int panels_per_edge = 32);

  int panels_per_edge() const { return _np; }
  int slot_k() const { return _slot_k; }
  int z_slots() const { return _z_slots; }
  double interface_local_z() const { return _z_interface; }
  double er_below() const { return _er_below; }
  double er_above() const { return _er_above; }

  // 根据高斯面外法向获取对应的无量纲总梯度积分常数 K_unit (ZP/ZN 用 K_z，其余四个水平法向用 K_x)
  double k_unit(AxisDir normal_dir) const {
    return (normal_dir == AxisDir::ZP || normal_dir == AxisDir::ZN) ? _k_unit_z : _k_unit_x;
  }

  // 供 Milestone 6 单元测试物理守恒检核使用
  const std::vector<double>& panel_probs() const { return _panel_probs; }
  const std::vector<double>& panel_grad_z() const { return _panel_grad_z; }
  const std::vector<double>& panel_grad_x() const { return _panel_grad_x; }
  Point3D local_panel_center(int panel_idx) const;

  // 第 2, 3, ... 跳：在以 center 为中心、全边长为 side_len 的双层立方体表面按 GFT 抽落点
  Point3D sample_surface_hop(Point3D center, double side_len, Rng& rng) const;

  // 第 1 跳（重要性采样，支持传入显式均匀分位数 u_cdf, u_jit, v_jit 以实现异质对偶负相关配对！）
  Point3D sample_first_hop_with_u(Point3D center,
                                  double side_len,
                                  AxisDir normal_dir,
                                  bool positive_weight_half,
                                  double u_cdf,
                                  double u_jit,
                                  double v_jit) const;

  Point3D sample_first_hop(Point3D center,
                           double side_len,
                           AxisDir normal_dir,
                           bool positive_weight_half,
                           Rng& rng) const {
    return sample_first_hop_with_u(center, side_len, normal_dir, positive_weight_half,
                                   rng.uniform01(), rng.uniform01(), rng.uniform01());
  }

 private:
  struct PanelGeom {
    AxisDir face = AxisDir::ZP;
    double u0 = 0.0, u1 = 0.0;
    double v0 = 0.0, v1 = 0.0;
  };

  int _np = 32;
  int _z_slots = 16;
  int _slot_k = 8;
  double _z_interface = 0.0;
  double _er_below = 1.0;
  double _er_above = 1.0;

  double _k_unit_z = 0.0;
  double _k_unit_x = 0.0;

  std::vector<PanelGeom> _panels;
  std::vector<double> _panel_probs;
  std::vector<double> _panel_grad_z;  // 对应 +Z 方向导数积分 W_i^(z)
  std::vector<double> _panel_grad_x;  // 对应 +X 方向导数积分 W_i^(x)

  std::vector<double> _gft_cdf;

  // Z 轴法向首跳表：grad_pos 存 W_i^(z) > 0 (上侧)，grad_neg 存 W_i^(z) < 0 (下侧)
  std::vector<int> _z_grad_pos_panels;
  std::vector<double> _z_grad_pos_cdf;
  std::vector<int> _z_grad_neg_panels;
  std::vector<double> _z_grad_neg_cdf;

  // X 轴法向首跳表：grad_pos 存 W_i^(x) > 0 (+X 侧)，grad_neg 存 W_i^(x) < 0 (-X 侧)
  std::vector<int> _x_grad_pos_panels;
  std::vector<double> _x_grad_pos_cdf;
  std::vector<int> _x_grad_neg_panels;
  std::vector<double> _x_grad_neg_cdf;
};

/**
 * 场景级双层异质介质格林表集合（内部自带按介电常数比值 er_above / er_below 的进程级线程安全缓存）
 */
class LayeredGreenTableSet {
 public:
  LayeredGreenTableSet(const std::vector<DielectricPair>& pairs,
                       int z_slots = 16,
                       int panels_per_edge = 32);

  int z_slots() const { return _z_slots; }
  std::size_t num_pairs() const { return _pair_tables.size(); }

  // 获取第 pair_id 对介质在卡槽 slot_k (1 .. z_slots - 1) 处的双层单位立方体格林表
  const TwoLayerCubeTable& table(int pair_id, int slot_k) const;

 private:
  int _z_slots = 16;
  // _pair_tables[pair_id] 指向包含 (z_slots + 1) 个元素的表数组（有效下标 1 .. z_slots - 1）
  std::vector<const std::vector<TwoLayerCubeTable>*> _pair_tables;
};

}  // namespace sfs::frw
