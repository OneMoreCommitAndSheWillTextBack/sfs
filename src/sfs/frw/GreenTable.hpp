#pragma once

#include <vector>

#include "Rng.hpp"
#include "SpatialIndex.hpp"

namespace sfs::frw {

/**
 * 均匀介质三维单位立方体 [-0.5, 0.5]^3 预计算表面格林函数表 (GFT) 与首跳梯度重要性采样表 (IS-WVT)
 *
 * 对应《FRW悬浮随机行走电容求解原理与实现指南.md》3.2 节（实验 Milestone 3）：
 *   - 将 6 个表面各划分为 N_p x N_p 个小正方形面元（共 6 * N_p^2 个面元）
 *   - 只需在局部坐标系（设外法向为局部 +Z）下预计算 1 套傅里叶级数表：
 *     1) GFT 表：供第 2, 3, ... 跳各向同性使用（总概率和 = 1，单面概率和 = 1/6）
 *     2) IS 首跳表：按局部 +Z 梯度正负拆为外侧负权重半区 (dP/dz > 0) 与内侧正权重半区 (dP/dz < 0)
 *        两条归一化 CDF，以及无量纲总梯度积分常数 K_unit (~ 2.61454357)
 *   - 遇到高斯面其余 5 个法向 (+X, -X, +Y, -Y, -Z) 时，仅做一次正交轴置换即可零额外内存复用同一张表！
 */
class UnitCubeGreenTable {
 public:
  explicit UnitCubeGreenTable(int panels_per_edge = 32);

  int panels_per_edge() const { return _np; }
  double k_unit() const { return _k_unit; }

  // 供单元测试自检使用（指南 5.2 节第 1 条）
  const std::vector<double>& panel_probs() const { return _panel_probs; }
  const std::vector<double>& panel_grad_z() const { return _panel_grad_z; }
  Point3D local_panel_center(int panel_idx) const;

  // 第 2, 3, ... 跳：在以 center 为中心、全边长为 side_len 的立方体表面按 GFT 抽落点（带面元内均匀抖动）
  Point3D sample_surface_hop(Point3D center, double side_len, Rng& rng) const;

  // 第 1 跳（重要性采样）：在指定外法向 normal_dir 下，从正权重半区 (positive_weight_half=true, 即跳向高斯面内侧)
  // 或负权重半区 (positive_weight_half=false, 即跳向高斯面外侧) 抽落点
  Point3D sample_first_hop(Point3D center,
                           double side_len,
                           AxisDir normal_dir,
                           bool positive_weight_half,
                           Rng& rng) const;

 private:
  struct PanelGeom {
    AxisDir face = AxisDir::ZP;  // 所属局部立方体表面
    double u0 = 0.0, u1 = 0.0;   // 面上第一切向区间 [-0.5, 0.5]
    double v0 = 0.0, v1 = 0.0;   // 面上第二切向区间 [-0.5, 0.5]
  };

  int _np = 32;
  double _k_unit = 0.0;
  std::vector<PanelGeom> _panels;
  std::vector<double> _panel_probs;   // 每个面元的 GFT 转移概率 P_i (和为 1)
  std::vector<double> _panel_grad_z;  // 每个面元的局部 +Z 方向梯度积分 W_i^(z) (绝对值和为 _k_unit)

  std::vector<double> _gft_cdf;       // 长度为 6 * N_p^2 的前缀概率表
  std::vector<int> _neg_w_panels;     // dP/dz > 0 (向外跳，首跳权重为负) 的面元下标列表
  std::vector<double> _neg_w_cdf;     // 归一化 CDF (末尾为 1.0)
  std::vector<int> _pos_w_panels;     // dP/dz < 0 (向内跳，首跳权重为正) 的面元下标列表
  std::vector<double> _pos_w_cdf;     // 归一化 CDF (末尾为 1.0)
};

}  // namespace sfs::frw
