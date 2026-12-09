#pragma once

#include <vector>

#include "Rng.hpp"
#include "SpatialIndex.hpp"
#include "sfs/core/Scene.hpp"

namespace sfs::frw {

struct GaussSample3D {
  Point3D pos{};
  AxisDir normal_dir = AxisDir::ZP;
  int src_tag = 0;  // 起点所属主导体子块的 Box3D::tag
};

/**
 * 主导体外包高斯面构建与起点重要性采样器（支持单块长方体与多块 VGSS 虚拟高斯面拒绝采样）
 *
 * 对应《FRW悬浮随机行走电容求解原理与实现指南.md》4.1 节（实验 Milestone 4）
 */
class GaussianSurface3D {
 public:
  GaussianSurface3D(const Scene3D& scene,
                    int master_id,
                    bool ground_bottom = true,
                    double default_inflate = 0.5,
                    const SpatialIndex3D* spatial_idx = nullptr);

  // 总介电通量面积因子 F = ∯_{G_m} ε(r) dS (单位: fF * um)
  double total_flux_factor() const { return _total_flux_factor; }
  std::size_t num_panels() const { return _panels.size(); }

  // 按概率密度 p_G(r) = ε(r) / F 在高斯面上无偏抽取一个起点及其外法向
  GaussSample3D sample_point(Rng& rng) const;

 private:
  struct GaussPanel {
    Box3D rect;                  // 退化在某一坐标平面上的矩形面片（其中一个轴 min == max）
    AxisDir normal_dir = AxisDir::ZP;
    double eps = 0.0;            // 面片所在介质绝对介电常数 EPS0 * er
    double area = 0.0;           // 面片几何面积 (um^2)
    int owner_block = 0;         // 所属主导体子块下标
    int src_tag = 0;             // 所属主导体子块 Box3D::tag
  };

  std::vector<Box3D> _inflated_boxes;  // 主导体各子块膨胀后的高斯盒
  std::vector<GaussPanel> _panels;     // 按介质分界面切分后的同介质矩形子面片
  std::vector<double> _panel_cdf;      // 按 (eps * area) 加权的归一化前缀 CDF
  double _total_flux_factor = 0.0;     // F = sum(eps * area) (单块精确值；多块为虚拟面总和配合拒绝采样)
};

}  // namespace sfs::frw
