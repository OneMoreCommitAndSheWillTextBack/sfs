#pragma once

#include <cstddef>
#include <vector>

#include "../internal/FlatBvh3D.hpp"
#include "../internal/OctreeCand3D.hpp"
#include "sfs/core/Scene.hpp"

namespace sfs::frw {

struct Point3D {
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

// 轴对齐六个法向枚举
enum class AxisDir : int {
  XN = 0,  // -X: (-1,  0,  0)
  XP = 1,  // +X: (+1,  0,  0)
  YN = 2,  // -Y: ( 0, -1,  0)
  YP = 3,  // +Y: ( 0, +1,  0)
  ZN = 4,  // -Z: ( 0,  0, -1)
  ZP = 5   // +Z: ( 0,  0, +1)
};

struct CubeQueryResult {
  double half_side = 0.0;           // 最大无导体立方体半边长 r = L / 2
  int nearest_cond_id = -1;         // 紧贴立方体表面的最近信号导体编号 (>=0)，接地衬底或 ground_shields 为 -1
  int nearest_tag = 0;              // 最近命中几何块的自定义子块标签 Box3D::tag（底面接地平面为 0）
  bool hit_ground = false;          // 最近障碍物是否为 0V 接地体（底面硅衬底或 ground_shields）
  bool hit_ground_shield = false;   // true: 命中 ground_shields 屏蔽金属; false: 命中外边界 Grounded 平面
  bool escaped = false;             // 是否已跳出开放空间无穷远截断球/盒
};

// 相邻异质介质对 (z < z_int 为 er_below，z > z_int 为 er_above)
struct DielectricPair {
  double er_below = 1.0;
  double er_above = 1.0;
};

// 真实发生介电常数跳变的水平分界面信息
struct DielectricInterface {
  double z = 0.0;
  double er_below = 1.0;
  double er_above = 1.0;
  int pair_id = -1;  // 对应 SpatialIndex3D::dielectric_pairs() 中的下标
};

/**
 * 多层异质介质过渡立方体查询结果（最多跨 1 道界面 + 缩格对齐）
 */
struct TransitionCubeQuery {
  CubeQueryResult base{};           // 缩格调整后的过渡立方体半边长 half_side
  CubeQueryResult raw_obstacle{};   // 介质缩格前的真实最近导体/接地查询结果（专用于无偏吸收判定）
  bool is_layered = false;          // false: 盒内介质均匀，查 UnitCubeGreenTable; true: 跨 1 道界面，查双层表
  int pair_id = -1;                 // 异质介质对编号 (is_layered == true 时有效)
  int slot_lo = 0;                  // 缩格卡槽编号 (1 .. z_slots-1)
  int slot_hi = 0;                  // 上邻卡槽编号 (常规缩格时 slot_hi == slot_lo, blend_alpha == 0.0)
  double blend_alpha = 0.0;         // 中心极窄带 |eta - 0.5| < 1/z_slots 内的防卡死随机混合权重 [0, 1)
};

/**
 * 计算点 p 到轴对齐长方体 box 的有符号切比雪夫 (L_infinity) 距离
 */
double signed_linf_dist(Point3D p, const Box3D& box);

/**
 * 三维空间邻近查询引擎（组合 internal::FlatBvh3D + internal::OctreeCand3D + 一维二分介质缩格）
 */
class SpatialIndex3D {
 public:
  SpatialIndex3D() = default;

  SpatialIndex3D(const Scene3D& scene,
                 bool ground_bottom,
                 double kill_radius_factor = 15.0,
                 int octree_max_depth = 7,
                 int octree_leaf_max_cands = 12);

  void restore_prebuilt(const Scene3D& scene,
                        bool ground_bottom,
                        double kill_radius_factor,
                        internal::FlatBvh3D bvh,
                        internal::OctreeCand3D octree);

  CubeQueryResult query_max_empty_cube(Point3D p, int exclude_cond = -1) const;

  TransitionCubeQuery query_transition_cube(Point3D p,
                                            int diel_z_slots = 16,
                                            int exclude_cond = -1) const;

  template <typename Visitor>
  void query_aabb(const Box3D& region, Visitor&& visitor) const {
    _bvh.query_aabb(region, [&](const internal::IndexedBox3D& it) {
      visitor(it.box, it.cond_id, it.orig_idx);
    });
  }

  bool has_dielectric_interfaces() const noexcept { return !_interfaces.empty(); }
  const std::vector<DielectricInterface>& dielectric_interfaces() const noexcept {
    return _interfaces;
  }
  const std::vector<DielectricPair>& dielectric_pairs() const noexcept { return _diel_pairs; }

  bool ground_bottom() const noexcept { return _ground_bottom; }
  double ground_z() const noexcept { return _ground_z; }
  double kill_radius() const noexcept { return _kill_radius; }
  Point3D scene_center() const noexcept { return _scene_center; }

  std::size_t num_boxes() const noexcept { return _bvh.num_items(); }
  std::size_t num_bvh_nodes() const noexcept { return _bvh.num_nodes(); }
  std::size_t num_octree_nodes() const noexcept { return _octree.num_nodes(); }
  std::size_t num_octree_leaves() const noexcept { return _octree.num_leaves(); }
  bool uses_spatial_grid() const noexcept { return !_octree.empty(); }
  double avg_candidates_per_cell() const noexcept;

  const internal::FlatBvh3D& bvh() const noexcept { return _bvh; }
  const internal::OctreeCand3D& octree() const noexcept { return _octree; }

 private:
  void init_bounds_and_dielectrics(const Scene3D& scene,
                                   double kill_radius_factor,
                                   Box3D& out_cond_bounds,
                                   bool& out_has_boxes);

  internal::FlatBvh3D _bvh;
  internal::OctreeCand3D _octree;
  std::vector<DielectricInterface> _interfaces;
  std::vector<DielectricPair> _diel_pairs;

  bool _ground_bottom = true;
  double _ground_z = 0.0;
  Point3D _scene_center{};
  double _kill_radius = 100.0;
};

}  // namespace sfs::frw
