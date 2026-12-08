#pragma once

#include <vector>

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
  double half_side = 0.0;      // 最大无导体立方体半边长 r = L / 2
  int nearest_cond_id = -1;    // 紧贴立方体表面的最近导体编号 (>=0)，若贴在接地衬底上则为 -1
  bool hit_ground = false;     // 最近障碍物是否为底面 z = Z_min 接地硅衬底
  bool escaped = false;        // 是否已跳出开放空间无穷远截断球/盒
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
 * 多层异质介质过渡立方体查询结果（指南 3.3 节：最多跨 1 道界面 + 缩格对齐）
 */
struct TransitionCubeQuery {
  CubeQueryResult base{};      // 缩格调整后的半边长 half_side 及导体/接地/逃逸状态
  bool is_layered = false;     // false: 盒内介质均匀，查 UnitCubeGreenTable; true: 跨 1 道界面，查双层表
  int pair_id = -1;            // 异质介质对编号 (is_layered == true 时有效)
  int slot_lo = 0;             // 缩格卡槽编号 (1 .. z_slots-1)；若落入中心微带则与 slot_hi 构成插值对
  int slot_hi = 0;             // 上邻卡槽编号 (常规缩格时 slot_hi == slot_lo, blend_alpha == 0.0)
  double blend_alpha = 0.0;    // 中心极窄带 |eta - 0.5| < 1/z_slots 内的防卡死随机混合权重 [0, 1)
};

/**
 * 计算点 p 到轴对齐长方体 box 的有符号切比雪夫 (L_infinity) 距离
 * 对应《FRW悬浮随机行走电容求解原理与实现指南.md》4.3 节 (1)：
 *   - 返回值 < 0 : 点 p 严格在 box 内部
 *   - 返回值 = 0 : 点 p 恰好落在 box 表面
 *   - 返回值 > 0 : 以 p 为中心、半边长为该返回值的立方体恰好外切贴靠于 box 表面
 */
double signed_linf_dist(Point3D p, const Box3D& box);

/**
 * 三维空间邻近查询索引（用于每次 FRW 跳跃时极速构造最大无导体过渡立方体）
 * 对应指南 4.3 节（实验 Milestone 2）
 */
class SpatialIndex3D {
 public:
  SpatialIndex3D(const Scene3D& scene, bool ground_bottom, double kill_radius_factor = 15.0);

  // 查询以点 p 为中心的最大无导体过渡立方体（exclude_cond >= 0 时可跳过指定导体）
  CubeQueryResult query_max_empty_cube(Point3D p, int exclude_cond = -1) const;

  // 查询最多跨越 1 道介质分界面、并完成缩格对齐 (Cube Shrinking) 的过渡立方体 (实验 Milestone 7.1)
  TransitionCubeQuery query_transition_cube(Point3D p,
                                            int diel_z_slots = 16,
                                            int exclude_cond = -1) const;

  bool has_dielectric_interfaces() const { return !_interfaces.empty(); }
  const std::vector<DielectricInterface>& dielectric_interfaces() const { return _interfaces; }
  const std::vector<DielectricPair>& dielectric_pairs() const { return _diel_pairs; }

  double ground_z() const { return _ground_z; }
  double kill_radius() const { return _kill_radius; }

 private:
  struct FlatBox {
    Box3D box;
    int cond_id = -1;
  };

  std::vector<FlatBox> _boxes;
  std::vector<DielectricInterface> _interfaces;  // 按高度 z 升序排列的异质介质跳变分界面
  std::vector<DielectricPair> _diel_pairs;       // 去重后的相邻介质对 (er_below, er_above)
  bool _ground_bottom = true;
  double _ground_z = 0.0;
  Point3D _scene_center{};
  double _kill_radius = 100.0;
};

}  // namespace sfs::frw
