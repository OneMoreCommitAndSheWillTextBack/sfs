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

  double ground_z() const { return _ground_z; }
  double kill_radius() const { return _kill_radius; }

 private:
  struct FlatBox {
    Box3D box;
    int cond_id = -1;
  };

  std::vector<FlatBox> _boxes;
  bool _ground_bottom = true;
  double _ground_z = 0.0;
  Point3D _scene_center{};
  double _kill_radius = 100.0;
};

}  // namespace sfs::frw
