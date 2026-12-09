#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "sfs/core/Boundary.hpp"
#include "sfs/core/Scene.hpp"
#include "sfs/core/Types.hpp"

namespace sfs {

/**
 * 曼哈顿走线自由端头外延约定
 */
enum class WireEndCap {
  Flush = 0,      // 平齐截断于端点坐标（不外延）
  HalfWidth = 1   // 向外延伸半线宽 width / 2（版图走线标准方头包络约定）
};

/**
 * 将二维正交多边形（L 型、T 型、U 型、环形等轴对齐顶点序列）精确无重叠剖分为最小矩形集合
 * 返回的 Box2D 中 (xl, xr) 对应 X 区间，(zl, zr) 对应第二维 Y 区间
 */
std::vector<Box2D> decompose_rectilinear_polygon_2d(const std::vector<Point2D>& vertices,
                                                    int tag = 0);

/**
 * 二维截面场景纯几何构建器（支持外部长度单位自动归一化、按厚度叠层合并、脏数据清洗）
 */
class SceneBuilder2D {
 public:
  explicit SceneBuilder2D(double unit_to_um = 1.0);

  double unit_to_um() const noexcept { return _unit_to_um; }
  void set_base_z(double z_base);
  double current_top_z() const noexcept { return _cur_z_um / _unit_to_um; }

  void set_background_er(double er);
  void set_boundary(const DomainBoundary2D& boundary);

  void reserve_conductors(std::size_t n) { _scene.conductors.reserve(n); }
  void reserve_ground_shields(std::size_t n) { _scene.ground_shields.reserve(n); }
  void reserve_floating_conductors(std::size_t n) { _scene.floating_conductors.reserve(n); }
  void reserve_dielectric_regions(std::size_t n) { _scene.dielectric_regions.reserve(n); }

  // 自底向上按厚度堆叠平面介质层（相邻同介电常数层自动合并），返回该层在输入单位下的高度带
  ElevationBand stack_dielectric(double thickness, double er);
  void add_dielectric_layer(double z0, double z1, double er);

  // 局部覆盖异质介质块（共形介质 / 侧壁损伤层 / 线间气隙）
  void add_dielectric_region(double xl, double zl, double xr, double zr, double er, int priority = 0);
  void add_dielectric_region_on_band(
      int band_id, double xl, double xr, double er, int priority = 0);

  int define_elevation_band(double z0, double z1);
  ElevationBand elevation_band(int band_id) const;

  int add_conductor(std::string name = "");
  void add_box(int cond_id, double xl, double zl, double xr, double zr, int tag = 0);
  void add_box_on_band(int cond_id, int band_id, double xl, double xr, int tag = 0);

  // 梯形截面导线等截面积分层剖分（对接工艺 side_tangent: top_w = mid_w + side_tangent * h, bot_w = mid_w - side_tangent * h）
  void add_trapezoid_box(int cond_id,
                         double center_x,
                         double mid_width,
                         double zl,
                         double zr,
                         double side_tangent,
                         int num_slices = 3,
                         int tag = 0);

  void add_ground_box(double xl, double zl, double xr, double zr, int tag = 0);
  void add_ground_box_on_band(int band_id, double xl, double xr, int tag = 0);

  // 净电荷 Q=0 的悬浮等势金属池（如 Dummy Metal Fill）
  int add_floating_conductor(std::string name = "");
  void add_floating_box(int float_id, double xl, double zl, double xr, double zr, int tag = 0);
  void add_floating_box_on_band(int float_id, int band_id, double xl, double xr, int tag = 0);

  Scene2D build() const &;
  Scene2D build() &&;

 private:
  static void sanitize_scene(Scene2D& s);

  double _unit_to_um = 1.0;
  double _cur_z_um = 0.0;
  std::vector<ElevationBand> _bands_um;
  Scene2D _scene;
};

/**
 * 三维静电场场景纯几何构建器（零行业格式耦合，负责外部几何原语到规范化 Scene3D 的无损转换与消毒）
 */
class SceneBuilder3D {
 public:
  explicit SceneBuilder3D(double unit_to_um = 1.0);

  double unit_to_um() const noexcept { return _unit_to_um; }
  void set_base_z(double z_base);
  double current_top_z() const noexcept { return _cur_z_um / _unit_to_um; }

  void set_background_er(double er);
  void set_boundary(const DomainBoundary3D& boundary);

  void reserve_conductors(std::size_t n) { _scene.conductors.reserve(n); }
  void reserve_ground_shields(std::size_t n) { _scene.ground_shields.reserve(n); }
  void reserve_floating_conductors(std::size_t n) { _scene.floating_conductors.reserve(n); }
  void reserve_dielectric_regions(std::size_t n) { _scene.dielectric_regions.reserve(n); }

  // --- 1. 层状与局部覆盖异质介质构建 + 高度槽位注册 ---
  ElevationBand stack_dielectric(double thickness, double er);
  void add_dielectric_layer(double z0, double z1, double er);

  void add_dielectric_region(const Box3D& box, double er, int priority = 0);
  void add_dielectric_region(double xl,
                             double yl,
                             double zl,
                             double xr,
                             double yr,
                             double zr,
                             double er,
                             int priority = 0);
  void add_dielectric_region_on_band(
      int band_id, double xl, double yl, double xr, double yr, double er, int priority = 0);

  int define_elevation_band(double z0, double z1);
  ElevationBand elevation_band(int band_id) const;

  // --- 2. 信号电极与基础长方体 / 梯形棱柱添加 ---
  int add_conductor(std::string name = "");
  void reserve_conductor_blocks(int cond_id, std::size_t n_blocks);

  void add_box(int cond_id, const Box3D& box);
  void add_box(int cond_id,
               double xl,
               double yl,
               double zl,
               double xr,
               double yr,
               double zr,
               int tag = 0);
  void add_box_on_band(
      int cond_id, int band_id, double xl, double yl, double xr, double yr, int tag = 0);

  // 梯形横截面曼哈顿线段等面积分层剖分（支持铜大马士革沟槽倾角 side_tangent）
  void add_trapezoid_segment(int cond_id,
                             Point2D p0,
                             Point2D p1,
                             double mid_width,
                             double z0,
                             double z1,
                             double side_tangent,
                             int num_slices = 3,
                             WireEndCap cap = WireEndCap::HalfWidth,
                             int tag = 0);

  // --- 3. 0V 接地屏蔽几何池 & Q=0 悬浮金属池 ---
  void add_ground_box(const Box3D& box);
  void add_ground_box(
      double xl, double yl, double zl, double xr, double yr, double zr, int tag = 0);
  void add_ground_box_on_band(
      int band_id, double xl, double yl, double xr, double yr, int tag = 0);

  int add_floating_conductor(std::string name = "");
  void add_floating_box(int float_id, const Box3D& box);
  void add_floating_box(int float_id,
                        double xl,
                        double yl,
                        double zl,
                        double xr,
                        double yr,
                        double zr,
                        int tag = 0);
  void add_floating_box_on_band(
      int float_id, int band_id, double xl, double yl, double xr, double yr, int tag = 0);

  // --- 4. 曼哈顿中心线走线与多拐点折线（自动消除拐角几何重叠，支持逐段子节点 tag） ---
  void add_manhattan_segment(int cond_id,
                             Point2D p0,
                             Point2D p1,
                             double width,
                             double z0,
                             double z1,
                             WireEndCap cap = WireEndCap::HalfWidth,
                             int tag = 0);
  void add_manhattan_segment_on_band(int cond_id,
                                     int band_id,
                                     Point2D p0,
                                     Point2D p1,
                                     double width,
                                     WireEndCap cap = WireEndCap::HalfWidth,
                                     int tag = 0);

  void add_manhattan_path(int cond_id,
                          const std::vector<Point2D>& points,
                          double width,
                          double z0,
                          double z1,
                          WireEndCap cap = WireEndCap::HalfWidth,
                          int tag = 0);
  void add_manhattan_path(int cond_id,
                          const std::vector<Point2D>& points,
                          double width,
                          double z0,
                          double z1,
                          WireEndCap cap,
                          const std::vector<int>& segment_tags);
  void add_manhattan_path_on_band(int cond_id,
                                  int band_id,
                                  const std::vector<Point2D>& points,
                                  double width,
                                  WireEndCap cap = WireEndCap::HalfWidth,
                                  int tag = 0);
  void add_manhattan_path_on_band(int cond_id,
                                  int band_id,
                                  const std::vector<Point2D>& points,
                                  double width,
                                  WireEndCap cap,
                                  const std::vector<int>& segment_tags);

  void add_ground_manhattan_segment_on_band(int band_id,
                                            Point2D p0,
                                            Point2D p1,
                                            double width,
                                            WireEndCap cap = WireEndCap::HalfWidth,
                                            int tag = 0);

  // --- 5. 二维正交多边形无重叠剖分拉伸 & 柱体/通孔阵列 ---
  void extrude_rectilinear_polygon(int cond_id,
                                   const std::vector<Point2D>& vertices,
                                   double z0,
                                   double z1,
                                   int tag = 0);
  void extrude_rectilinear_polygon_on_band(int cond_id,
                                           int band_id,
                                           const std::vector<Point2D>& vertices,
                                           int tag = 0);

  void add_via_array(int cond_id,
                     Point2D center,
                     double cut_wx,
                     double cut_wy,
                     double z0,
                     double z1,
                     int rows = 1,
                     int cols = 1,
                     double pitch_x = 0.0,
                     double pitch_y = 0.0,
                     int tag = 0);

  // --- 6. 清洗退化微块、合并相邻同质介质层、校验并导出 Scene3D（右值调用实现零拷贝移交） ---
  Scene3D build() const &;
  Scene3D build() &&;

 private:
  ElevationBand band_um_checked(int band_id) const;
  Conductor3D& conductor_checked(int cond_id);
  Conductor3D& floating_conductor_checked(int float_id);
  static void sanitize_scene(Scene3D& s);

  double _unit_to_um = 1.0;
  double _cur_z_um = 0.0;
  std::vector<ElevationBand> _bands_um;
  Scene3D _scene;
};

}  // namespace sfs
