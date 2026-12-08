#pragma once

#include <cstddef>
#include <string>
#include <vector>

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

  void reserve_conductors(std::size_t n) { _scene.conductors.reserve(n); }
  void reserve_ground_shields(std::size_t n) { _scene.ground_shields.reserve(n); }

  // 自底向上按厚度堆叠平面介质层（相邻同介电常数层自动合并），返回该层在输入单位下的高度带
  ElevationBand stack_dielectric(double thickness, double er);
  void add_dielectric_layer(double z0, double z1, double er);

  int define_elevation_band(double z0, double z1);
  ElevationBand elevation_band(int band_id) const;

  int add_conductor(std::string name = "");
  void add_box(int cond_id, double xl, double zl, double xr, double zr, int tag = 0);
  void add_box_on_band(int cond_id, int band_id, double xl, double xr, int tag = 0);

  void add_ground_box(double xl, double zl, double xr, double zr, int tag = 0);
  void add_ground_box_on_band(int band_id, double xl, double xr, int tag = 0);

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
 *
 * 核心能力：
 *   1. 长度单位入口统一归一化 (如 nm 传 1e-3, DBU=2000 传 1/2000.0 -> 内部统一为 um)
 *   2. 平面介质按厚度叠层与相邻同 er 层自动融合 + 可复用高度带 (ElevationBand) 注册
 *   3. 曼哈顿单线段、多拐点折线路径（自动消去 90° 拐角重叠，支持逐段独立子块 tag）
 *   4. 二维正交多边形（L/T/U 型引脚或铜皮）扫描线无重叠矩形剖分并沿 Z 轴拉伸
 *   5. 规则柱体/通孔阵列生成 + 0V 接地屏蔽池 + 零拷贝 std::move 构建导出
 */
class SceneBuilder3D {
 public:
  explicit SceneBuilder3D(double unit_to_um = 1.0);

  double unit_to_um() const noexcept { return _unit_to_um; }
  void set_base_z(double z_base);
  double current_top_z() const noexcept { return _cur_z_um / _unit_to_um; }

  void reserve_conductors(std::size_t n) { _scene.conductors.reserve(n); }
  void reserve_ground_shields(std::size_t n) { _scene.ground_shields.reserve(n); }

  // --- 1. 层状介质构建与高度槽位注册 ---
  ElevationBand stack_dielectric(double thickness, double er);
  void add_dielectric_layer(double z0, double z1, double er);

  int define_elevation_band(double z0, double z1);
  ElevationBand elevation_band(int band_id) const;

  // --- 2. 信号电极与基础长方体添加 ---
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

  // --- 3. 0V 接地屏蔽几何池 (如电源地网格、金属屏蔽罩，不占电容矩阵信号列) ---
  void add_ground_box(const Box3D& box);
  void add_ground_box(
      double xl, double yl, double zl, double xr, double yr, double zr, int tag = 0);
  void add_ground_box_on_band(
      int band_id, double xl, double yl, double xr, double yr, int tag = 0);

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
  static void sanitize_scene(Scene3D& s);

  double _unit_to_um = 1.0;
  double _cur_z_um = 0.0;
  std::vector<ElevationBand> _bands_um;
  Scene3D _scene;
};

}  // namespace sfs
