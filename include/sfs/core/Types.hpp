#pragma once

namespace sfs {

// 工程单位制下的真空介电常数: 长度 um, 电容 fF, 电压 V -> EPS0 = 8.854e-3 fF/um
inline constexpr double EPS0 = 8.854e-3;

struct Point2D {
  double x = 0.0;
  double y = 0.0;

  constexpr Point2D() = default;
  constexpr Point2D(double x_, double y_) : x(x_), y(y_) {}
};

struct ElevationBand {
  double z0 = 0.0;
  double z1 = 0.0;

  constexpr ElevationBand() = default;
  constexpr ElevationBand(double z0_, double z1_) : z0(z0_), z1(z1_) {}
};

struct Box2D {
  double xl = 0.0;
  double zl = 0.0;
  double xr = 0.0;
  double zr = 0.0;
  int tag = 0;  // 调用者可选自定义子块/子节点整数标签（默认 0）

  constexpr Box2D() = default;
  constexpr Box2D(double xl_, double zl_, double xr_, double zr_, int tag_ = 0)
      : xl(xl_), zl(zl_), xr(xr_), zr(zr_), tag(tag_) {}
};

struct Box3D {
  double xl = 0.0;
  double yl = 0.0;
  double zl = 0.0;
  double xr = 0.0;
  double yr = 0.0;
  double zr = 0.0;
  int tag = 0;  // 调用者可选自定义子块/子节点整数标签（默认 0）

  constexpr Box3D() = default;
  constexpr Box3D(
      double xl_, double yl_, double zl_, double xr_, double yr_, double zr_, int tag_ = 0)
      : xl(xl_), yl(yl_), zl(zl_), xr(xr_), yr(yr_), zr(zr_), tag(tag_) {}
};

struct DielectricLayer {
  double z0 = 0.0;
  double z1 = 0.0;
  double er = 1.0;

  constexpr DielectricLayer() = default;
  constexpr DielectricLayer(double z0_, double z1_, double er_)
      : z0(z0_), z1(z1_), er(er_) {}
};

}  // namespace sfs
