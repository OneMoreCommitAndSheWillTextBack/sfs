#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

#include "sfs/core/Types.hpp"

namespace sfs {

/**
 * 静电场求解域外边界物理条件
 */
enum class BoundaryMode : std::uint8_t {
  Open = 0,      // 开放无穷远空间 phi(inf) = 0（FDM 按 open_padding 外扩近似；FRW 按 kill_radius 逃逸）
  Grounded = 1,  // 0V 接地导体边壁 / 硅衬底平面 phi = 0（紧贴边界，无外扩留白）
  Neumann = 2,   // 绝缘对称镜面 / 截断面 d(phi)/dn = 0（紧贴边界，无外扩留白，零法向通量）
  Periodic = 3   // 周期性重复边界（需在相对面上成对设置，如 xl 与 xr 同为 Periodic）
};

constexpr std::string_view boundary_mode_name(BoundaryMode mode) noexcept {
  switch (mode) {
    case BoundaryMode::Open:
      return "Open";
    case BoundaryMode::Grounded:
      return "Grounded";
    case BoundaryMode::Neumann:
      return "Neumann";
    case BoundaryMode::Periodic:
      return "Periodic";
  }
  return "Unknown";
}

/**
 * 二维截面场景四向物理外边界规范
 * 默认对应标准芯片截面半空间：底面 zl = Grounded (0V 硅衬底)，其余三面 Open。
 */
struct DomainBoundary2D {
  BoundaryMode xl = BoundaryMode::Open;
  BoundaryMode xr = BoundaryMode::Open;
  BoundaryMode zl = BoundaryMode::Grounded;
  BoundaryMode zr = BoundaryMode::Open;

  // 可选显式求解域窗口；为 nullopt 时，非 Open 边壁自动贴合场景导体与介质层包围盒极值
  std::optional<Box2D> explicit_domain{};

  constexpr bool operator==(const DomainBoundary2D&) const = default;

  static constexpr DomainBoundary2D chip_default() noexcept { return {}; }

  static constexpr DomainBoundary2D open_space() noexcept {
    DomainBoundary2D b;
    b.zl = BoundaryMode::Open;
    return b;
  }

  static constexpr DomainBoundary2D all_neumann(
      std::optional<Box2D> domain = std::nullopt) noexcept {
    DomainBoundary2D b;
    b.xl = BoundaryMode::Neumann;
    b.xr = BoundaryMode::Neumann;
    b.zl = BoundaryMode::Neumann;
    b.zr = BoundaryMode::Neumann;
    b.explicit_domain = domain;
    return b;
  }

  static constexpr DomainBoundary2D all_grounded(
      std::optional<Box2D> domain = std::nullopt) noexcept {
    DomainBoundary2D b;
    b.xl = BoundaryMode::Grounded;
    b.xr = BoundaryMode::Grounded;
    b.zl = BoundaryMode::Grounded;
    b.zr = BoundaryMode::Grounded;
    b.explicit_domain = domain;
    return b;
  }
};

/**
 * 三维场景六向物理外边界规范
 * 默认对应标准芯片三维开放半空间：底面 zl = Grounded (0V 硅衬底)，其余五面 Open。
 */
struct DomainBoundary3D {
  BoundaryMode xl = BoundaryMode::Open;
  BoundaryMode xr = BoundaryMode::Open;
  BoundaryMode yl = BoundaryMode::Open;
  BoundaryMode yr = BoundaryMode::Open;
  BoundaryMode zl = BoundaryMode::Grounded;
  BoundaryMode zr = BoundaryMode::Open;

  // 可选显式求解域窗口；为 nullopt 时，非 Open 边壁自动贴合场景导体与介质层包围盒极值
  std::optional<Box3D> explicit_domain{};

  constexpr bool operator==(const DomainBoundary3D&) const = default;

  static constexpr DomainBoundary3D chip_default() noexcept { return {}; }

  static constexpr DomainBoundary3D open_space() noexcept {
    DomainBoundary3D b;
    b.zl = BoundaryMode::Open;
    return b;
  }

  static constexpr DomainBoundary3D all_neumann(
      std::optional<Box3D> domain = std::nullopt) noexcept {
    DomainBoundary3D b;
    b.xl = BoundaryMode::Neumann;
    b.xr = BoundaryMode::Neumann;
    b.yl = BoundaryMode::Neumann;
    b.yr = BoundaryMode::Neumann;
    b.zl = BoundaryMode::Neumann;
    b.zr = BoundaryMode::Neumann;
    b.explicit_domain = domain;
    return b;
  }

  static constexpr DomainBoundary3D all_grounded(
      std::optional<Box3D> domain = std::nullopt) noexcept {
    DomainBoundary3D b;
    b.xl = BoundaryMode::Grounded;
    b.xr = BoundaryMode::Grounded;
    b.yl = BoundaryMode::Grounded;
    b.yr = BoundaryMode::Grounded;
    b.zl = BoundaryMode::Grounded;
    b.zr = BoundaryMode::Grounded;
    b.explicit_domain = domain;
    return b;
  }

  // 沿 X 轴延伸导线的有限段切片边界（X 两端对称切面 Neumann，底面 0V，Y/Z 顶面 Open）
  static constexpr DomainBoundary3D wire_slice_x(
      std::optional<Box3D> domain = std::nullopt) noexcept {
    DomainBoundary3D b;
    b.xl = BoundaryMode::Neumann;
    b.xr = BoundaryMode::Neumann;
    b.explicit_domain = domain;
    return b;
  }

  // 沿 Y 轴延伸导线的有限段切片边界（Y 两端对称切面 Neumann，底面 0V，X/Z 顶面 Open）
  static constexpr DomainBoundary3D wire_slice_y(
      std::optional<Box3D> domain = std::nullopt) noexcept {
    DomainBoundary3D b;
    b.yl = BoundaryMode::Neumann;
    b.yr = BoundaryMode::Neumann;
    b.explicit_domain = domain;
    return b;
  }
};

}  // namespace sfs
