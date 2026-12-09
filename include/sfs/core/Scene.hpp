#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "sfs/core/Boundary.hpp"
#include "sfs/core/Status.hpp"
#include "sfs/core/Types.hpp"

namespace sfs {

using SceneFeatureFlags = std::uint32_t;

/**
 * 场景所启用高级物理特性的正交位掩码（用于求解器 O(1) 位运算能力匹配，杜绝静默忽略物理特性）
 */
namespace SceneFeature {
inline constexpr SceneFeatureFlags kNone                 = 0u;
inline constexpr SceneFeatureFlags kMultiLayerDiel       = 1u << 0;  // >= 2 层不同 er 的平面层状介质
inline constexpr SceneFeatureFlags kLocalDielRegion      = 1u << 1;  // 非空局部覆盖 dielectric_regions
inline constexpr SceneFeatureFlags kFloatingConductor    = 1u << 2;  // 非空净电荷 Q=0 悬浮导体池
inline constexpr SceneFeatureFlags kLateralOrTopGrounded = 1u << 3;  // 侧面或顶面设为 Grounded 0V 墙
inline constexpr SceneFeatureFlags kNeumannBoundary      = 1u << 4;  // 任一外边界设为 Neumann 对称切面
inline constexpr SceneFeatureFlags kPeriodicBoundary     = 1u << 5;  // 任一外边界设为 Periodic 周期面
inline constexpr SceneFeatureFlags kExplicitDomain       = 1u << 6;  // 指定了显式截断窗口 explicit_domain
}  // namespace SceneFeature

std::string format_scene_features(SceneFeatureFlags flags);

/**
 * 2D 独立等势导体（支持单块矩形，或多块相连等势矩形合并为同一电极）
 */
struct Conductor2D {
  std::string name;
  std::vector<Box2D> blocks;

  Conductor2D() = default;
  Conductor2D(double xl, double zl, double xr, double zr, std::string name_ = "", int tag = 0)
      : name(std::move(name_)), blocks{Box2D(xl, zl, xr, zr, tag)} {}
  explicit Conductor2D(Box2D box, std::string name_ = "")
      : name(std::move(name_)), blocks{box} {}
  explicit Conductor2D(std::vector<Box2D> blocks_, std::string name_ = "")
      : name(std::move(name_)), blocks(std::move(blocks_)) {}
};

/**
 * 3D 独立等势导体（支持单块长方体，或多段金属走线 + 通孔合并为同一等势电极）
 */
struct Conductor3D {
  std::string name;
  std::vector<Box3D> blocks;

  Conductor3D() = default;
  Conductor3D(double xl,
              double yl,
              double zl,
              double xr,
              double yr,
              double zr,
              std::string name_ = "",
              int tag = 0)
      : name(std::move(name_)), blocks{Box3D(xl, yl, zl, xr, yr, zr, tag)} {}
  explicit Conductor3D(Box3D box, std::string name_ = "")
      : name(std::move(name_)), blocks{box} {}
  explicit Conductor3D(std::vector<Box3D> blocks_, std::string name_ = "")
      : name(std::move(name_)), blocks(std::move(blocks_)) {}
};

/**
 * 2D 静电场边值问题完备场景（FDM2D 与 FRW2D 共享规范化物理 IR）
 *   - conductors          : 待求电容矩阵的信号端口电极 (下标 0 .. N-1 与 SolveResult::capacitances 一一对应)
 *   - ground_shields      : 固定 0V 参考地屏蔽金属池（吸收电场线终止，不占信号电容列）
 *   - dielectric_layers   : 1D 水平层状背景介质栈
 *   - background_er       : 超出 dielectric_layers 高度范围时的默认背景介电常数（默认空气 1.0）
 *   - boundary            : 四向物理外边界规范（默认底面 zl 0V 接地，其余三向 Open）
 *   - floating_conductors : 可选净电荷 Q=0 的悬浮等势金属池（如 Dummy Fill，默认为空，零额外开销）
 *   - dielectric_regions  : 可选局部覆盖异质介质块池（如共形氮化硅、气隙、侧壁损伤层，默认为空）
 */
struct Scene2D {
  std::vector<Conductor2D> conductors;
  std::vector<Box2D> ground_shields;
  std::vector<DielectricLayer> dielectric_layers;
  double background_er = 1.0;
  DomainBoundary2D boundary{};

  // --- 分离式高级物理扩展池（未使用时为空 vector，零内存膨胀、零热循环分支损耗） ---
  std::vector<Conductor2D> floating_conductors;
  std::vector<DielectricBox2D> dielectric_regions;

  std::size_t total_conductor_blocks() const noexcept;
  SceneFeatureFlags used_features() const noexcept;
  Status check() const noexcept;
  void validate() const;
};

/**
 * 3D 静电场边值问题完备场景（FDM3D 与 FRW3D 共享规范化物理 IR）
 */
struct Scene3D {
  std::vector<Conductor3D> conductors;
  std::vector<Box3D> ground_shields;
  std::vector<DielectricLayer> dielectric_layers;
  double background_er = 1.0;
  DomainBoundary3D boundary{};

  // --- 分离式高级物理扩展池（未使用时为空 vector，零内存膨胀、零热循环分支损耗） ---
  std::vector<Conductor3D> floating_conductors;
  std::vector<DielectricBox3D> dielectric_regions;

  std::size_t total_conductor_blocks() const noexcept;
  SceneFeatureFlags used_features() const noexcept;
  Status check() const noexcept;
  void validate() const;
};

}  // namespace sfs
