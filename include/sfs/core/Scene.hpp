#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "sfs/core/Types.hpp"

namespace sfs {

/**
 * 2D 独立信号导体（支持单块矩形，或多块相连等势矩形合并为同一电极）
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
 * 3D 独立信号导体（支持单块长方体，或多段金属走线 + 通孔合并为同一等势电极）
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
 * 2D 静电场求解场景（FDM2D 与 FRW2D 共享规范化物理 IR）
 *   - conductors     : 待提取电容矩阵的信号电极列表 (下标 0 .. N-1 与 SolveResult::capacitances 严格一一对应)
 *   - ground_shields : 固定 0V 参考地屏蔽金属池（吸收电场线终止游走 / 锁死 0V 节点，不占信号电容列）
 */
struct Scene2D {
  std::vector<Conductor2D> conductors;
  std::vector<Box2D> ground_shields;
  std::vector<DielectricLayer> dielectric_layers;

  std::size_t total_conductor_blocks() const noexcept;
  void validate() const;
};

/**
 * 3D 静电场求解场景（FDM3D 与 FRW3D 共享规范化物理 IR）
 *   - conductors     : 待提取电容矩阵的信号电极列表 (下标 0 .. N-1 与 SolveResult::capacitances 严格一一对应)
 *   - ground_shields : 固定 0V 参考地屏蔽金属池（如电源地网、屏蔽壳；不占信号电容矩阵列）
 */
struct Scene3D {
  std::vector<Conductor3D> conductors;
  std::vector<Box3D> ground_shields;
  std::vector<DielectricLayer> dielectric_layers;

  std::size_t total_conductor_blocks() const noexcept;
  void validate() const;
};

}  // namespace sfs
