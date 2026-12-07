#pragma once

#include <string>
#include <utility>
#include <vector>

#include "sfs/core/Types.hpp"

namespace sfs {

/**
 * 2D 导体（支持单块矩形，或多块相连等势矩形合并为同一导体 Net）
 */
struct Conductor2D {
  std::string name;
  std::vector<Box2D> blocks;

  Conductor2D() = default;
  Conductor2D(double xl, double zl, double xr, double zr, std::string name_ = "")
      : name(std::move(name_)), blocks{Box2D(xl, zl, xr, zr)} {}
  explicit Conductor2D(Box2D box, std::string name_ = "")
      : name(std::move(name_)), blocks{box} {}
  explicit Conductor2D(std::vector<Box2D> blocks_, std::string name_ = "")
      : name(std::move(name_)), blocks(std::move(blocks_)) {}
};

/**
 * 3D 导体（支持单块长方体，或多段金属线 + 通孔 Via 合并为同一等势导体 Net）
 */
struct Conductor3D {
  std::string name;
  std::vector<Box3D> blocks;

  Conductor3D() = default;
  Conductor3D(double xl, double yl, double zl, double xr, double yr, double zr, std::string name_ = "")
      : name(std::move(name_)), blocks{Box3D(xl, yl, zl, xr, yr, zr)} {}
  explicit Conductor3D(Box3D box, std::string name_ = "")
      : name(std::move(name_)), blocks{box} {}
  explicit Conductor3D(std::vector<Box3D> blocks_, std::string name_ = "")
      : name(std::move(name_)), blocks(std::move(blocks_)) {}
};

/**
 * 2D 静电场求解场景（FDM2D 与 FRW2D 共享输入）
 */
struct Scene2D {
  std::vector<Conductor2D> conductors;
  std::vector<DielectricLayer> dielectric_layers;

  void validate() const;
};

/**
 * 3D 静电场求解场景（FDM3D 与 FRW3D 共享输入）
 */
struct Scene3D {
  std::vector<Conductor3D> conductors;
  std::vector<DielectricLayer> dielectric_layers;

  void validate() const;
};

}  // namespace sfs
