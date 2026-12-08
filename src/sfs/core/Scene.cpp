#include "sfs/core/Scene.hpp"

#include <stdexcept>

namespace sfs {

std::size_t Scene2D::total_conductor_blocks() const noexcept {
  std::size_t n = 0;
  for (const auto& cond : conductors) {
    n += cond.blocks.size();
  }
  return n;
}

void Scene2D::validate() const {
  if (conductors.empty()) {
    throw std::invalid_argument("sfs::Scene2D: conductors list is empty");
  }
  if (dielectric_layers.empty()) {
    throw std::invalid_argument("sfs::Scene2D: dielectric_layers list is empty");
  }
  for (const auto& cond : conductors) {
    if (cond.blocks.empty()) {
      throw std::invalid_argument("sfs::Scene2D: conductor contains no geometric blocks");
    }
    for (const auto& b : cond.blocks) {
      if (b.xr <= b.xl || b.zr <= b.zl) {
        throw std::invalid_argument("sfs::Scene2D: invalid Box2D bounds (xr <= xl or zr <= zl)");
      }
    }
  }
  for (const auto& g : ground_shields) {
    if (g.xr <= g.xl || g.zr <= g.zl) {
      throw std::invalid_argument("sfs::Scene2D: invalid ground_shields Box2D bounds");
    }
  }
  for (const auto& layer : dielectric_layers) {
    if (layer.z1 <= layer.z0 || layer.er <= 0.0) {
      throw std::invalid_argument("sfs::Scene2D: invalid DielectricLayer (z1 <= z0 or er <= 0)");
    }
  }
}

std::size_t Scene3D::total_conductor_blocks() const noexcept {
  std::size_t n = 0;
  for (const auto& cond : conductors) {
    n += cond.blocks.size();
  }
  return n;
}

void Scene3D::validate() const {
  if (conductors.empty()) {
    throw std::invalid_argument("sfs::Scene3D: conductors list is empty");
  }
  if (dielectric_layers.empty()) {
    throw std::invalid_argument("sfs::Scene3D: dielectric_layers list is empty");
  }
  for (const auto& cond : conductors) {
    if (cond.blocks.empty()) {
      throw std::invalid_argument("sfs::Scene3D: conductor contains no geometric blocks");
    }
    for (const auto& b : cond.blocks) {
      if (b.xr <= b.xl || b.yr <= b.yl || b.zr <= b.zl) {
        throw std::invalid_argument("sfs::Scene3D: invalid Box3D bounds");
      }
    }
  }
  for (const auto& g : ground_shields) {
    if (g.xr <= g.xl || g.yr <= g.yl || g.zr <= g.zl) {
      throw std::invalid_argument("sfs::Scene3D: invalid ground_shields Box3D bounds");
    }
  }
  for (const auto& layer : dielectric_layers) {
    if (layer.z1 <= layer.z0 || layer.er <= 0.0) {
      throw std::invalid_argument("sfs::Scene3D: invalid DielectricLayer (z1 <= z0 or er <= 0)");
    }
  }
}

}  // namespace sfs
