#pragma once

#include "sfs/core/Result.hpp"
#include "sfs/core/Scene.hpp"

namespace sfs {

class ISolver2D {
 public:
  virtual ~ISolver2D() = default;
  virtual SolveResult solve(const Scene2D& scene, int master_id = 0) const = 0;
};

class ISolver3D {
 public:
  virtual ~ISolver3D() = default;
  virtual SolveResult solve(const Scene3D& scene, int master_id = 0) const = 0;
};

}  // namespace sfs
