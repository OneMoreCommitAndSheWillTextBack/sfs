#pragma once

#include "sfs/core/ISolver.hpp"
#include "sfs/frw/FRWConfig.hpp"

namespace sfs::frw {

/**
 * 三维立方体过渡域悬浮随机行走电容求解器 (Walk-on-Cubes)
 *
 * 对应指南第 4、5 部分（实验 Milestone 5）：
 *   组合 GaussianSurface3D + SpatialIndex3D + GreenTable3D + Rng，
 *   支持首跳梯度重要性采样 (IS)、2026 广义对偶采样 (Antithetic) 与 OpenMP 无锁批量并行。
 */
class FRW3DSolver final : public ISolver3D {
 public:
  FRW3DSolver() = default;
  explicit FRW3DSolver(const FRWConfig& config);
  ~FRW3DSolver() override = default;

  void set_config(const FRWConfig& config) { _config = config; }
  const FRWConfig& config() const { return _config; }

  SolveResult solve(const Scene3D& scene, int master_id = 0) const override;

 private:
  FRWConfig _config{};
};

}  // namespace sfs::frw
