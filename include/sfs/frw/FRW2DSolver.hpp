#pragma once

#include "sfs/core/ISolver.hpp"
#include "sfs/frw/FRWConfig.hpp"

namespace sfs::frw {

/**
 * 二维圆盘过渡域悬浮随机行走电容求解器 (Walk-on-Circles, 免查表解析版)
 *
 * 对应指南 3.1 节（实验 Milestone 1）：
 *   适用于均匀介质 (或等效均匀介质) 2D 多导体场景，利用二维泊松核闭式解析公式采样，
 *   无需任何预计算格林表，用于快速掌握 FRW 完整闭环并与 FDM2DSolver 交叉验证。
 */
class FRW2DSolver final : public ISolver2D {
 public:
  FRW2DSolver() = default;
  explicit FRW2DSolver(const FRWConfig& config);
  ~FRW2DSolver() override = default;

  void set_config(const FRWConfig& config) { _config = config; }
  const FRWConfig& config() const { return _config; }

  SolveResult solve(const Scene2D& scene, int master_id = 0) const override;

 private:
  FRWConfig _config{};
};

}  // namespace sfs::frw
