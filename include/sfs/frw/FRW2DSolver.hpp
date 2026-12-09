#pragma once

#include "sfs/core/Config.hpp"
#include "sfs/core/ISolver.hpp"
#include "sfs/core/Status.hpp"
#include "sfs/frw/FRWConfig.hpp"

namespace sfs::frw {

/**
 * 二维圆盘过渡域悬浮随机行走电容求解器 (Walk-on-Circles, 免查表解析版)
 *
 * 适用于同质均匀介质 2D 多导体场景（底面支持 Grounded 或 Open，通过 check_support 明确拦截异质多层介质）。
 */
class FRW2DSolver final : public ISolver2D {
 public:
  static constexpr SceneFeatureFlags kSupportedFeatures = SceneFeature::kNone;

  FRW2DSolver() = default;
  explicit FRW2DSolver(const FRWSolveConfig& config);
  explicit FRW2DSolver(const ParamTable& table);
  ~FRW2DSolver() override = default;

  SceneFeatureFlags supported_features() const noexcept override { return kSupportedFeatures; }

  void set_config(const FRWSolveConfig& config);
  void set_config(const ParamTable& table) { _config.set_config(table); }
  Status apply_config(const ParamTable& table) noexcept { return _config.apply(table); }
  const FRWSolveConfig& config() const noexcept { return _config; }

  SolveResult solve(const Scene2D& scene, int master_id = 0) const override;

 private:
  FRWSolveConfig _config{};
};

}  // namespace sfs::frw
