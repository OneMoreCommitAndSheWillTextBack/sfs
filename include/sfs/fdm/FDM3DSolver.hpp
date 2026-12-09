#pragma once

#include "sfs/core/Config.hpp"
#include "sfs/core/ISolver.hpp"
#include "sfs/core/Status.hpp"
#include "sfs/fdm/FDMConfig.hpp"

namespace sfs::fdm {

class FDM3DSolver final : public ISolver3D {
 public:
  static constexpr SceneFeatureFlags kSupportedFeatures =
      SceneFeature::kMultiLayerDiel | SceneFeature::kLateralOrTopGrounded |
      SceneFeature::kNeumannBoundary | SceneFeature::kExplicitDomain;

  FDM3DSolver() = default;
  explicit FDM3DSolver(const FDM3DConfig& config);
  explicit FDM3DSolver(const ParamTable& table);
  ~FDM3DSolver() override = default;

  SceneFeatureFlags supported_features() const noexcept override { return kSupportedFeatures; }

  void set_config(const FDM3DConfig& config);
  void set_config(const ParamTable& table) { _config.set_config(table); }
  Status apply_config(const ParamTable& table) noexcept { return _config.apply(table); }
  const FDM3DConfig& config() const noexcept { return _config; }

  SolveResult solve(const Scene3D& scene, int master_id = 0) const override;

 private:
  double compute_open_padding_xy(double z_span) const noexcept;

  FDM3DConfig _config{};
};

}  // namespace sfs::fdm
