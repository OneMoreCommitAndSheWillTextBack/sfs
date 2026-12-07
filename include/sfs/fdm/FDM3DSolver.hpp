#pragma once

#include "sfs/core/ISolver.hpp"
#include "sfs/fdm/FDMConfig.hpp"

namespace sfs::fdm {

class FDM3DSolver final : public ISolver3D {
 public:
  FDM3DSolver();
  explicit FDM3DSolver(const FDMConfig& config);
  ~FDM3DSolver() override = default;

  void set_config(const FDMConfig& config) { _config = config; }
  const FDMConfig& config() const { return _config; }

  SolveResult solve(const Scene3D& scene, int master_id = 0) const override;

 private:
  double compute_padding_xy(double z_span) const;

  FDMConfig _config{};
};

}  // namespace sfs::fdm
