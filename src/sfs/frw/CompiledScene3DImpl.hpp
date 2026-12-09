#pragma once

#include <optional>

#include "GreenTable.hpp"
#include "LayeredGreenTable.hpp"
#include "SpatialIndex.hpp"
#include "sfs/frw/CompiledScene3D.hpp"

namespace sfs::frw {

const UnitCubeGreenTable& acquire_homo_green_table(
    int panels_per_edge,
    std::optional<UnitCubeGreenTable>& custom_holder);

struct CompiledScene3D::Impl {
  Scene3D scene;
  int unit_cube_panels = 32;
  int diel_z_slots = 16;
  bool ground_bottom = true;
  bool enable_layered_diel = true;
  double kill_radius_factor = 15.0;
  bool has_layered_tables = false;

  std::optional<UnitCubeGreenTable> custom_homo_table;
  const UnitCubeGreenTable* homo_table = nullptr;
  SpatialIndex3D spatial_idx;
  std::optional<LayeredGreenTableSet> layered_tables;
  double compile_ms = 0.0;
};

}  // namespace sfs::frw
