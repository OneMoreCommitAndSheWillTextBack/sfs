#include "sfs/frw/CompiledScene3D.hpp"

#include <chrono>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "CompiledScene3DImpl.hpp"

namespace sfs::frw {

const UnitCubeGreenTable& acquire_homo_green_table(
    int panels_per_edge,
    std::optional<UnitCubeGreenTable>& custom_holder) {
  static const UnitCubeGreenTable kDefaultTable(32);
  if (panels_per_edge == 32) {
    return kDefaultTable;
  }
  custom_holder.emplace(panels_per_edge);
  return *custom_holder;
}

namespace {

void check_non_empty(bool has_impl, const char* caller) {
  if (!has_impl) {
    throw std::logic_error(std::string("sfs::frw::CompiledScene3D::") + caller +
                           "(): scene has not been initialized via set_scene()");
  }
}

void validate_config_params(int unit_cube_panels, int diel_z_slots, double kill_radius_factor) {
  if (unit_cube_panels < 4 || diel_z_slots < 4) {
    throw std::invalid_argument(
        "sfs::frw::CompiledScene3D: unit_cube_panels and diel_z_slots must be >= 4");
  }
  if (!(std::isfinite(kill_radius_factor) && kill_radius_factor > 1.0)) {
    throw std::invalid_argument("sfs::frw::CompiledScene3D: kill_radius_factor must be > 1.0");
  }
}

}  // namespace

CompiledScene3D::CompiledScene3D(const Scene3D& scene, const FRWConfig& config) {
  set_scene(scene, config);
}

CompiledScene3D::CompiledScene3D(Scene3D&& scene, const FRWConfig& config) {
  set_scene(std::move(scene), config);
}

CompiledScene3D::~CompiledScene3D() = default;

void CompiledScene3D::set_scene(const Scene3D& scene, const FRWConfig& config) {
  Scene3D copy = scene;
  set_scene(std::move(copy), config);
}

void CompiledScene3D::set_scene(Scene3D&& scene, const FRWConfig& config) {
  using Clock = std::chrono::steady_clock;
  const auto t0 = Clock::now();

  // 单点边界守门校验：仅在 set_scene 入口执行一次完整校验
  scene.validate();
  validate_config_params(config.unit_cube_panels, config.diel_z_slots, config.kill_radius_factor);

  auto ptr = std::make_shared<Impl>();
  ptr->scene = std::move(scene);
  ptr->unit_cube_panels = config.unit_cube_panels;
  ptr->diel_z_slots = config.diel_z_slots;
  ptr->ground_bottom = config.ground_bottom;
  ptr->enable_layered_diel = config.enable_layered_diel;
  ptr->kill_radius_factor = config.kill_radius_factor;

  ptr->spatial_idx = SpatialIndex3D(ptr->scene,
                                    config.ground_bottom,
                                    config.kill_radius_factor,
                                    config.octree_max_depth,
                                    config.octree_leaf_max_cands);

  ptr->homo_table = &acquire_homo_green_table(ptr->unit_cube_panels, ptr->custom_homo_table);
  if (config.enable_layered_diel && ptr->spatial_idx.has_dielectric_interfaces()) {
    ptr->layered_tables.emplace(
        ptr->spatial_idx.dielectric_pairs(), ptr->diel_z_slots, ptr->unit_cube_panels);
    ptr->has_layered_tables = true;
  }

  ptr->compile_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
  _impl = std::move(ptr);
}

CompiledSceneSnapshot3D CompiledScene3D::export_snapshot() const {
  check_non_empty(static_cast<bool>(_impl), "export_snapshot");

  CompiledSceneSnapshot3D snap;
  snap.version = kVersion;
  snap.ground_bottom = _impl->ground_bottom;
  snap.enable_layered_diel = _impl->enable_layered_diel;
  snap.unit_cube_panels = _impl->unit_cube_panels;
  snap.diel_z_slots = _impl->diel_z_slots;
  snap.kill_radius_factor = _impl->kill_radius_factor;
  snap.scene = _impl->scene;

  const auto& bvh_items = _impl->spatial_idx.bvh().items();
  const auto& bvh_nodes = _impl->spatial_idx.bvh().nodes();

  snap.bvh_items.reserve(bvh_items.size());
  for (const auto& it : bvh_items) {
    snap.bvh_items.push_back({it.box, it.cond_id, it.orig_idx});
  }

  snap.bvh_nodes.reserve(bvh_nodes.size());
  for (const auto& nd : bvh_nodes) {
    snap.bvh_nodes.push_back({nd.bbox, nd.right_or_first, nd.count});
  }

  const auto& oct = _impl->spatial_idx.octree();
  snap.has_octree = !oct.empty();
  if (snap.has_octree) {
    snap.octree_bounds = oct.bounds();
    snap.octree_nodes.reserve(oct.nodes().size());
    for (const auto& ond : oct.nodes()) {
      snap.octree_nodes.push_back({ond.first_child_or_cand, ond.cand_count});
    }
    snap.octree_cands = oct.candidates();
  }

  return snap;
}

void CompiledScene3D::restore_snapshot(const CompiledSceneSnapshot3D& snapshot) {
  using Clock = std::chrono::steady_clock;
  const auto t0 = Clock::now();

  if (snapshot.version != kVersion) {
    throw std::invalid_argument(
        "sfs::frw::CompiledScene3D::restore_snapshot(): incompatible snapshot version");
  }
  snapshot.scene.validate();
  validate_config_params(
      snapshot.unit_cube_panels, snapshot.diel_z_slots, snapshot.kill_radius_factor);

  const int n_cond = static_cast<int>(snapshot.scene.conductors.size());
  const int n_gnd = static_cast<int>(snapshot.scene.ground_shields.size());

  std::vector<internal::IndexedBox3D> items;
  items.reserve(snapshot.bvh_items.size());
  for (const auto& rec : snapshot.bvh_items) {
    if (rec.cond_id >= 0) {
      if (rec.cond_id >= n_cond || rec.orig_idx < 0 ||
          static_cast<std::size_t>(rec.orig_idx) >=
              snapshot.scene.conductors[static_cast<std::size_t>(rec.cond_id)].blocks.size()) {
        throw std::invalid_argument(
            "sfs::frw::CompiledScene3D::restore_snapshot(): invalid signal box reference");
      }
    } else if (rec.cond_id == -2) {
      if (rec.orig_idx < 0 || rec.orig_idx >= n_gnd) {
        throw std::invalid_argument(
            "sfs::frw::CompiledScene3D::restore_snapshot(): invalid ground_shield box reference");
      }
    } else {
      throw std::invalid_argument(
          "sfs::frw::CompiledScene3D::restore_snapshot(): invalid cond_id in bvh_items");
    }
    items.push_back({rec.box, rec.cond_id, rec.orig_idx});
  }

  std::vector<internal::BvhNode3D> nodes;
  nodes.reserve(snapshot.bvh_nodes.size());
  for (const auto& nd : snapshot.bvh_nodes) {
    nodes.push_back({nd.bbox, nd.right_or_first, nd.count});
  }

  internal::FlatBvh3D bvh;
  bvh.restore(std::move(items), std::move(nodes));

  internal::OctreeCand3D oct;
  if (snapshot.has_octree) {
    std::vector<internal::OctNode3D> oct_nodes;
    oct_nodes.reserve(snapshot.octree_nodes.size());
    for (const auto& ond : snapshot.octree_nodes) {
      oct_nodes.push_back({ond.first_child_or_cand, ond.cand_count});
    }
    oct.restore(snapshot.octree_bounds,
                std::move(oct_nodes),
                snapshot.octree_cands,
                static_cast<int>(bvh.num_items()));
  }

  auto ptr = std::make_shared<Impl>();
  ptr->scene = snapshot.scene;
  ptr->unit_cube_panels = snapshot.unit_cube_panels;
  ptr->diel_z_slots = snapshot.diel_z_slots;
  ptr->ground_bottom = snapshot.ground_bottom;
  ptr->enable_layered_diel = snapshot.enable_layered_diel;
  ptr->kill_radius_factor = snapshot.kill_radius_factor;

  ptr->spatial_idx.restore_prebuilt(ptr->scene,
                                    snapshot.ground_bottom,
                                    snapshot.kill_radius_factor,
                                    std::move(bvh),
                                    std::move(oct));

  ptr->homo_table = &acquire_homo_green_table(ptr->unit_cube_panels, ptr->custom_homo_table);
  if (snapshot.enable_layered_diel && ptr->spatial_idx.has_dielectric_interfaces()) {
    ptr->layered_tables.emplace(
        ptr->spatial_idx.dielectric_pairs(), ptr->diel_z_slots, ptr->unit_cube_panels);
    ptr->has_layered_tables = true;
  }

  ptr->compile_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
  _impl = std::move(ptr);
}

const Scene3D& CompiledScene3D::scene() const {
  check_non_empty(static_cast<bool>(_impl), "scene");
  return _impl->scene;
}

std::size_t CompiledScene3D::num_conductors() const {
  check_non_empty(static_cast<bool>(_impl), "num_conductors");
  return _impl->scene.conductors.size();
}

std::size_t CompiledScene3D::num_indexed_boxes() const {
  check_non_empty(static_cast<bool>(_impl), "num_indexed_boxes");
  return _impl->spatial_idx.num_boxes();
}

std::size_t CompiledScene3D::num_bvh_nodes() const {
  check_non_empty(static_cast<bool>(_impl), "num_bvh_nodes");
  return _impl->spatial_idx.num_bvh_nodes();
}

std::size_t CompiledScene3D::num_octree_nodes() const {
  check_non_empty(static_cast<bool>(_impl), "num_octree_nodes");
  return _impl->spatial_idx.num_octree_nodes();
}

std::size_t CompiledScene3D::num_octree_leaves() const {
  check_non_empty(static_cast<bool>(_impl), "num_octree_leaves");
  return _impl->spatial_idx.num_octree_leaves();
}

bool CompiledScene3D::uses_spatial_grid() const {
  check_non_empty(static_cast<bool>(_impl), "uses_spatial_grid");
  return _impl->spatial_idx.uses_spatial_grid();
}

double CompiledScene3D::avg_candidates_per_cell() const {
  check_non_empty(static_cast<bool>(_impl), "avg_candidates_per_cell");
  return _impl->spatial_idx.avg_candidates_per_cell();
}

double CompiledScene3D::setup_ms() const {
  check_non_empty(static_cast<bool>(_impl), "setup_ms");
  return _impl->compile_ms;
}

}  // namespace sfs::frw
