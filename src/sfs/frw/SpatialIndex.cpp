#include "SpatialIndex.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace sfs::frw {

double signed_linf_dist(Point3D p, const Box3D& box) {
  const double dx = std::max(box.xl - p.x, p.x - box.xr);
  const double dy = std::max(box.yl - p.y, p.y - box.yr);
  const double dz = std::max(box.zl - p.z, p.z - box.zr);
  return std::max({dx, dy, dz});
}

SpatialIndex3D::SpatialIndex3D(const Scene3D& scene,
                               bool ground_bottom,
                               double kill_radius_factor)
    : _ground_bottom(ground_bottom) {
  double min_x = std::numeric_limits<double>::infinity();
  double max_x = -std::numeric_limits<double>::infinity();
  double min_y = std::numeric_limits<double>::infinity();
  double max_y = -std::numeric_limits<double>::infinity();
  double min_z = std::numeric_limits<double>::infinity();
  double max_z = -std::numeric_limits<double>::infinity();
  double gnd_z = std::numeric_limits<double>::infinity();

  for (const DielectricLayer& layer : scene.dielectric_layers) {
    gnd_z = std::min(gnd_z, layer.z0);
    min_z = std::min(min_z, layer.z0);
    max_z = std::max(max_z, layer.z1);
  }

  const int n_cond = static_cast<int>(scene.conductors.size());
  for (int cid = 0; cid < n_cond; ++cid) {
    for (const Box3D& b : scene.conductors[cid].blocks) {
      _boxes.push_back({b, cid});
      min_x = std::min(min_x, b.xl);
      max_x = std::max(max_x, b.xr);
      min_y = std::min(min_y, b.yl);
      max_y = std::max(max_y, b.yr);
      min_z = std::min(min_z, b.zl);
      max_z = std::max(max_z, b.zr);
      gnd_z = std::min(gnd_z, b.zl);
    }
  }

  if (!_boxes.empty()) {
    _ground_z = std::isfinite(gnd_z) ? gnd_z : min_z;
    _scene_center = {
        0.5 * (min_x + max_x),
        0.5 * (min_y + max_y),
        0.5 * (min_z + max_z),
    };
    const double max_span = std::max({max_x - min_x, max_y - min_y, max_z - min_z, 1.0});
    _kill_radius = kill_radius_factor * max_span;
  }
}

CubeQueryResult SpatialIndex3D::query_max_empty_cube(Point3D p, int exclude_cond) const {
  CubeQueryResult res;

  const double dist_center = std::max({
      std::abs(p.x - _scene_center.x),
      std::abs(p.y - _scene_center.y),
      std::abs(p.z - _scene_center.z),
  });
  if (dist_center > _kill_radius) {
    res.escaped = true;
    return res;
  }

  double min_d = std::numeric_limits<double>::infinity();
  int nearest_cid = -1;

  for (const FlatBox& fb : _boxes) {
    if (fb.cond_id == exclude_cond) continue;
    const double d = signed_linf_dist(p, fb.box);
    if (d < min_d) {
      min_d = d;
      nearest_cid = fb.cond_id;
    }
  }

  bool hit_gnd = false;
  if (_ground_bottom) {
    const double dz_gnd = p.z - _ground_z;
    if (dz_gnd < min_d) {
      min_d = dz_gnd;
      nearest_cid = -1;
      hit_gnd = true;
    }
  }

  res.half_side = std::max(0.0, min_d);
  res.nearest_cond_id = nearest_cid;
  res.hit_ground = hit_gnd;
  return res;
}

}  // namespace sfs::frw
