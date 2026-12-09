#pragma once

#include <cstddef>
#include <vector>

#include "Rng.hpp"
#include "SpatialIndex.hpp"

namespace sfs::frw {

/**
 * 含单道水平介质分界面 (z_I = -0.5 + slot_k / z_slots) 的三维单位立方体 [-0.5, 0.5]^3 格林表
 */
class TwoLayerCubeTable {
 public:
  TwoLayerCubeTable() = default;
  TwoLayerCubeTable(double er_below,
                    double er_above,
                    int slot_k,
                    int z_slots = 16,
                    int panels_per_edge = 32);

  int panels_per_edge() const { return _np; }
  int slot_k() const { return _slot_k; }
  int z_slots() const { return _z_slots; }
  double interface_local_z() const { return _z_interface; }
  double er_below() const { return _er_below; }
  double er_above() const { return _er_above; }

  double k_unit(AxisDir normal_dir) const {
    return (normal_dir == AxisDir::ZP || normal_dir == AxisDir::ZN) ? _k_unit_z : _k_unit_x;
  }

  const std::vector<double>& panel_probs() const { return _panel_probs; }
  const std::vector<double>& panel_grad_z() const { return _panel_grad_z; }
  const std::vector<double>& panel_grad_x() const { return _panel_grad_x; }
  Point3D local_panel_center(int panel_idx) const;

  Point3D sample_surface_hop(Point3D center, double side_len, Rng& rng) const;

  Point3D sample_first_hop_with_u(Point3D center,
                                  double side_len,
                                  AxisDir normal_dir,
                                  bool positive_weight_half,
                                  double u_cdf,
                                  double u_jit,
                                  double v_jit) const;

  Point3D sample_first_hop(Point3D center,
                           double side_len,
                           AxisDir normal_dir,
                           bool positive_weight_half,
                           Rng& rng) const {
    return sample_first_hop_with_u(center,
                                   side_len,
                                   normal_dir,
                                   positive_weight_half,
                                   rng.uniform01(),
                                   rng.uniform01(),
                                   rng.uniform01());
  }

 private:
  struct PanelGeom {
    AxisDir face = AxisDir::ZP;
    double u0 = 0.0, u1 = 0.0;
    double v0 = 0.0, v1 = 0.0;
  };

  int _np = 32;
  int _z_slots = 16;
  int _slot_k = 8;
  double _z_interface = 0.0;
  double _er_below = 1.0;
  double _er_above = 1.0;

  double _k_unit_z = 0.0;
  double _k_unit_x = 0.0;

  std::vector<PanelGeom> _panels;
  std::vector<double> _panel_probs;
  std::vector<double> _panel_grad_z;
  std::vector<double> _panel_grad_x;

  std::vector<double> _gft_cdf;

  std::vector<int> _z_grad_pos_panels;
  std::vector<double> _z_grad_pos_cdf;
  std::vector<int> _z_grad_neg_panels;
  std::vector<double> _z_grad_neg_cdf;

  std::vector<int> _x_grad_pos_panels;
  std::vector<double> _x_grad_pos_cdf;
  std::vector<int> _x_grad_neg_panels;
  std::vector<double> _x_grad_neg_cdf;
};

/**
 * 场景级双层异质介质格林表集合（内部自带按介电常数比值 er_above / er_below 的进程级线程安全缓存）
 */
class LayeredGreenTableSet {
 public:
  LayeredGreenTableSet(const std::vector<DielectricPair>& pairs,
                       int z_slots = 16,
                       int panels_per_edge = 32,
                       int num_threads = 1);

  int z_slots() const { return _z_slots; }
  std::size_t num_pairs() const { return _pair_tables.size(); }

  const TwoLayerCubeTable& table(int pair_id, int slot_k) const;

 private:
  int _z_slots = 16;
  std::vector<const std::vector<TwoLayerCubeTable>*> _pair_tables;
};

}  // namespace sfs::frw
