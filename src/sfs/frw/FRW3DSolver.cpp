#include "sfs/frw/FRW3DSolver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <vector>

#include "GaussianSurface.hpp"
#include "GreenTable.hpp"
#include "Rng.hpp"
#include "SpatialIndex.hpp"

namespace sfs::frw {

namespace {

// 将首跳外侧落点 p_out 关于过 center、法向为 normal_dir 的高斯切平面做镜像对称，得到精确对偶内侧落点
Point3D reflect_across_normal_plane(Point3D center, Point3D p_out, AxisDir normal_dir) {
  switch (normal_dir) {
    case AxisDir::XN:
    case AxisDir::XP:
      return {2.0 * center.x - p_out.x, p_out.y, p_out.z};
    case AxisDir::YN:
    case AxisDir::YP:
      return {p_out.x, 2.0 * center.y - p_out.y, p_out.z};
    case AxisDir::ZN:
    case AxisDir::ZP:
      return {p_out.x, p_out.y, 2.0 * center.z - p_out.z};
  }
  return p_out;
}

}  // namespace

FRW3DSolver::FRW3DSolver(const FRWConfig& config) : _config(config) {}

SolveResult FRW3DSolver::solve(const Scene3D& scene, int master_id) const {
  using Clock = std::chrono::steady_clock;
  const auto t_start = Clock::now();

  scene.validate();
  const int n_cond = static_cast<int>(scene.conductors.size());
  if (master_id < 0 || master_id >= n_cond) {
    throw std::out_of_range("sfs::frw::FRW3DSolver::solve(): master_id out of range");
  }

  // ========== Step 1: 构建高斯面、三维空间邻近索引与单位立方体格林表 ==========
  GaussianSurface3D gauss_surf(
      scene, master_id, _config.ground_bottom, _config.default_inflate);
  SpatialIndex3D spatial_idx(scene, _config.ground_bottom, _config.kill_radius_factor);

  static const UnitCubeGreenTable kDefaultTable(32);
  std::optional<UnitCubeGreenTable> custom_table;
  if (_config.unit_cube_panels != 32) {
    custom_table.emplace(_config.unit_cube_panels);
  }
  const UnitCubeGreenTable& gtable = custom_table ? *custom_table : kDefaultTable;

  const double flux_F = gauss_surf.total_flux_factor();
  const double k_unit = gtable.k_unit();

  const auto t_setup = Clock::now();

  // ========== Step 2: 单条后续吸收马尔可夫链游走函数 ==========
  auto trace_markov_walk = [&](Point3D cur, Rng& rng) -> int {
    for (int step = 0; step < _config.max_hops_per_walk; ++step) {
      const CubeQueryResult q = spatial_idx.query_max_empty_cube(cur);
      if (q.escaped) {
        return -1;  // 逃逸至开放空间无穷远 (0V)
      }
      if (q.half_side <= _config.absorb_eps) {
        return q.hit_ground ? -1 : q.nearest_cond_id;
      }
      cur = gtable.sample_surface_hop(cur, 2.0 * q.half_side, rng);
    }
    return -1;
  };

  // ========== Step 3: OpenMP 无锁批量采样、对偶方差抵消与在线 1-sigma 收敛终止 ==========
  std::vector<double> sum(n_cond, 0.0);
  std::vector<double> sum_sq(n_cond, 0.0);
  std::size_t total_samples = 0;
  std::size_t num_batches = 0;

  const std::size_t max_samples = std::max<std::size_t>(1, _config.max_walks);
  const std::size_t batch_sz = std::max<std::size_t>(64, _config.batch_size);

  while (total_samples < max_samples) {
    const std::size_t cur_batch = std::min(batch_sz, max_samples - total_samples);
    const std::size_t base_sid = total_samples;

    #pragma omp parallel
    {
      std::vector<double> local_sum(n_cond, 0.0);
      std::vector<double> local_sum_sq(n_cond, 0.0);

      #pragma omp for schedule(static)
      for (std::size_t i = 0; i < cur_batch; ++i) {
        Rng rng(_config.seed, static_cast<std::uint64_t>(base_sid + i));

        const GaussSample3D pt0 = gauss_surf.sample_point(rng);
        const CubeQueryResult q1 = spatial_idx.query_max_empty_cube(pt0.pos);
        const double L1 = 2.0 * q1.half_side;
        if (!(L1 > 0.0)) continue;

        const double w_mag = (flux_F * k_unit) / L1;

        if (_config.use_antithetic) {
          // 2026 广义对偶采样：首跳外侧负权重落点 r1_neg 与切平面镜像内侧正权重落点 r1_pos 成对出发
          const Point3D r1_neg =
              gtable.sample_first_hop(pt0.pos, L1, pt0.normal_dir, /*positive_weight_half=*/false, rng);
          const Point3D r1_pos = reflect_across_normal_plane(pt0.pos, r1_neg, pt0.normal_dir);

          const int hit_neg = trace_markov_walk(r1_neg, rng);
          const int hit_pos = trace_markov_walk(r1_pos, rng);

          // 若两条对偶路径落入同一导体 (或同时接地/逃逸)，+w 与 -w 精确对消为 0！
          if (hit_pos != hit_neg) {
            const double half_w = 0.5 * w_mag;
            if (hit_pos >= 0) {
              local_sum[hit_pos] += half_w;
              local_sum_sq[hit_pos] += half_w * half_w;
            }
            if (hit_neg >= 0) {
              local_sum[hit_neg] -= half_w;
              local_sum_sq[hit_neg] += half_w * half_w;
            }
          }
        } else {
          // 标准单路径梯度重要性采样 (50% 正权重半区，50% 负权重半区)
          const bool pos_half = (rng.uniform01() < 0.5);
          const Point3D r1 = gtable.sample_first_hop(pt0.pos, L1, pt0.normal_dir, pos_half, rng);
          const int hit = trace_markov_walk(r1, rng);
          if (hit >= 0) {
            const double val = pos_half ? (+w_mag) : (-w_mag);
            local_sum[hit] += val;
            local_sum_sq[hit] += val * val;
          }
        }
      }

      #pragma omp critical
      {
        for (int j = 0; j < n_cond; ++j) {
          sum[j] += local_sum[j];
          sum_sq[j] += local_sum_sq[j];
        }
      }
    }

    total_samples += cur_batch;
    ++num_batches;

    if (total_samples >= std::max<std::size_t>(2, _config.min_walks) &&
        _config.target_rel_error > 0.0) {
      const double n_d = static_cast<double>(total_samples);
      const double mean_cmm = sum[master_id] / n_d;
      const double var_cmm = (sum_sq[master_id] / n_d - mean_cmm * mean_cmm) / (n_d - 1.0);
      const double std_err_cmm = std::sqrt(std::max(0.0, var_cmm));
      if (mean_cmm > 0.0 && std_err_cmm <= _config.target_rel_error * mean_cmm) {
        break;
      }
    }
  }

  // ========== Step 4: 汇总电容估计值、1-sigma 标准误与运行统计 ==========
  SolveResult res;
  res.master_id = master_id;
  res.capacitances.resize(n_cond, 0.0);
  res.std_errors.resize(n_cond, 0.0);

  const double n_d = static_cast<double>(total_samples);
  for (int j = 0; j < n_cond; ++j) {
    const double mean = sum[j] / n_d;
    res.capacitances[j] = mean;
    if (total_samples > 1) {
      const double var = (sum_sq[j] / n_d - mean * mean) / (n_d - 1.0);
      res.std_errors[j] = std::sqrt(std::max(0.0, var));
    }
  }

  const auto t_end = Clock::now();
  res.stats.setup_ms = std::chrono::duration<double, std::milli>(t_setup - t_start).count();
  res.stats.solve_ms = std::chrono::duration<double, std::milli>(t_end - t_setup).count();
  res.stats.total_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
  res.stats.num_walks = _config.use_antithetic ? (2 * total_samples) : total_samples;
  res.stats.iterations = num_batches;
  return res;
}

}  // namespace sfs::frw
