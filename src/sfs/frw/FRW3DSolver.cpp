#include "sfs/frw/FRW3DSolver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "CompiledScene3DImpl.hpp"
#include "GaussianSurface.hpp"
#include "GreenTable.hpp"
#include "LayeredGreenTable.hpp"
#include "Rng.hpp"
#include "SpatialIndex.hpp"

namespace sfs::frw {

namespace {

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

struct WalkHit {
  int cid = -1;  // >= 0: 信号导体编号; -1: 0V 接地衬底 / ground_shields / Halo 截断 / 远场逃逸
  int tag = 0;   // 命中子块的 Box3D::tag (底面衬底与远场为 0)
};

struct TagKey {
  int src_tag = 0;
  int dst_cond = -1;
  int dst_tag = 0;

  bool operator==(const TagKey&) const = default;
};

struct TagKeyHash {
  std::size_t operator()(const TagKey& k) const noexcept {
    std::size_t h = static_cast<std::uint32_t>(k.src_tag);
    h ^= static_cast<std::size_t>(static_cast<std::uint32_t>(k.dst_cond + 2)) *
         0x9E3779B97F4A7C15ULL;
    h ^= static_cast<std::size_t>(static_cast<std::uint32_t>(k.dst_tag)) *
         0xBF58476D1CE4E5B9ULL;
    return h ^ (h >> 29);
  }
};

struct StatAcc {
  double sum = 0.0;
  double sum_sq = 0.0;
};

constexpr int kSparseCondThreshold = 512;

}  // namespace

FRW3DSolver::FRW3DSolver(const FRWConfig& config) : _config(config) {}

void FRW3DSolver::set_scene(const Scene3D& scene) {
  _bound_scene.emplace(scene, _config);
}

void FRW3DSolver::set_scene(Scene3D&& scene) {
  _bound_scene.emplace(std::move(scene), _config);
}

SolveResult FRW3DSolver::solve_bound(int master_id) const {
  if (!has_bound_scene()) {
    throw std::logic_error(
        "sfs::frw::FRW3DSolver::solve_bound(): no scene bound via set_scene()");
  }
  return solve(*_bound_scene, master_id);
}

SolveResult FRW3DSolver::solve(const Scene3D& scene, int master_id) const {
  using Clock = std::chrono::steady_clock;
  const auto t0 = Clock::now();
  CompiledScene3D compiled(scene, _config);
  SolveResult res = solve(compiled, master_id);
  const double end_to_end_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
  res.stats.setup_ms += compiled.setup_ms();
  res.stats.total_ms = end_to_end_ms;
  return res;
}

SolveResult FRW3DSolver::solve(const CompiledScene3D& compiled, int master_id) const {
  using Clock = std::chrono::steady_clock;
  const auto t_start = Clock::now();

  if (!compiled._impl) {
    throw std::invalid_argument("sfs::frw::FRW3DSolver::solve(): empty CompiledScene3D");
  }
  const auto& impl = *compiled._impl;
  const Scene3D& scene = impl.scene;
  const int n_cond = static_cast<int>(scene.conductors.size());
  if (master_id < 0 || master_id >= n_cond) {
    throw std::out_of_range("sfs::frw::FRW3DSolver::solve(): master_id out of range");
  }

  const SpatialIndex3D& spatial_idx = impl.spatial_idx;
  const UnitCubeGreenTable& gtable = *impl.homo_table;

  // Step 1: 利用已编译的 SpatialIndex3D 局部 AABB 查询微秒级构建外包高斯面（零全表扫描）
  GaussianSurface3D gauss_surf(
      scene, master_id, impl.ground_bottom, _config.default_inflate, &spatial_idx);

  const bool use_layered =
      _config.enable_layered_diel && spatial_idx.has_dielectric_interfaces();
  std::optional<LayeredGreenTableSet> fallback_layered;
  const LayeredGreenTableSet* layered_ptr = nullptr;
  int active_z_slots = impl.diel_z_slots;

  if (use_layered) {
    if (impl.has_layered_tables && impl.diel_z_slots == _config.diel_z_slots &&
        impl.unit_cube_panels == _config.unit_cube_panels) {
      layered_ptr = &(*impl.layered_tables);
    } else {
      active_z_slots = _config.diel_z_slots;
      fallback_layered.emplace(
          spatial_idx.dielectric_pairs(), active_z_slots, impl.unit_cube_panels);
      layered_ptr = &(*fallback_layered);
    }
  }

  // 可选局部电屏蔽 Halo 逃逸框（_config.halo_margin > 0 时启用）
  const bool use_halo = (_config.halo_margin > 0.0);
  Box3D halo_box{};
  if (use_halo) {
    const auto& m_blks = scene.conductors[static_cast<std::size_t>(master_id)].blocks;
    Box3D mb = m_blks.front();
    for (std::size_t k = 1; k < m_blks.size(); ++k) {
      mb.xl = std::min(mb.xl, m_blks[k].xl);
      mb.yl = std::min(mb.yl, m_blks[k].yl);
      mb.zl = std::min(mb.zl, m_blks[k].zl);
      mb.xr = std::max(mb.xr, m_blks[k].xr);
      mb.yr = std::max(mb.yr, m_blks[k].yr);
      mb.zr = std::max(mb.zr, m_blks[k].zr);
    }
    const double hm = std::max(_config.halo_margin, 2.5 * _config.default_inflate);
    halo_box = Box3D(
        mb.xl - hm,
        mb.yl - hm,
        impl.ground_bottom ? (spatial_idx.ground_z() - 1.0) : (mb.zl - hm),
        mb.xr + hm,
        mb.yr + hm,
        mb.zr + hm);
  }

  const double flux_F = gauss_surf.total_flux_factor();
  const double k_unit_homo = gtable.k_unit();
  const bool track_tags = _config.enable_tag_attribution;
  const bool use_sparse_acc = (n_cond > kSparseCondThreshold);

  const auto t_setup = Clock::now();

  // Step 2: 单条后续吸收马尔可夫链游走函数
  auto outside_halo = [&](Point3D pt) noexcept -> bool {
    return use_halo &&
           (pt.x < halo_box.xl || pt.x > halo_box.xr || pt.y < halo_box.yl || pt.y > halo_box.yr ||
            pt.z < halo_box.zl || pt.z > halo_box.zr);
  };

  auto trace_markov_walk = [&](Point3D cur, Rng& rng) -> WalkHit {
    if (!use_layered) {
      for (int step = 0; step < _config.max_hops_per_walk; ++step) {
        if (outside_halo(cur)) {
          return {-1, 0};
        }
        const CubeQueryResult q = spatial_idx.query_max_empty_cube(cur);
        if (q.escaped) {
          return {-1, 0};
        }
        if (q.half_side <= _config.absorb_eps) {
          return {q.hit_ground ? -1 : q.nearest_cond_id, q.nearest_tag};
        }
        cur = gtable.sample_surface_hop(cur, 2.0 * q.half_side, rng);
      }
      return {-1, 0};
    }

    for (int step = 0; step < _config.max_hops_per_walk; ++step) {
      if (outside_halo(cur)) {
        return {-1, 0};
      }
      const TransitionCubeQuery tq = spatial_idx.query_transition_cube(cur, active_z_slots);
      if (tq.base.escaped) {
        return {-1, 0};
      }
      if (tq.base.half_side <= _config.absorb_eps) {
        return {tq.base.hit_ground ? -1 : tq.base.nearest_cond_id, tq.base.nearest_tag};
      }
      const double side_len = 2.0 * tq.base.half_side;
      if (!tq.is_layered) {
        cur = gtable.sample_surface_hop(cur, side_len, rng);
      } else {
        const int slot = (tq.blend_alpha > 0.0 && rng.uniform01() < tq.blend_alpha)
                             ? tq.slot_hi
                             : tq.slot_lo;
        cur = layered_ptr->table(tq.pair_id, slot).sample_surface_hop(cur, side_len, rng);
      }
    }
    return {-1, 0};
  };

  // Step 3: OpenMP 无锁确定性线程槽批量采样（零互斥锁竞争，相同线程配置下 100% 逐比特可复现！）
  const int max_threads =
#ifdef _OPENMP
      std::max(1, omp_get_max_threads());
#else
      1;
#endif

  std::vector<double> sum(use_sparse_acc ? 0 : static_cast<std::size_t>(n_cond), 0.0);
  std::vector<double> sum_sq(use_sparse_acc ? 0 : static_cast<std::size_t>(n_cond), 0.0);
  std::unordered_map<int, StatAcc> global_sparse_acc;
  if (use_sparse_acc) {
    global_sparse_acc.reserve(128);
  }
  std::unordered_map<TagKey, StatAcc, TagKeyHash> global_tag_acc;

  // 预分配每线程持久化累加槽，跨 Batch 复用，零 Batch 内堆分配与零 critical 锁等待
  std::vector<std::vector<double>> thread_sums(static_cast<std::size_t>(max_threads));
  std::vector<std::vector<double>> thread_sum_sqs(static_cast<std::size_t>(max_threads));
  std::vector<std::unordered_map<int, StatAcc>> thread_sparse(static_cast<std::size_t>(max_threads));
  std::vector<std::unordered_map<TagKey, StatAcc, TagKeyHash>> thread_tags(
      static_cast<std::size_t>(max_threads));
  for (int t = 0; t < max_threads; ++t) {
    const auto tz = static_cast<std::size_t>(t);
    if (use_sparse_acc) {
      thread_sparse[tz].reserve(64);
    } else {
      thread_sums[tz].assign(static_cast<std::size_t>(n_cond), 0.0);
      thread_sum_sqs[tz].assign(static_cast<std::size_t>(n_cond), 0.0);
    }
  }

  std::size_t total_samples = 0;
  std::size_t num_batches = 0;

  const std::size_t max_samples = std::max<std::size_t>(1, _config.max_walks);
  const std::size_t batch_sz = std::max<std::size_t>(64, _config.batch_size);

  while (total_samples < max_samples) {
    const std::size_t cur_batch = std::min(batch_sz, max_samples - total_samples);
    const std::size_t base_sid = total_samples;

    for (int t = 0; t < max_threads; ++t) {
      const auto tz = static_cast<std::size_t>(t);
      if (use_sparse_acc) {
        thread_sparse[tz].clear();
      } else {
        std::fill(thread_sums[tz].begin(), thread_sums[tz].end(), 0.0);
        std::fill(thread_sum_sqs[tz].begin(), thread_sum_sqs[tz].end(), 0.0);
      }
      if (track_tags) {
        thread_tags[tz].clear();
      }
    }

    #pragma omp parallel num_threads(max_threads)
    {
      const int tid =
#ifdef _OPENMP
          omp_get_thread_num();
#else
          0;
#endif
      const auto tz = static_cast<std::size_t>(tid);
      auto& local_sum = thread_sums[tz];
      auto& local_sum_sq = thread_sum_sqs[tz];
      auto& local_sparse_acc = thread_sparse[tz];
      auto& local_tag_acc = thread_tags[tz];

      auto add_cond_sample = [&](int cid, double val, double val_sq) {
        if (use_sparse_acc) {
          auto& acc = local_sparse_acc[cid];
          acc.sum += val;
          acc.sum_sq += val_sq;
        } else {
          local_sum[static_cast<std::size_t>(cid)] += val;
          local_sum_sq[static_cast<std::size_t>(cid)] += val_sq;
        }
      };

      #pragma omp for schedule(static)
      for (std::size_t i = 0; i < cur_batch; ++i) {
        Rng rng(_config.seed, static_cast<std::uint64_t>(base_sid + i));

        const GaussSample3D pt0 = gauss_surf.sample_point(rng);
        const TransitionCubeQuery tq1 =
            use_layered ? spatial_idx.query_transition_cube(pt0.pos, active_z_slots)
                        : TransitionCubeQuery{spatial_idx.query_max_empty_cube(pt0.pos), false};
        const double L1 = 2.0 * tq1.base.half_side;
        if (!(L1 > 0.0)) continue;

        double w_mag = 0.0;
        const TwoLayerCubeTable* first_layered_tbl = nullptr;

        if (!tq1.is_layered) {
          w_mag = (flux_F * k_unit_homo) / L1;
        } else {
          const TwoLayerCubeTable& tbl_lo = layered_ptr->table(tq1.pair_id, tq1.slot_lo);
          const TwoLayerCubeTable& tbl_hi = layered_ptr->table(tq1.pair_id, tq1.slot_hi);
          const double k_lo = tbl_lo.k_unit(pt0.normal_dir);
          const double k_hi = tbl_hi.k_unit(pt0.normal_dir);
          const double alpha = tq1.blend_alpha;
          const double k_eff = (1.0 - alpha) * k_lo + alpha * k_hi;
          w_mag = (flux_F * k_eff) / L1;

          const bool pick_hi =
              (alpha > 0.0) && (rng.uniform01() < (alpha * k_hi) / std::max(k_eff, 1e-30));
          first_layered_tbl = pick_hi ? &tbl_hi : &tbl_lo;
        }

        if (_config.use_antithetic) {
          Point3D r1_neg{};
          Point3D r1_pos{};

          if (first_layered_tbl == nullptr) {
            r1_neg = gtable.sample_first_hop(
                pt0.pos, L1, pt0.normal_dir, /*positive_weight_half=*/false, rng);
            r1_pos = reflect_across_normal_plane(pt0.pos, r1_neg, pt0.normal_dir);
          } else {
            const double u_cdf = rng.uniform01();
            const double u_jit = rng.uniform01();
            const double v_jit = rng.uniform01();
            r1_neg = first_layered_tbl->sample_first_hop_with_u(
                pt0.pos, L1, pt0.normal_dir, /*positive_weight_half=*/false, u_cdf, u_jit, v_jit);
            r1_pos = first_layered_tbl->sample_first_hop_with_u(
                pt0.pos, L1, pt0.normal_dir, /*positive_weight_half=*/true, u_cdf, u_jit, v_jit);
          }

          const WalkHit hit_neg = trace_markov_walk(r1_neg, rng);
          const WalkHit hit_pos = trace_markov_walk(r1_pos, rng);

          const double half_w = 0.5 * w_mag;
          const double half_w_sq = half_w * half_w;
          if (hit_pos.cid != hit_neg.cid) {
            if (hit_pos.cid >= 0) {
              add_cond_sample(hit_pos.cid, +half_w, half_w_sq);
            }
            if (hit_neg.cid >= 0) {
              add_cond_sample(hit_neg.cid, -half_w, half_w_sq);
            }
          }

          if (track_tags && !(hit_pos.cid == hit_neg.cid && hit_pos.tag == hit_neg.tag)) {
            auto& acc_pos = local_tag_acc[{pt0.src_tag, hit_pos.cid, hit_pos.tag}];
            acc_pos.sum += half_w;
            acc_pos.sum_sq += half_w_sq;

            auto& acc_neg = local_tag_acc[{pt0.src_tag, hit_neg.cid, hit_neg.tag}];
            acc_neg.sum -= half_w;
            acc_neg.sum_sq += half_w_sq;
          }
        } else {
          const bool pos_half = (rng.uniform01() < 0.5);
          const Point3D r1 =
              (first_layered_tbl == nullptr)
                  ? gtable.sample_first_hop(pt0.pos, L1, pt0.normal_dir, pos_half, rng)
                  : first_layered_tbl->sample_first_hop(pt0.pos, L1, pt0.normal_dir, pos_half, rng);
          const WalkHit hit = trace_markov_walk(r1, rng);
          const double val = pos_half ? (+w_mag) : (-w_mag);
          if (hit.cid >= 0) {
            add_cond_sample(hit.cid, val, val * val);
          }
          if (track_tags) {
            auto& acc = local_tag_acc[{pt0.src_tag, hit.cid, hit.tag}];
            acc.sum += val;
            acc.sum_sq += val * val;
          }
        }
      }
    }

    // 按固定线程编号 0 .. max_threads - 1 顺序归约，彻底消除浮点乱序抖动与互斥锁开销
    std::vector<std::pair<int, StatAcc>> sorted_sparse;
    for (int t = 0; t < max_threads; ++t) {
      const auto tz = static_cast<std::size_t>(t);
      if (use_sparse_acc) {
        if (!thread_sparse[tz].empty()) {
          sorted_sparse.assign(thread_sparse[tz].begin(), thread_sparse[tz].end());
          std::sort(sorted_sparse.begin(),
                    sorted_sparse.end(),
                    [](const auto& a, const auto& b) { return a.first < b.first; });
          for (const auto& [cid, acc] : sorted_sparse) {
            auto& dst = global_sparse_acc[cid];
            dst.sum += acc.sum;
            dst.sum_sq += acc.sum_sq;
          }
        }
      } else {
        for (int j = 0; j < n_cond; ++j) {
          const auto jz = static_cast<std::size_t>(j);
          sum[jz] += thread_sums[tz][jz];
          sum_sq[jz] += thread_sum_sqs[tz][jz];
        }
      }
      if (track_tags) {
        for (const auto& [k, v] : thread_tags[tz]) {
          auto& dst = global_tag_acc[k];
          dst.sum += v.sum;
          dst.sum_sq += v.sum_sq;
        }
      }
    }

    total_samples += cur_batch;
    ++num_batches;

    if (total_samples >= std::max<std::size_t>(2, _config.min_walks) &&
        _config.target_rel_error > 0.0) {
      const double n_d = static_cast<double>(total_samples);
      double master_s = 0.0;
      double master_sq = 0.0;
      if (use_sparse_acc) {
        const auto it = global_sparse_acc.find(master_id);
        if (it != global_sparse_acc.end()) {
          master_s = it->second.sum;
          master_sq = it->second.sum_sq;
        }
      } else {
        master_s = sum[static_cast<std::size_t>(master_id)];
        master_sq = sum_sq[static_cast<std::size_t>(master_id)];
      }
      const double mean_cmm = master_s / n_d;
      const double var_cmm = (master_sq / n_d - mean_cmm * mean_cmm) / (n_d - 1.0);
      const double std_err_cmm = std::sqrt(std::max(0.0, var_cmm));
      if (mean_cmm > 0.0 && std_err_cmm <= _config.target_rel_error * mean_cmm) {
        break;
      }
    }
  }

  // Step 4: 汇总电容估计值、1-sigma 标准误、子块稀疏耦合表与运行统计
  SolveResult res;
  res.master_id = master_id;
  res.capacitances.assign(static_cast<std::size_t>(n_cond), 0.0);
  res.std_errors.assign(static_cast<std::size_t>(n_cond), 0.0);

  const double n_d = static_cast<double>(total_samples);
  if (use_sparse_acc) {
    for (const auto& [cid, acc] : global_sparse_acc) {
      const double mean = acc.sum / n_d;
      res.capacitances[static_cast<std::size_t>(cid)] = mean;
      if (total_samples > 1) {
        const double var = (acc.sum_sq / n_d - mean * mean) / (n_d - 1.0);
        res.std_errors[static_cast<std::size_t>(cid)] = std::sqrt(std::max(0.0, var));
      }
    }
  } else {
    for (int j = 0; j < n_cond; ++j) {
      const double mean = sum[static_cast<std::size_t>(j)] / n_d;
      res.capacitances[static_cast<std::size_t>(j)] = mean;
      if (total_samples > 1) {
        const double var = (sum_sq[static_cast<std::size_t>(j)] / n_d - mean * mean) / (n_d - 1.0);
        res.std_errors[static_cast<std::size_t>(j)] = std::sqrt(std::max(0.0, var));
      }
    }
  }

  if (track_tags) {
    res.tag_couplings.reserve(global_tag_acc.size());
    for (const auto& [k, acc] : global_tag_acc) {
      const double mean = acc.sum / n_d;
      double se = 0.0;
      if (total_samples > 1) {
        const double var = (acc.sum_sq / n_d - mean * mean) / (n_d - 1.0);
        se = std::sqrt(std::max(0.0, var));
      }
      res.tag_couplings.push_back({k.src_tag, k.dst_cond, k.dst_tag, mean, se});
    }
    std::sort(res.tag_couplings.begin(),
              res.tag_couplings.end(),
              [](const TagCoupling& a, const TagCoupling& b) {
                if (a.src_tag != b.src_tag) return a.src_tag < b.src_tag;
                if (a.dst_cond != b.dst_cond) return a.dst_cond < b.dst_cond;
                return a.dst_tag < b.dst_tag;
              });
  }

  const auto t_end = Clock::now();
  res.stats.setup_ms = std::chrono::duration<double, std::milli>(t_setup - t_start).count();
  res.stats.solve_ms = std::chrono::duration<double, std::milli>(t_end - t_setup).count();
  res.stats.total_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
  res.stats.num_walks = _config.use_antithetic ? (2 * total_samples) : total_samples;
  res.stats.iterations = num_batches;
  return res;
}

std::vector<SolveResult> FRW3DSolver::solve_all(const CompiledScene3D& compiled,
                                                bool symmetrize) const {
  const int n_cond = static_cast<int>(compiled.num_conductors());
  std::vector<SolveResult> rows(static_cast<std::size_t>(n_cond));
  for (int m = 0; m < n_cond; ++m) {
    rows[static_cast<std::size_t>(m)] = solve(compiled, m);
  }

  if (symmetrize && n_cond > 1) {
    for (int i = 0; i < n_cond; ++i) {
      for (int j = i + 1; j < n_cond; ++j) {
        const double cij = rows[i].capacitances[j];
        const double cji = rows[j].capacitances[i];
        const double v_ij = rows[i].std_errors[j] * rows[i].std_errors[j];
        const double v_ji = rows[j].std_errors[i] * rows[j].std_errors[i];

        double c_sym = 0.5 * (cij + cji);
        double se_sym = 0.5 * std::hypot(rows[i].std_errors[j], rows[j].std_errors[i]);
        if (v_ij > 1e-30 && v_ji > 1e-30) {
          c_sym = (v_ji * cij + v_ij * cji) / (v_ij + v_ji);
          se_sym = std::sqrt((v_ij * v_ji) / (v_ij + v_ji));
        }
        c_sym = std::min(0.0, c_sym);
        rows[i].capacitances[j] = c_sym;
        rows[j].capacitances[i] = c_sym;
        rows[i].std_errors[j] = se_sym;
        rows[j].std_errors[i] = se_sym;
      }
    }
  }
  return rows;
}

}  // namespace sfs::frw
