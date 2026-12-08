#include "sfs/frw/FRW2DSolver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "Rng.hpp"

namespace sfs::frw {

FRW2DSolver::FRW2DSolver(const FRWConfig& config) : _config(config) {}

SolveResult FRW2DSolver::solve(const Scene2D& scene, int master_id) const {
  using Clock = std::chrono::steady_clock;
  const auto t_start = Clock::now();

  scene.validate();
  const int n_cond = static_cast<int>(scene.conductors.size());
  if (master_id < 0 || master_id >= n_cond) {
    throw std::out_of_range("sfs::frw::FRW2DSolver::solve(): master_id out of range");
  }

  // =========================================================================
  // 【Step 1: 构建包围 master_id 的 2D 矩形高斯框 G_m 并构造起点采样器】
  // =========================================================================
  constexpr double kPi = std::numbers::pi;

  // 1.1 统计全场范围（确定接地平面 z_min 与开放空间无穷远逃逸半径 kill_radius）
  double z_min = std::numeric_limits<double>::infinity();
  double scene_xl = std::numeric_limits<double>::infinity();
  double scene_xr = -std::numeric_limits<double>::infinity();
  double scene_zr = -std::numeric_limits<double>::infinity();

  for (const DielectricLayer& layer : scene.dielectric_layers) {
    z_min = std::min(z_min, layer.z0);
    scene_zr = std::max(scene_zr, layer.z1);
  }
  for (const Conductor2D& cond : scene.conductors) {
    for (const Box2D& b : cond.blocks) {
      scene_xl = std::min(scene_xl, b.xl);
      scene_xr = std::max(scene_xr, b.xr);
      z_min = std::min(z_min, b.zl);
      scene_zr = std::max(scene_zr, b.zr);
    }
  }
  for (const Box2D& g : scene.ground_shields) {
    scene_xl = std::min(scene_xl, g.xl);
    scene_xr = std::max(scene_xr, g.xr);
    z_min = std::min(z_min, g.zl);
    scene_zr = std::max(scene_zr, g.zr);
  }
  const double cx_scene = 0.5 * (scene_xl + scene_xr);
  const double cz_scene = 0.5 * (z_min + scene_zr);
  const double kill_radius =
      _config.kill_radius_factor * std::max({scene_xr - scene_xl, scene_zr - z_min, 1.0});

  // 1.2 求主导体包围盒 [m_xl, m_xr] x [m_zl, m_zr]
  double m_xl = std::numeric_limits<double>::infinity();
  double m_xr = -std::numeric_limits<double>::infinity();
  double m_zl = std::numeric_limits<double>::infinity();
  double m_zr = -std::numeric_limits<double>::infinity();
  for (const Box2D& b : scene.conductors[master_id].blocks) {
    m_xl = std::min(m_xl, b.xl);
    m_xr = std::max(m_xr, b.xr);
    m_zl = std::min(m_zl, b.zl);
    m_zr = std::max(m_zr, b.zr);
  }

  // 1.3 中距膨胀法：沿 -X, +X, -Z, +Z 测量到外部障碍物的安全间距，取一半作为外扩距离
  double d_xn = 2.0 * _config.default_inflate;
  double d_xp = 2.0 * _config.default_inflate;
  double d_zn = 2.0 * _config.default_inflate;
  double d_zp = 2.0 * _config.default_inflate;

  if (_config.ground_bottom) {
    d_zn = std::min(d_zn, m_zl - z_min);
  }

  auto clamp_by_obstacle = [&](const Box2D& o) {
    const double gap_xn = m_xl - o.xr;
    const double gap_xp = o.xl - m_xr;
    const double gap_zn = m_zl - o.zr;
    const double gap_zp = o.zl - m_zr;
    const double sep = std::max({gap_xn, gap_xp, gap_zn, gap_zp});
    if (sep > 0.0) {
      if (gap_xn == sep) d_xn = std::min(d_xn, gap_xn);
      if (gap_xp == sep) d_xp = std::min(d_xp, gap_xp);
      if (gap_zn == sep) d_zn = std::min(d_zn, gap_zn);
      if (gap_zp == sep) d_zp = std::min(d_zp, gap_zp);
    }
  };

  for (int cid = 0; cid < n_cond; ++cid) {
    if (cid == master_id) continue;
    for (const Box2D& o : scene.conductors[cid].blocks) {
      clamp_by_obstacle(o);
    }
  }
  for (const Box2D& g : scene.ground_shields) {
    clamp_by_obstacle(g);
  }

  const double gx_l = m_xl - 0.5 * d_xn;
  const double gx_r = m_xr + 0.5 * d_xp;
  const double gz_l = m_zl - 0.5 * d_zn;
  const double gz_r = m_zr + 0.5 * d_zp;

  const double gw = gx_r - gx_l;
  const double gh = gz_r - gz_l;
  const double perim = 2.0 * (gw + gh);

  // 1.4 均匀介质总介电通量因子 F = eps * 周长，以及按边长均匀抽起点的采样器
  const double eps = EPS0 * scene.dielectric_layers.front().er;
  const double F = eps * perim;

  struct GaussPoint2D {
    double x = 0.0;
    double z = 0.0;
    double theta_n = 0.0;  // 外法向角: 右 0, 上 +pi/2, 左 pi, 下 -pi/2
  };

  auto sample_gaussian_point = [&](Rng& rng) -> GaussPoint2D {
    const double s = rng.uniform(0.0, perim);
    if (s < gw) {
      // 底边 (z = gz_l)，外法向朝下 (-Z -> -pi/2)
      return {gx_l + s, gz_l, -0.5 * kPi};
    } else if (s < gw + gh) {
      // 右边 (x = gx_r)，外法向朝右 (+X -> 0)
      return {gx_r, gz_l + (s - gw), 0.0};
    } else if (s < 2.0 * gw + gh) {
      // 顶边 (z = gz_r)，外法向朝上 (+Z -> +pi/2)
      return {gx_l + (s - gw - gh), gz_r, +0.5 * kPi};
    } else {
      // 左边 (x = gx_l)，外法向朝左 (-X -> pi)
      const double dz = std::clamp(s - (2.0 * gw + gh), 0.0, gh);
      return {gx_l, gz_l + dz, kPi};
    }
  };

  // =========================================================================
  // 【Step 2: 查询点 (x, z) 处的最大无导体圆半径 R 与最近障碍物】
  // =========================================================================
  struct FlatBox2D {
    Box2D box;
    int cid = -1;
  };
  std::vector<FlatBox2D> flat_boxes;
  for (int cid = 0; cid < n_cond; ++cid) {
    for (const Box2D& b : scene.conductors[cid].blocks) {
      flat_boxes.push_back({b, cid});
    }
  }
  for (const Box2D& g : scene.ground_shields) {
    flat_boxes.push_back({g, -1});  // 0V 接地屏蔽几何池
  }

  struct CircleQuery2D {
    double radius = 0.0;   // 最大无导体空心圆半径 R >= 0
    int nearest_cid = -1;  // 紧贴圆周的最近导体编号 (>=0)；若贴在底面接地层则为 -1
  };

  auto query_max_empty_circle = [&](double x, double z) -> CircleQuery2D {
    double min_r2 = std::numeric_limits<double>::infinity();
    int nearest_cid = -1;

    for (const FlatBox2D& fb : flat_boxes) {
      const double dx = std::max({fb.box.xl - x, 0.0, x - fb.box.xr});
      const double dz = std::max({fb.box.zl - z, 0.0, z - fb.box.zr});
      const double d2 = dx * dx + dz * dz;
      if (d2 < min_r2) {
        min_r2 = d2;
        nearest_cid = fb.cid;
      }
    }

    double min_r = std::sqrt(min_r2);
    if (_config.ground_bottom) {
      const double dz_gnd = std::max(0.0, z - z_min);
      if (dz_gnd < min_r) {
        min_r = dz_gnd;
        nearest_cid = -1;  // 命中 0V 接地硅衬底
      }
    }
    return {min_r, nearest_cid};
  };

  const auto t_setup = Clock::now();

  // =========================================================================
  // 【Step 3: 马尔可夫游走迭代函数】
  // =========================================================================
    
    auto trace_walk = [&](double x, double z, Rng& rng) -> int {
        int step = 0;
        while (step < _config.max_hops_per_walk) {
            if (std::hypot(x - cx_scene, z - cz_scene) > kill_radius) {
                return -1;
            } else {
                const CircleQuery2D q = query_max_empty_circle(x, z);
                if (q.radius <= _config.absorb_eps) {
                    return q.nearest_cid; // hit conductor (>=0) or reach sub (=-1)
                } else {
                    double theta = 2.0 * kPi * rng.uniform01();
                    x += q.radius * std::cos(theta);
                    z += q.radius * std::sin(theta);
                }
            }

            step++;
        }

        return -1;
    };
  // =========================================================================
  // 【Step 4: 首跳梯度重要性采样 + 对偶采样 & 批量在线 1-sigma 收敛终止】
  // =========================================================================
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
        const GaussPoint2D gp = sample_gaussian_point(rng);
        const double R1 = query_max_empty_circle(gp.x, gp.z).radius;
        if (!(R1 > 0.0)) continue;

        const double w_mag = (4.0 * F) / (kPi * R1);
        const double alpha = std::asin(2.0 * rng.uniform01() - 1.0);
        const double theta_neg = gp.theta_n + alpha;  // 朝框外半圆 (-w_mag)

        if (_config.use_antithetic) {
          const double theta_pos = theta_neg + kPi;  // 朝框内对偶半圆 (+w_mag)
          const int hit_neg =
              trace_walk(gp.x + R1 * std::cos(theta_neg), gp.z + R1 * std::sin(theta_neg), rng);
          const int hit_pos =
              trace_walk(gp.x + R1 * std::cos(theta_pos), gp.z + R1 * std::sin(theta_pos), rng);

          // 若两条对偶路径落入同一导体 (或同时接地)，一正一负严格抵消为 0！
          if (hit_pos != hit_neg) {
            if (hit_pos >= 0) {
              const double val = +0.5 * w_mag;
              local_sum[hit_pos] += val;
              local_sum_sq[hit_pos] += val * val;
            }
            if (hit_neg >= 0) {
              const double val = -0.5 * w_mag;
              local_sum[hit_neg] += val;
              local_sum_sq[hit_neg] += val * val;
            }
          }
        } else {
          const bool inward = (rng.uniform01() < 0.5);
          const double theta = inward ? (theta_neg + kPi) : theta_neg;
          const int hit =
              trace_walk(gp.x + R1 * std::cos(theta), gp.z + R1 * std::sin(theta), rng);
          if (hit >= 0) {
            const double val = inward ? (+w_mag) : (-w_mag);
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
