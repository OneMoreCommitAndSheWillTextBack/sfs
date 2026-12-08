#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include "sfs/core/ISolver.hpp"
#include "sfs/frw/FRWConfig.hpp"

namespace sfs::frw {

class FRW3DSolver;

/**
 * 预编译只读三维场景句柄（Build-Once, Extract-Many-Nets）
 *
 * 针对千万门级大规模提取场景设计：
 *   - 在构造时一次性构建三维空间邻近加速索引 (含距离上限剪枝 O(1) 网格) 与双层异质介质格林表句柄
 *   - 线程安全只读，可被多个线程同时传入 FRW3DSolver::solve(compiled, master_id) 并发提取上万条关键网络
 */
class CompiledScene3D {
 public:
  explicit CompiledScene3D(const Scene3D& scene, const FRWConfig& config = FRWConfig{});
  explicit CompiledScene3D(Scene3D&& scene, const FRWConfig& config = FRWConfig{});
  ~CompiledScene3D();

  CompiledScene3D(const CompiledScene3D&) = default;
  CompiledScene3D& operator=(const CompiledScene3D&) = default;
  CompiledScene3D(CompiledScene3D&&) noexcept = default;
  CompiledScene3D& operator=(CompiledScene3D&&) noexcept = default;

  const Scene3D& scene() const;
  std::size_t num_conductors() const;
  std::size_t num_indexed_boxes() const;
  bool uses_spatial_grid() const;
  double avg_candidates_per_cell() const;
  double setup_ms() const;

 private:
  friend class FRW3DSolver;
  struct Impl;
  std::shared_ptr<const Impl> _impl;
};

/**
 * 三维立方体过渡域悬浮随机行走电容求解器 (Walk-on-Cubes)
 *
 * 支持：
 *   - 多层异质平面介质双层伴随 FDM 格林表 + 缩格对齐 (Cube Shrinking)
 *   - 0V 接地屏蔽几何池 (Scene3D::ground_shields) 与细粒度子节点电容归属 (SolveResult::tag_couplings)
 *   - CompiledScene3D 场景持久化复用与全矩阵互易反方差对称融合 (solve_all)
 */
class FRW3DSolver final : public ISolver3D {
 public:
  FRW3DSolver() = default;
  explicit FRW3DSolver(const FRWConfig& config);
  ~FRW3DSolver() override = default;

  void set_config(const FRWConfig& config) { _config = config; }
  const FRWConfig& config() const { return _config; }

  // 单主导体便捷求解接口（兼容 ISolver3D）
  SolveResult solve(const Scene3D& scene, int master_id = 0) const override;

  // 基于预编译场景的零重复建索引高速求解接口
  SolveResult solve(const CompiledScene3D& compiled, int master_id = 0) const;

  // 提取全部 N 个信号导体的完整 N x N 电容矩阵（symmetrize=true 时执行反方差互易对称化 C_ij == C_ji）
  std::vector<SolveResult> solve_all(const CompiledScene3D& compiled,
                                     bool symmetrize = true) const;

 private:
  FRWConfig _config{};
};

}  // namespace sfs::frw
