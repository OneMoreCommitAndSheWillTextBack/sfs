#pragma once

#include <cstddef>
#include <optional>
#include <vector>

#include "sfs/core/ISolver.hpp"
#include "sfs/frw/CompiledScene3D.hpp"
#include "sfs/frw/FRWConfig.hpp"

namespace sfs::frw {

/**
 * 三维立方体过渡域悬浮随机行走电容求解器 (Walk-on-Cubes)
 *
 * 支持：
 *   - 多层异质平面介质双层伴随 FDM 格林表 + 缩格对齐 (Cube Shrinking)
 *   - 0V 接地屏蔽几何池 (Scene3D::ground_shields) 与细粒度子节点电容归属 (SolveResult::tag_couplings)
 *   - CompiledScene3D / set_scene 单点校验持久化复用、局部 Halo 截断与大规模信号网稀疏记账
 */
class FRW3DSolver final : public ISolver3D {
 public:
  FRW3DSolver() = default;
  explicit FRW3DSolver(const FRWConfig& config);
  ~FRW3DSolver() override = default;

  void set_config(const FRWConfig& config) { _config = config; }
  const FRWConfig& config() const { return _config; }

  // 可选绑定场景接口（仅在 set_scene 入口执行一次校验与空间索引构建，之后可反复调用 solve_bound）
  void set_scene(const Scene3D& scene);
  void set_scene(Scene3D&& scene);
  void set_scene(CompiledScene3D compiled) noexcept { _bound_scene = std::move(compiled); }
  bool has_bound_scene() const noexcept { return _bound_scene.has_value() && !_bound_scene->empty(); }
  SolveResult solve_bound(int master_id = 0) const;

  // 单主导体便捷求解接口（兼容 ISolver3D）
  SolveResult solve(const Scene3D& scene, int master_id = 0) const override;

  // 基于预编译场景的零重复建索引高速求解接口
  SolveResult solve(const CompiledScene3D& compiled, int master_id = 0) const;

  // 提取全部 N 个信号导体的完整 N x N 电容矩阵（symmetrize=true 时执行反方差互易对称化 C_ij == C_ji）
  std::vector<SolveResult> solve_all(const CompiledScene3D& compiled,
                                     bool symmetrize = true) const;

 private:
  FRWConfig _config{};
  std::optional<CompiledScene3D> _bound_scene;
};

}  // namespace sfs::frw
