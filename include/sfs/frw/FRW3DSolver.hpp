#pragma once

#include <cstddef>
#include <optional>
#include <vector>

#include "sfs/core/Config.hpp"
#include "sfs/core/ISolver.hpp"
#include "sfs/core/Status.hpp"
#include "sfs/frw/CompiledScene3D.hpp"
#include "sfs/frw/FRWConfig.hpp"

namespace sfs::frw {

/**
 * 三维立方体过渡域悬浮随机行走电容求解器 (Walk-on-Cubes)
 *
 * 支持：
 *   - 编译期配置 (FRWCompileConfig) 与逐网求解配置 (FRWSolveConfig) 严格解耦
 *   - 多层异质平面介质双层伴随 FDM 格林表 + 缩格对齐 (Cube Shrinking)
 *   - 0V 接地屏蔽池 (ground_shields)、细粒度子节点与吸收归宿细分 (CouplingSink)
 *   - 显著耦合邻居联合收敛监控、局部 Halo 截断与确定性线程数控制
 */
class FRW3DSolver final : public ISolver3D {
 public:
  static constexpr SceneFeatureFlags kSupportedFeatures = CompiledScene3D::kSupportedFeatures;

  FRW3DSolver() = default;
  explicit FRW3DSolver(const FRWSolveConfig& solve_config,
                       const FRWCompileConfig& compile_config = FRWCompileConfig{});
  explicit FRW3DSolver(const ParamTable& solve_table);
  ~FRW3DSolver() override = default;

  SceneFeatureFlags supported_features() const noexcept override { return kSupportedFeatures; }

  // 逐网采样求解配置接口
  void set_config(const FRWSolveConfig& config);
  void set_config(const ParamTable& solve_table) { _solve_config.set_config(solve_table); }
  Status apply_config(const ParamTable& solve_table) noexcept {
    return _solve_config.apply(solve_table);
  }
  const FRWSolveConfig& config() const noexcept { return _solve_config; }

  // 单步便捷调用 solve(Scene3D) / set_scene(Scene3D) 时使用的默认场景编译配置
  void set_compile_config(const FRWCompileConfig& compile_config);
  void set_compile_config(const ParamTable& compile_table) {
    _compile_config.set_config(compile_table);
  }
  Status apply_compile_config(const ParamTable& compile_table) noexcept {
    return _compile_config.apply(compile_table);
  }
  const FRWCompileConfig& compile_config() const noexcept { return _compile_config; }

  // 可选绑定场景接口（仅在 set_scene 入口执行一次校验与空间索引构建，之后可反复调用 solve_bound）
  void set_scene(const Scene3D& scene);
  void set_scene(Scene3D&& scene);
  void set_scene(CompiledScene3D compiled) noexcept { _bound_scene = std::move(compiled); }
  bool has_bound_scene() const noexcept {
    return _bound_scene.has_value() && !_bound_scene->empty();
  }
  SolveResult solve_bound(int master_id = 0) const;

  // 单主导体便捷求解接口（兼容 ISolver3D）
  SolveResult solve(const Scene3D& scene, int master_id = 0) const override;

  // 基于预编译场景的零重复建索引高速求解接口（支持逐网临时覆写 FRWSolveConfig 或 ParamTable）
  SolveResult solve(const CompiledScene3D& compiled, int master_id = 0) const;
  SolveResult solve(const CompiledScene3D& compiled,
                    int master_id,
                    const FRWSolveConfig& override_cfg) const;
  SolveResult solve(const CompiledScene3D& compiled,
                    int master_id,
                    const ParamTable& override_table) const;

  // 提取全部 N 个信号导体的完整 N x N 电容矩阵（symmetrize=true 时执行反方差互易对称化 C_ij == C_ji）
  std::vector<SolveResult> solve_all(const CompiledScene3D& compiled,
                                     bool symmetrize = true) const;

 private:
  FRWSolveConfig _solve_config{};
  FRWCompileConfig _compile_config{};
  std::optional<CompiledScene3D> _bound_scene;
};

}  // namespace sfs::frw
