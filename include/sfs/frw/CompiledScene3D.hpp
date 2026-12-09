#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "sfs/core/Config.hpp"
#include "sfs/core/Scene.hpp"
#include "sfs/frw/FRWConfig.hpp"

namespace sfs::frw {

class FRW3DSolver;
struct CompiledSceneSnapshot3D;

/**
 * 预编译只读三维场景句柄（Build-Once, Extract-Many-Nets）
 *
 * 设计契约：
 *   1) 单点入口校验：所有几何、物理边界能力匹配与编译期参数校验仅在 set_scene() / restore_snapshot()
 *      入口执行一次；后续成千上万次 solve() 内核直接信任已编译状态，零重复全表校验与零临时重建格林表。
 *   2) 纯数据结构持久化边界：库内不包含任何磁盘文件 I/O，仅提供静态版本号 kVersion 与纯内存
 *      平坦数组快照结构 CompiledSceneSnapshot3D，供外部自由落盘、压缩或共享内存映射。
 *   3) 线程安全：set_scene() 完成后，CompiledScene3D 只读句柄可被任意多线程并发传入 FRW3DSolver::solve()。
 */
class CompiledScene3D {
 public:
  static constexpr std::uint32_t kVersion = 2U;

  static constexpr SceneFeatureFlags kSupportedFeatures = SceneFeature::kMultiLayerDiel;

  CompiledScene3D() = default;
  explicit CompiledScene3D(const Scene3D& scene,
                           const FRWCompileConfig& config = FRWCompileConfig{});
  explicit CompiledScene3D(Scene3D&& scene,
                           const FRWCompileConfig& config = FRWCompileConfig{});
  CompiledScene3D(const Scene3D& scene, const ParamTable& compile_table);
  CompiledScene3D(Scene3D&& scene, const ParamTable& compile_table);
  ~CompiledScene3D();

  CompiledScene3D(const CompiledScene3D&) = default;
  CompiledScene3D& operator=(const CompiledScene3D&) = default;
  CompiledScene3D(CompiledScene3D&&) noexcept = default;
  CompiledScene3D& operator=(CompiledScene3D&&) noexcept = default;

  // 静态能力预检（不抛异常）
  static Status check_scene_support(const Scene3D& scene) noexcept;

  // 唯一场景设置与编译入口（在此处完成单点合法性校验与空间索引/格林表构建）
  void set_scene(const Scene3D& scene, const FRWCompileConfig& config = FRWCompileConfig{});
  void set_scene(Scene3D&& scene, const FRWCompileConfig& config = FRWCompileConfig{});
  void set_scene(const Scene3D& scene, const ParamTable& compile_table);
  void set_scene(Scene3D&& scene, const ParamTable& compile_table);

  // 纯内存平坦快照导出与恢复（恢复时校验 version == kVersion 与全部索引拓扑不变量）
  CompiledSceneSnapshot3D export_snapshot() const;
  void restore_snapshot(const CompiledSceneSnapshot3D& snapshot);

  bool empty() const noexcept { return !_impl; }
  const Scene3D& scene() const;
  const FRWCompileConfig& compile_config() const;
  std::size_t num_conductors() const;
  std::size_t num_indexed_boxes() const;
  std::size_t num_bvh_nodes() const;
  std::size_t num_octree_nodes() const;
  std::size_t num_octree_leaves() const;
  bool uses_spatial_grid() const;
  double avg_candidates_per_cell() const;
  double setup_ms() const;

 private:
  friend class FRW3DSolver;
  struct Impl;
  std::shared_ptr<const Impl> _impl;
};

/**
 * 纯内存预编译场景平坦数据快照 v2（零指针、零文件格式耦合，完整保留 Scene3D 物理边界与编译参数）
 */
struct CompiledSceneSnapshot3D {
  std::uint32_t version = CompiledScene3D::kVersion;
  bool enable_layered_diel = true;
  int unit_cube_panels = 32;
  int diel_z_slots = 16;
  double open_kill_radius_factor = 15.0;

  Scene3D scene;

  struct IndexedItemRecord {
    Box3D box{};
    int cond_id = -1;
    int orig_idx = 0;
  };

  struct BvhNodeRecord {
    Box3D bbox{};
    int right_or_first = 0;
    int count = 0;
  };

  struct OctNodeRecord {
    int first_child_or_cand = 0;
    int cand_count = 0;
  };

  std::vector<IndexedItemRecord> bvh_items;
  std::vector<BvhNodeRecord> bvh_nodes;

  bool has_octree = false;
  Box3D octree_bounds{};
  std::vector<OctNodeRecord> octree_nodes;
  std::vector<int> octree_cands;
};

}  // namespace sfs::frw
