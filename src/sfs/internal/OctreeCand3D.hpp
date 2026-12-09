#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "FlatBvh3D.hpp"

namespace sfs::internal {

struct OctNode3D {
  int first_child_or_cand = 0;  // cand_count < 0: 连续子节点首下标; >= 0: _cands 偏移下标
  int cand_count = 0;           // -1: 8叉(XYZ)内部节点; -2: 4叉(XY扁平层)内部节点; >= 0: 叶子候选盒数
};

struct OctreeBuildConfig {
  int max_depth = 8;            // 最大细分深度 (自适应扁平 XY 四叉 + 立体八叉，最高等效 256x256 平面网格)
  int leaf_max_cands = 12;      // 叶节点停止分裂的目标候选盒上限
  bool ground_bottom = true;    // 是否计入 z = ground_z 底面距离上界进行剪枝
  double ground_z = 0.0;
};

/**
 * 各向异性自适应四叉/八叉树 + 距离上限剪枝 CSR 候选表
 *   - 芯片大版图扁平区 (dz <= 0.45 * max(dx, dy)) 自动采用 4 叉 XY 切分，避免在极薄 Z 轴上无谓翻倍膨胀；
 *   - 进入局部近立方体区后自动切换为 8 叉 XYZ 立体切分，单跳 O(1) 无回溯直达叶节点。
 */
class OctreeCand3D {
 public:
  OctreeCand3D() = default;

  void build(const FlatBvh3D& bvh, const Box3D& domain, const OctreeBuildConfig& cfg);

  void clear() noexcept;

  bool empty() const noexcept { return _nodes.empty(); }
  const Box3D& bounds() const noexcept { return _bounds; }
  std::size_t num_nodes() const noexcept { return _nodes.size(); }
  std::size_t num_leaves() const noexcept { return _num_leaves; }
  std::size_t total_candidates() const noexcept { return _cands.size(); }
  double avg_candidates_per_leaf() const noexcept {
    return (_num_leaves > 0)
               ? (static_cast<double>(_cands.size()) / static_cast<double>(_num_leaves))
               : 0.0;
  }

  const std::vector<OctNode3D>& nodes() const noexcept { return _nodes; }
  const std::vector<int>& candidates() const noexcept { return _cands; }

  // 从外部快照恢复并校验树拓扑与候选下标范围
  void restore(const Box3D& bounds,
               std::vector<OctNode3D> nodes,
               std::vector<int> cands,
               int num_bvh_items);

  bool contains(double px, double py, double pz) const noexcept {
    return !_nodes.empty() && px >= _bounds.xl && px <= _bounds.xr && py >= _bounds.yl &&
           py <= _bounds.yr && pz >= _bounds.zl && pz <= _bounds.zr;
  }

  // 无回溯 O(1) 定位点 (px, py, pz) 所属叶节点的连续候选盒下标切片
  std::span<const int> lookup_candidates(double px, double py, double pz) const noexcept {
    double x0 = _bounds.xl, x1 = _bounds.xr;
    double y0 = _bounds.yl, y1 = _bounds.yr;
    double z0 = _bounds.zl, z1 = _bounds.zr;

    int u = 0;
    while (true) {
      const OctNode3D nd = _nodes[static_cast<std::size_t>(u)];
      if (nd.cand_count >= 0) {
        return std::span<const int>(
            _cands.data() + nd.first_child_or_cand, static_cast<std::size_t>(nd.cand_count));
      }

      const double mx = 0.5 * (x0 + x1);
      const double my = 0.5 * (y0 + y1);

      int child = 0;
      if (px >= mx) {
        child |= 1;
        x0 = mx;
      } else {
        x1 = mx;
      }
      if (py >= my) {
        child |= 2;
        y0 = my;
      } else {
        y1 = my;
      }
      if (nd.cand_count == -1) {
        const double mz = 0.5 * (z0 + z1);
        if (pz >= mz) {
          child |= 4;
          z0 = mz;
        } else {
          z1 = mz;
        }
      }
      u = nd.first_child_or_cand + child;
    }
  }

 private:
  Box3D _bounds{};
  std::vector<OctNode3D> _nodes;
  std::vector<int> _cands;
  std::size_t _num_leaves = 0;
};

}  // namespace sfs::internal
