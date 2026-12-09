#pragma once

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

#include "sfs/core/Types.hpp"

namespace sfs::internal {

struct IndexedBox3D {
  Box3D box{};
  int cond_id = -1;   // >= 0: 信号导体编号; -2: ground_shields (0V 屏蔽地)
  int orig_idx = 0;   // 原始未切段几何块编号
};

struct BvhNode3D {
  Box3D bbox{};
  int right_or_first = 0;  // count == 0: 右子树下标 (左子树恒为 node + 1); count > 0: 叶子首元素下标
  int count = 0;           // 0: 内部节点; > 0: 叶子元素个数
};

struct NearestBoxHit3D {
  double dist = 0.0;       // 有符号切比雪夫 L_inf 距离
  int cond_id = -1;        // >= 0 信号导体, -2 接地屏蔽块, -1 未命中
  int tag = 0;             // 命中盒的 Box3D::tag
  int item_idx = -1;       // 命中 _items 下标
};

inline double box_signed_linf_dist(double px, double py, double pz, const Box3D& b) noexcept {
  const double dx = std::max(b.xl - px, px - b.xr);
  const double dy = std::max(b.yl - py, py - b.yr);
  const double dz = std::max(b.zl - pz, pz - b.zr);
  return std::max({dx, dy, dz});
}

inline bool boxes_overlap_3d(const Box3D& a, const Box3D& b) noexcept {
  return a.xl <= b.xr && a.xr >= b.xl && a.yl <= b.yr && a.yr >= b.yl && a.zl <= b.zr &&
         a.zr >= b.zl;
}

/**
 * 内部高性能扁平静态 AABB-BVH（内置超长走线/电源条自动虚拟切段，彻底消除长跨度包围盒重叠）
 */
class FlatBvh3D {
 public:
  FlatBvh3D() = default;

  void build(std::span<const IndexedBox3D> raw_items,
             int leaf_max_items = 6,
             bool enable_chopping = true);

  void clear() noexcept;

  bool empty() const noexcept { return _nodes.empty(); }
  std::size_t num_items() const noexcept { return _items.size(); }
  std::size_t num_nodes() const noexcept { return _nodes.size(); }
  Box3D root_bounds() const noexcept { return _nodes.empty() ? Box3D{} : _nodes.front().bbox; }

  const std::vector<IndexedBox3D>& items() const noexcept { return _items; }
  const std::vector<BvhNode3D>& nodes() const noexcept { return _nodes; }

  // 从外部快照恢复并校验节点拓扑与下标合法性
  void restore(std::vector<IndexedBox3D> items, std::vector<BvhNode3D> nodes);

  // 分支限界精确 L_inf 最近邻查询：O(log N)，支持 exclude_cond 跳过指定导体
  NearestBoxHit3D query_nearest_linf(double px,
                                     double py,
                                     double pz,
                                     int exclude_cond = -1,
                                     double initial_best = 1e300) const noexcept;

  // 轴对齐窗口相交查询：O(log N + K)，遍历所有与 region 相交（含边界接触）的几何块
  template <typename Visitor>
  void query_aabb(const Box3D& region, Visitor&& visitor) const {
    if (_nodes.empty()) {
      return;
    }
    int stack[64];
    int sp = 0;
    stack[sp++] = 0;

    while (sp > 0) {
      const int u = stack[--sp];
      const BvhNode3D& node = _nodes[static_cast<std::size_t>(u)];
      if (!boxes_overlap_3d(node.bbox, region)) {
        continue;
      }
      if (node.count > 0) {
        const int end = node.right_or_first + node.count;
        for (int i = node.right_or_first; i < end; ++i) {
          const IndexedBox3D& item = _items[static_cast<std::size_t>(i)];
          if (boxes_overlap_3d(item.box, region)) {
            visitor(item);
          }
        }
      } else {
        stack[sp++] = node.right_or_first;
        stack[sp++] = u + 1;
      }
    }
  }

 private:
  int build_recursive(int begin, int end, int leaf_max_items);

  std::vector<IndexedBox3D> _items;
  std::vector<BvhNode3D> _nodes;
};

}  // namespace sfs::internal
