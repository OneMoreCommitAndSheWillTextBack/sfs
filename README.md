# SFS — Static & Stochastic Field Solver Library

`sfs` 是一个面向集成电路互连寄生电容提取的现代 C++20 静电场求解核心库，统一涵盖**有限差分法（FDM）**与**悬浮随机行走法（FRW）**两大架构。

## 目录结构

```text
include/sfs/
├── sfs.hpp                 # 统一聚合头文件
├── core/                   # 公共几何场景建模 (Scene2D/Scene3D)、求解结果 (SolveResult) 与抽象接口
├── fdm/                    # 2D / 3D 非均匀张量积网格有限差分求解器 (sfs::fdm)
└── frw/                    # 2D / 3D 悬浮随机行走蒙特卡洛求解器 (sfs::frw)

src/sfs/
├── core/                   # 场景合法性校验与几何拼装构建器实现
├── internal/               # 内部高性能空间数据结构 (扁平静态 BVH 与自适应四叉/八叉树候选表)
├── fdm/                    # 张量积网格切分、控制体积分格式组装及稀疏线性求解器 (Eigen / HYPRE)
└── frw/                    # 预编译场景生命周期、高斯面采样、空间索引、双层格林表与随机游走引擎
```

## 构建方式

依赖项：CMake ($\ge 3.18$)、支持 C++20 的编译器、`Eigen3`、`OpenMP`（可选：`MPI` + `HYPRE` 多重网格加速）。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## 快速调用示例

```cpp
#include <sfs/sfs.hpp>

sfs::Scene2D scene;
scene.dielectric_layers = {{0.0, 0.5, 3.9}, {0.5, 2.0, 2.8}};
scene.conductors = {
    sfs::Conductor2D(-0.05, 0.5, 0.05, 0.7, "master"),
    sfs::Conductor2D(0.15, 0.5, 0.25, 0.7, "neighbor"),
};

sfs::fdm::FDM2DSolver solver;
sfs::SolveResult res = solver.solve(scene, /*master_id=*/0);
```
