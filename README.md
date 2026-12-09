# SFS — Static & Stochastic Field Solver

`sfs` 是一个面向集成电路互连寄生参数提取（RC Extraction）的独立 C++20 二维/三维静电场求解器核心库，统一提供**确定性有限差分法（FDM）**与**无网格悬浮随机行走法（FRW）**两套求解引擎，支持直接作为静态/位置无关库嵌入 `iRCX` 等开源或工业级 EDA 工具。

## 快速构建与测试

依赖：CMake ($\ge 3.18$)、C++20 编译器、`Eigen3`、`OpenMP`（可选：`HYPRE` + `MPI`）。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

## 文档导航

根据你的角色选择对应文档：

- **[使用者指南 (`doc/user.md`)](doc/user.md)**：面向库调用者与宿主 EDA 工具集成工程师，介绍核心 API 编排流程、双轨制错误处理与表格化配置用法示例，并附全量错误码与配置键值参考手册。
- **[开发者文档 (`doc/developer.md`)](doc/developer.md)**：面向库维护与扩展研发人员，梳理仓库目录拓扑与各文件核心类/函数职责、C++20 代码与隔离规范，以及零开销抽象等架构设计要求。
- **[学习者导读 (`doc/learner.md`)](doc/learner.md)**：面向具备大一初等微积分基础的学习者，从直观物理图像推导出多导体静电场、FDM 与 FRW 数学原理，并讲解公式在源码中的工程实现。
