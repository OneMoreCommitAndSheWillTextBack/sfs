# SFS 开发者文档（Developer Guide）

本文档面向参与 `sfs` 核心库维护、算法优化、新物理特性扩展以及底层数据结构调优的研发人员，详细阐述源码目录拓扑、各模块核心类与函数职责、编码规范以及架构设计红线。

---

## 1. 文件结构与模块核心函数全景

`sfs` 采用**公开接口头文件（`include/sfs/`）与私有内核实现（`src/sfs/`）严格物理隔离**的目录布局：

```mermaid
flowchart TD
    subgraph PublicAPI["公开接口层 (include/sfs/) — 零三方库头文件泄漏"]
        SFS["sfs.hpp (统一聚合头)"]
        CORE_H["core/\nTypes / Status / Boundary / Scene\nSceneBuilder / Config / Result / ISolver"]
        FDM_H["fdm/\nFDMConfig / FDM2DSolver / FDM3DSolver"]
        FRW_H["frw/\nFRWConfig / CompiledScene3D\nFRW2DSolver / FRW3DSolver"]
    end

    subgraph PrivateImpl["私有实现层 (src/sfs/) — 内部算法与三方后端封装"]
        CORE_CPP["core/\nStatus.cpp / Config.cpp\nScene.cpp / SceneBuilder.cpp"]
        FDM_CPP["fdm/\nTensorGrid / LinearSolver3D\nFDM2DSolver.cpp / FDM3DSolver.cpp"]
        FRW_CPP["frw/\nRng / SpatialIndex / GreenTable\nLayeredGreenTable / GaussianSurface\nCompiledScene3D.cpp / FRW*Solver.cpp"]
        INTERNAL["internal/\nFlatBvh3D (切段扁平 BVH)\nOctreeCand3D (各向异性四/八叉树)"]
        DEPS["PRIVATE 外部后端\nEigen3 / OpenMP / HYPRE + MPI"]
    end

    SFS --> CORE_H & FDM_H & FRW_H
    CORE_H --> CORE_CPP
    FDM_H --> FDM_CPP
    FRW_H --> FRW_CPP
    FRW_CPP --> INTERNAL
    FDM_CPP --> DEPS
    FRW_CPP --> DEPS
```

### 1.1 目录树总览

```text
solver/
├── CMakeLists.txt                          # 核心库构建脚本 (-fPIC, PRIVATE 封装 HYPRE/MPI, CTest 入口)
├── include/sfs/
│   ├── sfs.hpp                             # 对外唯一聚合入口头文件
│   ├── core/
│   │   ├── Types.hpp                       # 基础几何原语与工程常数 EPS0
│   │   ├── Status.hpp                      # ErrorCode、Status 与强类型异常体系
│   │   ├── Boundary.hpp                    # BoundaryMode 与 2D/3D 求解域物理边界规范
│   │   ├── Scene.hpp                       # SceneFeature 位掩码与 Scene2D / Scene3D 物理 IR
│   │   ├── SceneBuilder.hpp                # 单位归一化、多边形/梯形剖分与几何消毒构建器
│   │   ├── Config.hpp                      # ParamValue / ParamTable、ExecutionConfig 与 ConfigBuilder
│   │   ├── Result.hpp                      # SolveResult、CouplingSink、TagCoupling 与 SolveStats
│   │   └── ISolver.hpp                     # ISolver2D / ISolver3D 抽象接口与能力协商门禁
│   ├── fdm/
│   │   ├── FDMConfig.hpp                   # GridConfig、LinearSolver3D、FDM2DConfig、FDM3DConfig
│   │   ├── FDM2DSolver.hpp                 # 2D 非均匀张量网格有限差分求解器声明
│   │   └── FDM3DSolver.hpp                 # 3D 非均匀张量网格有限差分求解器声明
│   └── frw/
│       ├── FRWConfig.hpp                   # 预编译配置 FRWCompileConfig 与逐网配置 FRWSolveConfig
│       ├── CompiledScene3D.hpp             # 只读预编译三维场景句柄与纯内存平坦快照 v2
│       ├── FRW2DSolver.hpp                 # 2D Walk-on-Circles 悬浮随机行走求解器声明
│       └── FRW3DSolver.hpp                 # 3D Walk-on-Cubes 悬浮随机行走求解器声明
├── src/sfs/
│   ├── core/
│   │   ├── Status.cpp                      # 错误码名称映射与 throw_status_error 分发实现
│   │   ├── Config.cpp                      # 静态字段描述符表、类型安全转换、拼写提示与事务提交
│   │   ├── Scene.cpp                       # 场景不变量校验 check() 与 SceneFeature 自动扫描
│   │   └── SceneBuilder.cpp                # 扫描线多边形剖分、梯形等面积切片、拐角消重与层合并
│   ├── internal/
│   │   ├── FlatBvh3D.hpp / .cpp            # 超长走线虚拟切段 + 扁平前序 AABB-BVH 与 L_inf 分支限界
│   │   └── OctreeCand3D.hpp / .cpp         # 各向异性自适应 4/8 叉树 + 距离上界剪枝 CSR 候选表
│   ├── fdm/
│   │   ├── TensorGrid.hpp / .cpp           # 1D 锚点去重、双侧对称等比拉伸切分与层介电常数检索
│   │   ├── LinearSolver3D.hpp / .cpp       # FlatCSRSystem 与 HYPRE AMG-PCG / Eigen ICCG / LDLT 封装
│   │   ├── FDM2DSolver.cpp                 # 2D 四象限控制体五点格式组装与对偶半步高斯面通量提取
│   │   └── FDM3DSolver.cpp                 # 3D 八卦限控制体七点格式、全开放单极子 Robin 边界与通量提取
│   └── frw/
│       ├── Rng.hpp                         # SplitMix64 + Xoshiro256** 无锁确定性流式随机数引擎
│       ├── SpatialIndex.hpp / .cpp         # 3D 最大空心立方体查询与一维二分多层介质缩格对齐
│       ├── GreenTable.hpp / .cpp           # 3D 均匀立方体傅里叶解析 GFT 表与首跳法向梯度 IS 表
│       ├── LayeredGreenTable.hpp / .cpp    # 双层异质立方体伴随 FDM 格林表与进程级线程安全比值缓存
│       ├── GaussianSurface.hpp / .cpp      # 主导体局部邻域中距膨胀、多块表面裁剪与 VGSS 拒绝采样
│       ├── CompiledScene3DImpl.hpp         # CompiledScene3D::Impl 私有成员定义
│       ├── CompiledScene3D.cpp             # 单点校验编译、快照导出与拓扑不变量校验恢复
│       ├── FRW2DSolver.cpp                 # 2D 圆盘泊松核与首跳余弦采样内核
│       └── FRW3DSolver.cpp                 # 3D 并行游走内核、对偶方差缩减、联合收敛监控与稀疏记账
├── tests/                                  # 单元测试与物理对拍基准 (test_config_and_boundary / benchmark_*)
└── apps/                                   # 外围独立应用 (internal-chcker 规模压测 / captab_builder)
```

---

### 1.2 核心模块（`core/`）文件与关键函数说明

- **`Types.hpp`**
  - 定义工程真空介电常数 `EPS0 = 8.854e-3`（$\text{fF}/\mu\text{m}$）与紧凑 POD 原语：`Point2D`、`ElevationBand`、`Box2D`、`Box3D`、`DielectricLayer`、`DielectricBox2D`、`DielectricBox3D`。
  - `Box2D`（36 字节对齐后 40 字节）与 `Box3D`（56 字节）仅保留边界坐标与 `int tag`，不携带任何虚表或冷门物理属性。

- **`Status.hpp` / `Status.cpp`**
  - `error_code_name(ErrorCode)`：返回枚举可读字符串。
  - `throw_status_error(const Status&)`：将错误 `Status` 按语义分类抛出 `InvalidArgumentError`、`OutOfRangeError`、`LogicStateError` 或 `RuntimeSolverError`。
  - `ensure_ok(const Status&)`：内联快速断言，非 `ok()` 时转调 `throw_status_error`。

- **`Boundary.hpp`**
  - 定义 `BoundaryMode`（`Open`、`Grounded`、`Neumann`、`Periodic`）以及 `DomainBoundary2D`、`DomainBoundary3D` 及其语义化静态工厂（`chip_default`、`open_space`、`wire_slice_x`、`wire_slice_y`、`all_grounded`、`all_neumann`）。

- **`Scene.hpp` / `Scene.cpp`**
  - `Scene2D::used_features()` / `Scene3D::used_features()`：扫描当前场景是否含多层不同 `er` 介质、非空 `floating_conductors`、非空 `dielectric_regions`、侧/顶面 `Grounded`、`Neumann`、`Periodic` 或 `explicit_domain`，生成 `SceneFeatureFlags` 位掩码。
  - `Scene2D::check()` / `Scene3D::check()`：无异常校验导体非空、包围盒坐标有限且正体积、介质层正厚度与正介电常数、周期边界成对性，以及非 `Open` 封闭边界是否完整包络所有导体。

- **`SceneBuilder.hpp` / `SceneBuilder.cpp`**
  - `decompose_rectilinear_polygon_2d(vertices, tag)`：校验正交多边形无退化/无自交后，利用 $X/Y$ 坐标离散网格 + 奇偶射线法精确剖分为无重叠水平条带合并矩形集。
  - `SceneBuilder2D::add_trapezoid_box(...)` / `SceneBuilder3D::add_trapezoid_segment(...)`：根据工艺侧壁倾角 `side_tangent` 将梯形沟槽沿高度 $Z$ 切分为 `num_slices` 层中点宽度相等的矩形阶梯，严格保持导体总截面积守恒。
  - `SceneBuilder3D::add_manhattan_path(...)`：在正交折线拐角处对前驱与后继线段端头做精确几何退让裁剪，彻底消除拐角正方形双重覆盖。
  - `sanitize_scene(Scene&)`：在 `build()` 出口自动剔除尺寸退化的微尘几何块，并将按 $Z$ 排序后高度紧邻且介电常数相同的 `DielectricLayer` 自动合并（减少 FDM 冗余网格锚点与 FRW 伪介质界面）。

- **`Config.hpp` / `Config.cpp`**
  - `ParamValue`：基于 `std::variant<bool, int64_t, uint64_t, double, std::string>`，借助 C++20 `std::same_as<bool>`、`std::signed_integral` 等 `concepts` 精确重载构造函数；`try_as_*` 系列函数实现零异常范围检查与“整型安全拓宽为 `double`”。
  - `FieldDescriptor<Cfg>` 与 `apply_with_descriptors(...)`：在 `Config.cpp` 匿名命名空间内为四种 Config 定义编译期静态描述符表（`kFDM2DFields`、`kFDM3DFields`、`kFRWCompileFields`、`kFRWSolveFields`）。`apply` 执行严格**三阶段事务提交**：
    1. 在副本 `working` 上优先识别并加载 `"preset"`；
    2. 遍历其余键值，若遇未知键名则计算 Levenshtein 编辑距离生成 `did you mean '...'?` 提示并立即返回错误；
    3. 调用 `working.check()` 校验所有单字段与跨字段不变量，全部通过才覆写 `*this`，确保失败时原对象零污染。
  - `ExecutionConfig::resolve_threads()`：`num_threads == 1` 返回 `1`；`num_threads == 0` 查询 `omp_get_max_threads()`；`> 1` 返回显式指定值。

- **`Result.hpp` & `ISolver.hpp`**
  - `SolveResult` 同时存储原始 Maxwell 电容行 `capacitances` 与电路转换视图函数（`total_self_capacitance`、`ground_capacitance`、`coupling_capacitance`）。
  - `ISolver2D::check_support` / `ISolver3D::check_support`：先执行 `scene.check()`，再用按位与 `scene.used_features() & ~supported_features()` 在常数时间内拦截未支持物理特性。

---

### 1.3 有限差分模块（`fdm/`）文件与关键函数说明

- **`TensorGrid.hpp` / `TensorGrid.cpp`**
  - `deduplicate_anchors(anchors, eps)`：对所有导体边界、介质层界面与外边界坐标排序并在 `coord_eps` 容差内去重，保证所有物理硬边界严格落在网格线上。
  - `subdivide_interval(a, b, h_min, stretch_ratio, h_max, out)`：从区间 `[a, b]` 左右两端同时以 `h_min` 起步按 `stretch_ratio` 对称向中心等比放大（上限 `h_max`），并在中心汇合区做均匀平滑插值，消除相邻步长突变伪影。
  - `lookup_eps_at_z(layers, z_mid, background_er)`：查询网格单元中点高度处的绝对介电常数 $\varepsilon_0 \varepsilon_r$。

- **`FDM2DSolver.cpp` & `FDM3DSolver.cpp`**
  - **外边界锚点与裁剪**：仅在对应方向为 `BoundaryMode::Open` 时向外推开 `open_padding_xy` / `open_padding_z`；当对应方向为 `Grounded` 或 `Neumann` 时网格严格贴合 `explicit_domain` 或场景包络盒。
  - **节点分类**：落在第 `k` 号信号导体内的网格顶点固定电势 `fixed_volt = (k == master_id ? 1.0 : 0.0)`；落在 `Grounded` 外墙或 `ground_shields` 内的顶点固定 `0.0`；其余顶点（含 `Neumann` 与 `Open` 外墙上的自由顶点）分配未知自由度 `dof_id`。
  - **控制体积分电导组装**：以每个未知网格顶点为中心构造半步对偶 Voronoi 控制体（2D 四象限、3D 八卦限），自然满足跨异质介质界面的法向电位移连续性 $\llbracket \varepsilon \partial_n \phi \rrbracket = 0$ 与 `Neumann` 边壁零法向通量条件。
  - **三维全开放自由空间辐射边界（`calc_open_robin_G`）**：当 `DomainBoundary3D` 六个外表面均无 `Grounded` 接地墙时，纯齐次 Neumann 截断会导致总通量守恒为零（$C_{\text{gnd}} \equiv 0$）；此时 `FDM3DSolver` 自动在 `Open` 远场外墙自由度对角线上附加单极子渐近辐射电导 $G_\infty = (\varepsilon A)_{\text{face}} \frac{\max(0, (\mathbf{r}-\mathbf{r}_c)\cdot\hat{\mathbf{n}})}{\|\mathbf{r}-\mathbf{r}_c\|^2}$，精确恢复无穷远 $\phi(\infty)=0$ 参考电位。
  - **对偶高斯面通量提取**：遍历每个信号导体顶点与其非同导体邻接顶点之间的连线电导 $G_{pq}(\phi_p - \phi_q)$ 求和，直接得到满足互易对称性 $C_{ij}=C_{ji}$ 的一整行电容。

- **`LinearSolver3D.hpp` / `LinearSolver3D.cpp`**
  - `FlatCSRSystem`：以一次预分配的扁平行压缩数组承载七点对称正定矩阵，避免动态链表内存碎片。
  - `solve_spd_system_3d(sys, cfg, out_u)`：封装 `HYPRE BoomerAMG + PCG`（大规模三维异质网格线性复杂度首选）、`Eigen::IncompleteCholesky + ConjugateGradient`（内置分解失败自动回退对角预条件 CG 并置位 `kFallbackPreconditioner`）以及 `Eigen::SimplicialLDLT` 直接法，并将迭代步数与残差封装进 `LinearSolveReport3D`。

---

### 1.4 内部空间加速模块（`internal/`）与随机行走模块（`frw/`）说明

- **`FlatBvh3D.hpp` / `FlatBvh3D.cpp`**
  - **超长金属条自动虚拟切段（Chopping）**：`build()` 自动检测长宽比悬殊的跨芯片电源条或总线长走线，沿最长轴虚拟切分为近似均衡的子段（保留原始 `cond_id`、`orig_idx` 与 `tag`），消除细长包围盒大面积重叠导致的 BVH 退化。
  - `query_nearest_linf(px, py, pz, exclude_cond, initial_best)`：使用固定大小栈数组 `int stack[64]` 进行无递归先近后远分支限界搜索，返回精确有符号切比雪夫（$L_\infty$）最近距离与命中导体信息。

- **`OctreeCand3D.hpp` / `OctreeCand3D.cpp`**
  - **各向异性 4 叉 / 8 叉自适应树**：针对芯片互连“水平跨度数百微米、垂直介质总厚仅数微米”的扁平几何特征，当节点 $Z$ 跨度 $\le 0.45 \max(\Delta X, \Delta Y)$ 时仅在 $XY$ 平面做 4 叉分裂（`cand_count = -2`），进入近等轴局部尺度后再切换为 8 叉立体分裂（`cand_count = -1`）。
  - **极小极大距离上界剪枝**：构建叶节点候选表时，计算整个叶节点包络盒内任意点到最近导体（或底面 $0\text{V}$ 硅衬底）的距离全局上界 $U_{\text{cell}}$，将距离叶节点超过 $U_{\text{cell}}$ 的所有远方导体彻底剪除，使十万块级芯片版图每叶平均候选块稳定在 ~10 个以内，`lookup_candidates()` 无回溯 $O(1)$ 直达连续 `std::span<const int>`。

- **`SpatialIndex.hpp` / `SpatialIndex.cpp`**
  - `query_max_empty_cube(p, exclude_cond)`：常规游走步优先走 `OctreeCand3D::lookup_candidates` $O(1)$ 线性扫描；仅在需要排除主导体自身（首跳前）或跳出八叉树高空包络盒时自动无缝回退至 `FlatBvh3D::query_nearest_linf`。
  - `query_transition_cube(p, diel_z_slots, exclude_cond)`：先获取真实几何障碍物最大立方体 `raw_obstacle`，再在排序后的真实异质介质界面表 `_interfaces` 上二分检索最近两道水平界面 $d_1, d_2$，通过**缩格对齐（Cube Shrinking）**使调整后的半边长 `base.half_side` 将唯一穿过立方体的介质分界面精确对齐到预计算高度卡槽 $k / N_z$（同时完整保留 `raw_obstacle` 供 `FRW3DSolver` 做无偏边界吸收判定，防止界面紧贴导体表面时缩格掩盖吸收）。

- **`GreenTable.*` & `LayeredGreenTable.*`**
  - `UnitCubeGreenTable`：利用三重正弦傅里叶级数解析预计算均匀单位立方体表面 $6 N_p^2$ 个面元的转移概率（GFT）与局部 $+Z$ 法向梯度权重（IS-WVT），通过正交坐标旋转服务全部 6 个高斯面法向。
  - `TwoLayerCubeTable` & `LayeredGreenTableSet`：对跨单道水平介质界面的单位立方体，建立内部小网格 FDM 矩阵并通过**伴随格林函数互易技巧**（仅求解极少数源点列而非对 $6 N_p^2$ 个面元逐一求解）快速生成表面转移概率与垂直（$Z$）/水平（$X/Y$）两套首跳梯度采样表；内置由 `std::mutex` 保护的进程级缓存池，按无量纲介电比 $\rho = \varepsilon_{\text{above}} / \varepsilon_{\text{below}}$ 跨场景零重复复用。

- **`GaussianSurface.hpp` / `GaussianSurface.cpp`**
  - `GaussianSurface3D`：通过 `SpatialIndex3D::query_aabb` 仅检索主导体局部邻域障碍物完成 $O(\log N)$ 中距膨胀（将建面复杂度从全片 $O(N_{\text{chip}})$ 降至微秒级），按穿过膨胀盒的介质界面切分面片，并对多子块相连导体的相邻膨胀盒执行二维矩形布尔减法（`subtract_rect_2d`）与虚拟高斯面拒绝采样（VGSS）。

- **`CompiledScene3D.*` & `FRW3DSolver.cpp`**
  - `CompiledScene3D`：通过 `std::shared_ptr<const Impl>` 实现 Pimpl 隔离，在 `set_scene` 入口集中完成全部几何/能力校验与索引、格林表构建；支持 `CompiledSceneSnapshot3D`（`kVersion = 2`）平坦快照导出与严格拓扑校验恢复。
  - `FRW3DSolver`：按 `batch_size` 分批运行无锁并行马尔可夫链，每条采样组 `walk_id` 独立初始化 `Rng(seed, walk_id)`，在同一高斯面起点发射正负对偶首跳（`use_antithetic`）削减零均值梯度方差，在线更新自电容与显著耦合邻居相对标准误，并在多网稀疏场景（$N \ge 256$）下使用线程私有紧凑缓冲归并，避免百万长数组清零开销。

---

## 2. 代码规范（Coding Standards）

### 2.1 语言与编译器基线
- 统一采用 **C++20** 标准（合理使用 `concepts`、`std::span`、`constexpr`、`std::variant`，禁止使用非标准编译器私有语法扩展）。
- 新增与修改代码必须在 `-Wall -Wextra` 下**零编译警告**，并通过 AddressSanitizer + UndefinedBehaviorSanitizer（`-fsanitize=address,undefined`）检测。

### 2.2 头文件隔离与命名空间规范
- **公开头文件零三方依赖铁律**：`include/sfs/` 下的所有 `.hpp` 文件**严禁直接或间接 `#include`** `<Eigen/...>`、`HYPRE*.h`、`mpi.h`、`omp.h` 或任何 `src/sfs/` 下的私有头文件。所有依赖三方类型或重型内部索引的类必须放在 `.cpp` 中或使用 Pimpl 模式（参见 `CompiledScene3D`）。
- **四级命名空间划分**：
  - `sfs`：跨求解器通用的物理建模、边界、状态、配置与结果类型；
  - `sfs::fdm`：有限差分求解器及其专属配置；
  - `sfs::frw`：悬浮随机行走求解器、预编译场景及其专属配置；
  - `sfs::internal`：仅供库内复用的底层高性能数据结构（绝不暴露到 `include/sfs/`）。

### 2.3 命名与代码风格约定
- **类型 / 结构体 / 类 / 枚举名**：`PascalCase`（如 `DomainBoundary3D`、`TransitionCubeQuery`、`CouplingSink`）。
- **函数名 / 方法名 / 局部变量 / 公开配置字段**：`snake_case`（如 `query_transition_cube`、`target_rel_error`、`check_support`）。
- **类私有数据成员**：前导单下划线 `_snake_case`（如 `_solve_config`、`_spatial_idx`）。
- **位掩码与编译期常量**：命名空间内使用 `kPascalCase`（如 `SceneFeature::kMultiLayerDiel`、`SolveWarning::kMaxWalksReached`）。

### 2.4 并发安全与数值确定性准则
- **禁止可变全局状态**：严禁使用非线程安全的全局/静态可变变量。若确需进程级只读数据缓存（如 `LayeredGreenTable.cpp` 中的格林表缓存池），必须使用互斥锁保护且保证返回对象的不可变性（`const`）。
- **线程数无关确定性（Thread-Count Determinism）**：在蒙特卡洛并行循环中，严禁使用 `omp_get_thread_num()` 作为随机数种子或依赖线程调度顺序累加影响采样路径！随机数流必须严格由逻辑样本编号派生：`Rng rng(cfg.seed, walk_id)`，保证 `num_threads = 1` 与 `num_threads = 16` 提取结果在双精度浮点容差内完全一致。
- **严守 `ExecutionConfig` 线程上限**：所有 OpenMP 并行区必须显式带上 `num_threads(cfg.exec.resolve_threads())`（或在 HYPRE/Eigen 调用中遵从局部线程控制），绝不允许在默认 `num_threads == 1` 时私自拉起整机线程抢占宿主资源。

### 2.5 资源管理与错误处理规范
- 底层 C 接口资源（如 `HYPRE_IJMatrix`、`HYPRE_ParVector`、`HYPRE_Solver`）必须使用局部 RAII 守卫结构体管理生命周期，确保任何早退分支均零内存泄漏。
- 库内所有校验逻辑优先实现为 `Status check(...) const noexcept`；公开抛异常入口统一通过 `ensure_ok(check())` 或 `throw_status_error(...)` 转换，**严禁在库代码中直接裸抛未绑定 `ErrorCode` 的 `std::runtime_error` 或 `std::invalid_argument`**。

---

## 3. 核心设计要求与扩展开发守则

### 3.1 四条架构设计红线

1. **零开销抽象原则（Zero-Overhead Abstraction）**
   - **空间上**：高频遍历的核心几何图元 `Box2D` / `Box3D` 必须保持极致紧凑。任何可选高级物理特性（悬浮金属、局部共形介质块等）一律通过 `Scene` 顶层的**分离式 SoA `std::vector` 扩展池**挂载——未启用时为空 `vector`，不膨胀每一个 `Box` 的缓存行。
   - **时间上**：`ParamTable` 动态键值解析只允许发生在配置加载期或单次 `solve` 入口一次；进入矩阵组装或数百万步随机游走热循环后，内核只允许直接访问强类型 `Config` 结构体的原生字段，**热循环内零字符串比较、零哈希表查找、零虚函数分发**。

2. **物理诚实性与能力门禁（Zero Silent Physics Loss）**
   - `Scene` 负责无损表达物理边值问题真值，求解器必须通过 `supported_features()` 诚实声明自己能解哪些物理条件。
   - **严禁为了“不报错”而静默丢弃 `Scene` 中的物理属性**（例如：若某求解器尚未支持 `dielectric_regions` 或 `Neumann` 边壁，绝不允许无视该字段继续按均匀层或开放边界求解，必须由 `check_support()` 返回 `ErrorCode::UnsupportedFeature`）。

3. **配置更新的强事务原子性（Transactional Config Mutation）**
   - 对任意 `Config` 调用 `apply(ParamTable)` 或 `set_config(ParamTable)` 时，若表格中第 $k$ 个键拼写错误、类型错误或破坏了跨字段约束（如 `h_max < h_min`），目标 `Config` 对象必须完整保留调用前的旧有效状态，绝不允许处于“改了一半”的损坏态。

4. **核心库零文件 I/O 绑定（Pure In-Memory Boundary）**
   - `libsfs.a` 核心库只处理纯内存数据结构（`Scene*`、`SolveResult`、`CompiledSceneSnapshot3D`），不耦合任何特定 EDA 厂商工艺文件（如 `.itf`、`.ict`、`.lef`、`.def`、`.spef`）的磁盘读写或词法解析器；格式转换器一律放置在 `apps/` 或下游宿主工程（如 `iRCX`）的适配层中。

---

### 3.2 标准扩展开发清单（Playbook）

#### 场景一：如何向某个求解器新增一个配置参数？
只需 3 步，即可自动获得 `ParamTable` 解析、预设联动、近似拼写纠错建议、事务回滚与 `to_table()` 导出能力：
1. 在对应的强类型结构体（`FDM2DConfig` / `FDM3DConfig` / `FRWCompileConfig` / `FRWSolveConfig`）中添加带合理默认值的原生字段；
2. 在该结构体的 `check() const noexcept`（位于 `src/sfs/core/Config.cpp`）中补齐该字段的合法取值区间与跨字段约束检查；
3. 在 `src/sfs/core/Config.cpp` 对应的静态描述符数组 `k*Fields[]` 中追加一行 `FieldDescriptor`（指定 `key`、可选兼容 `alias`、`set_fn` 与 `get_fn`），如有必要同步调整 `from_preset()`。

#### 场景二：如何为某个求解器正式实现一项预留高级物理特性（例如支持 `kFloatingConductor`）？
1. 确认 `Scene2D::used_features()` / `Scene3D::used_features()` 已正确检测该特性并置位 `SceneFeature::kFloatingConductor`（且 `Scene::check()` 已校验其几何合法性）；
2. 在目标求解器（如 `FDM2DSolver` / `FDM3DSolver`）中实现对应的物理方程（如悬浮等势体净电荷约束方程），并将 `SceneFeature::kFloatingConductor` 按位或（`|`）加入该求解器的 `kSupportedFeatures` 常量；
3. 在 `tests/test_config_and_boundary.cpp` 中同时补充：(a) 已支持求解器的物理守恒/解析对拍单测；(b) 未支持求解器仍准确返回 `ErrorCode::UnsupportedFeature` 的门禁单测。

### 3.3 提交前必过验证门禁

每次改动核心代码后，合并前必须通过以下四项检查：

```bash
# 1. Release 构建与全量 CTest 快速回归套件
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure

# 2. 完整 FDM / FRW 八大闯关里程碑与 10 万 Box3D 芯片级规模压测
./build/benchmark_fdm
./build/benchmark_frw
./build/internal_checker

# 3. AddressSanitizer + UndefinedBehaviorSanitizer 内存与未定义行为消毒审计
cmake -S . -B build_asan -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS="-O1 -g -Wall -Wextra -fsanitize=address,undefined -fno-omit-frame-pointer"
cmake --build build_asan --target test_config_and_boundary -j
./build_asan/test_config_and_boundary

# 4. 独立嵌入式静态库零耦合编译验证（模拟下游 iRCX 集成场景）
cmake -S . -B build_embedded -DCMAKE_BUILD_TYPE=Release \
  -DSFS_BUILD_TESTS=OFF -DSFS_BUILD_APPS=OFF
cmake --build build_embedded -j
```
