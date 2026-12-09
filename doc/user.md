# SFS 使用者指南（User Guide）

本文档面向将 `sfs`（Static & Stochastic Field Solver）集成至寄生参数提取工具（如 `iRCX`）或直接调用 `sfs` 进行二维/三维静电场电容提取的工程人员。

---

## 0. 快速接入与物理单位约定

### CMake 嵌入方式

`sfs` 默认开启位置无关代码（`-fPIC`），并将内部加速依赖（如 `HYPRE`、`MPI`）以 `PRIVATE` 方式完全隔离，不会污染宿主工程的宏定义或头文件搜索路径。在宿主工程 `CMakeLists.txt` 中直接引入即可：

```cmake
set(SFS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(SFS_BUILD_APPS  OFF CACHE BOOL "" FORCE)
add_subdirectory(external/sfs)

target_link_libraries(your_rcx_target PRIVATE sfs)
```

在 C++20 源码中仅需包含统一聚合头文件：

```cpp
#include <sfs/sfs.hpp>
```

### 物理单位制约定

`sfs` 内部统一采用集成电路工程单位制（可通过 `SceneBuilder2D` / `SceneBuilder3D` 的 `unit_to_um` 参数在入口处将 DBU 或纳米自动归一化）：

| 物理量 | 单位 | 说明 |
| :--- | :--- | :--- |
| 几何长度 / 坐标 | $\mu\text{m}$（微米） | 真空介电常数 `sfs::EPS0 = 8.854e-3` $\text{fF}/\mu\text{m}$ |
| 相对介电常数 `er` | 无量纲 | 真空/空气为 `1.0`，二氧化硅约为 `3.9` |
| 2D 提取电容 | $\text{fF}/\mu\text{m}$ | 单位轴向长度分布电容 |
| 3D 提取电容 | $\text{fF}$（飞法） | 三维总集中电容（$1\text{ fF} = 10^{-15}\text{ F}$） |

---

## 1. 核心 API 与编排流程

`sfs` 将**物理边值问题建模（`Scene`）**、**场景预编译（`CompiledScene3D`）**与**数值求解策略（`Config` / `ISolver`）**严格解耦。标准编排流水线如下：

```mermaid
flowchart LR
    A["工艺与版图几何"] --> B["SceneBuilder2D / 3D\n单位归一化与几何消毒"]
    B --> C["Scene2D / Scene3D\n含 DomainBoundary 物理边界"]
    C --> D{"能力预检\ncheck_support()"}
    D -- "2D 截面 / 局部窗口" --> E["FDM2DSolver / FDM3DSolver\n或 FRW2DSolver::solve()"]
    D -- "3D 全芯片批量提取" --> F["CompiledScene3D\n一次构建只读索引与格林表"]
    F --> G["FRW3DSolver::solve()\n多线程并发逐网提取 / 单网临时覆写"]
    E --> H["SolveResult\n电容矩阵行 + CouplingSink + SolveStats"]
    G --> H
```

### 1.1 第一步：构建物理场景（`SceneBuilder` 与 `Scene`）

一个完备的静电场问题由 `sfs::Scene2D` 或 `sfs::Scene3D` 表达，包含五类核心物理要素：

1. **`conductors`（信号端口导体）**：参与电容矩阵计算的独立等势电极列表，下标 `0 .. N-1` 与输出向量 `SolveResult::capacitances` 一一对应。每个导体可由多个相连长方体子块（`Box2D` / `Box3D`）组成；每个子块均可携带整数标签 `Box::tag`，用于提取同一条网络内部不同线段/通孔节点的分段寄生电容。
2. **`ground_shields`（0V 参考地屏蔽池）**：固定接 $0\text{V}$ 的金属块（如电源地网 `VSS/VDD` 屏蔽轨、金属填充地平面），吸收电场线但不占用信号电容矩阵列。
3. **`dielectric_layers` 与 `background_er`（背景层状介质）**：沿 $Z$ 轴自底向上堆叠的平面层状介质栈；超出层栈高度区间时采用 `background_er`（默认空气 `1.0`）。
4. **`boundary`（求解域外边界物理条件）**：由 `DomainBoundary2D`（四面：`xl, xr, zl, zr`）或 `DomainBoundary3D`（六面：`xl, xr, yl, yr, zl, zr`）定义，**物理边界归属 `Scene` 而非求解器 Config**：
   - `DomainBoundary*::chip_default()`（默认）：底面 `zl = Grounded`（$0\text{V}$ 硅衬底平面），其余方向 `Open`（无穷远开放空间）。
   - `DomainBoundary*::open_space()`：全方向 `Open`（无衬底自由空间）。
   - `DomainBoundary3D::wire_slice_x()` / `wire_slice_y()`：走线轴向两端设为 `Neumann`（$\partial\phi/\partial n = 0$ 绝热对称截断面），用于从 3D 中截取一段受控平行走线。
   - `DomainBoundary*::all_grounded(domain)` / `all_neumann(domain)`：配合可选 `explicit_domain` 指定封闭金属腔或对称单胞窗口。
5. **高级物理扩展池（按需填充，未启用时零内存与零性能开销）**：
   - `floating_conductors`：净电荷 $Q = 0$ 的悬浮等势金属（如 Dummy Metal Fill）。
   - `dielectric_regions`：带优先级 `priority` 的局部异质介质覆盖盒（如共形氮化硅层、线间气隙）。

> **推荐做法**：对接版图数据库（DEF/GDS/ITF）时，优先使用 `SceneBuilder2D` / `SceneBuilder3D`。构建器会自动完成外部长度单位转换（`unit_to_um`）、相邻同介电常数层合并（`stack_dielectric`）、曼哈顿折线拐角去重（`add_manhattan_path`）、铜大马士革沟槽梯形截面等面积分层剖分（`add_trapezoid_box` / `add_trapezoid_segment`）、L/T/U 型多边形无重叠矩形切分（`extrude_rectilinear_polygon`）及退化微块清洗。右值调用 `std::move(builder).build()` 可零拷贝移交 `Scene`。

### 1.2 第二步：合法性与求解器能力预检（`check` & `check_support`）

`sfs` 严守**“零静默失真”契约**：若 `Scene` 中启用了某求解器尚未支持的物理特性（例如在 3D FRW 中传入了 `Neumann` 截断面或悬浮导体），求解器绝不会静默忽略该物理条件算出错误电容，而是通过位掩码门禁显式拦截。

在宿主工具路由求解器时，可调用无异常 `check_support` 进行 $O(1)$ 预判：

```cpp
sfs::frw::FRW3DSolver frw_solver;
sfs::fdm::FDM3DSolver fdm_solver;

if (sfs::Status st = frw_solver.check_support(scene); st.ok()) {
  // 当前场景完全受 FRW3DSolver 支持
} else if (st.code == sfs::ErrorCode::UnsupportedFeature &&
           fdm_solver.check_support(scene).ok()) {
  // 自动回退至支持 Neumann / 封闭腔体边界的 FDM3DSolver
}
```

### 1.3 第三步：执行电容提取（单次直解 vs 全片预编译批量提取）

- **模式 A：单次直接求解（适用于 2D 特征化建表、3D 局部窗口与交叉验证）**
  - `sfs::fdm::FDM2DSolver::solve(const Scene2D& scene, int master_id = 0)`
  - `sfs::fdm::FDM3DSolver::solve(const Scene3D& scene, int master_id = 0)`
  - `sfs::frw::FRW2DSolver::solve(const Scene2D& scene, int master_id = 0)`
  - `sfs::frw::FRW3DSolver::solve(const Scene3D& scene, int master_id = 0)`

- **模式 B：全芯片预编译 + 逐网并发提取（`CompiledScene3D`，推荐用于大规模 3D 提取）**
  1. **一次编译**：构造 `sfs::frw::CompiledScene3D compiled(std::move(scene), compile_cfg)`。在此阶段一次性完成全局几何校验、超长走线虚拟切段、扁平静态 BVH 与自适应四叉/八叉树构建，以及多层异质介质伴随格林表预计算。
  2. **多线程共享逐网提取**：`CompiledScene3D` 内部持不可变只读状态，宿主工具可在外层线程池中安全共享同一个 `compiled` 实例，并发调用 `frw_solver.solve(compiled, master_id)`，单网 `setup` 开销降至微秒级。
  3. **按网弹性覆写配置**：无需修改 `solver` 成员状态，直接在单次调用上附带 `ParamTable` 即可线程安全地对关键时钟/敏感网单独提精：
     ```cpp
     sfs::SolveResult clk_res = frw_solver.solve(compiled, clk_net_id, {
         {"preset", "signoff"},
         {"halo_margin", 25.0},
         {"report_subnode_couplings", true},
     });
     ```
  4. **全矩阵提取与互易对称化**：对中小规模多端口网络，调用 `frw_solver.solve_all(compiled, /*symmetrize=*/true)` 可提取完整 $N \times N$ 矩阵，并按反方差最优权重自动对称化非对角互电容（$C_{ij} = C_{ji}$）。
  5. **纯内存快照持久化**：通过 `compiled.export_snapshot()` 与 `compiled.restore_snapshot(snap)` 可将预编译空间索引导出为无指针平坦数组结构 `CompiledSceneSnapshot3D`（当前 `kVersion = 2`），便于宿主工具自定义序列化落盘或进程间共享。

### 1.4 第四步：读取提取结果（`SolveResult`）

每次对主导体 `master_id`（设为 $1\text{V}$，其余导体与接地体为 $0\text{V}$）求解均返回 `sfs::SolveResult`：

- **Maxwell 电容矩阵行视图**：
  - `res.capacitances[j]`：Maxwell 电容矩阵元 $C_{m, j}$（主导体对角元 $C_{m,m} > 0$，邻居非对角元 $C_{m,j} \le 0$）。
  - `res.std_errors[j]`：$1\sigma$ 蒙特卡洛统计标准误（FDM 求解器恒为 `0.0`）。
- **电路等效正值网表视图**（直接服务 SPEF / SPICE 网表写出）：
  - `res.total_self_capacitance()`：主导体总自电容 $C_{\text{total}} = C_{m,m} > 0$。
  - `res.coupling_capacitance(j)`：主导体与信号网 `j`（$j \ne m$）之间的正值耦合电容 $C_{\text{couple}}(m, j) = -C_{m,j} \ge 0$。
  - `res.ground_capacitance()`：主导体对 $0\text{V}$ 参考地（衬底 + `ground_shields` + 远场）的总对地电容 $C_{\text{gnd}} = C_{m,m} + \sum_{j \ne m} C_{m,j} \ge 0$。
- **细粒度子节点耦合归属表（`res.tag_couplings`）**：
  当 `FRWSolveConfig::report_subnode_couplings = true` 时填充。每条 `TagCoupling` 记录主导体发出子块 `src_tag` 到吸收终点的电容分量，并通过枚举 `sink`（`CouplingSink`）精确区分四类物理终点——即使 `ground_shields` 未显式打标签（默认 `tag == 0`），也能通过 `sink == CouplingSink::GroundShield` 与底面硅衬底 `sink == CouplingSink::BoundaryGround` 严格区分。

---

## 2. 错误处理与配置系统使用方式

### 2.1 双轨制错误处理模型

考虑到嵌入式 EDA 工具在**外部脚本解析期**、**C++ 编码组装期**与**全片千万网批跑期**对错误的诉求截然不同，`sfs` 采用清晰的三层边界：

1. **无异常探针轨（`Status` 返回值，`noexcept`）**
   用于解析用户配置文件、GUI/TCL 参数输入或求解器能力路由：
   - 配置写入：`Status st = cfg.apply(table);`、`Status st = solver.apply_config(table);` 或 `ConfigBuilder::try_frw_solve(table, cfg);`
   - 合法性检查：`scene.check()`、`cfg.check()`、`solver.check_support(scene)`、`CompiledScene3D::check_scene_support(scene)`
   - 若失败，`st.ok()` 为 `false`，可通过 `st.code`（`sfs::ErrorCode`）做分支决策，通过 `st.message` 获取可读诊断（含未知键名的近似拼写提示，如 `did you mean 'h_min'?`），并且**原配置对象保持强事务回滚（不被半途污染）**。

2. **强类型异常轨（入口单点契约拦截）**
   在直接调用构造函数、`set_config(...)`、`set_scene(...)` 或 `solve(...)` 时，若传入非法几何、非法配置或越界下标，`sfs` 会在入口处抛出同时继承自标准库异常且携带 `error_code()` 的强类型异常（如 `sfs::InvalidArgumentError`、`sfs::OutOfRangeError`、`sfs::LogicStateError`、`sfs::RuntimeSolverError`）。

3. **运行期数值软状态轨（`SolveStats` 诊断标志，绝不中断批跑）**
   当输入合法，但在单网求解中遇到**蒙特卡洛游走达到 `max_walks` 仍未收敛到目标相对误差**、**单条路径超过 `max_hops_per_walk` 截断**或**3D 迭代线性求解器达到 `max_iters`** 时，`sfs` **绝不抛出异常中断宿主主进程**，而是正常返回当前最优电容估计，并通过 `res.stats` 汇报给宿主决策（如记录 Warning 日志或仅对该网补跑）：
   - `res.stats.converged`：是否在预算内达标；
   - `res.stats.achieved_error`：最终达到的相对残差（FDM）或 $1\sigma$ 相对标准误（FRW）；
   - `res.stats.warning_flags`：`sfs::SolveWarning` 位掩码（可用 `res.stats.has_warning(sfs::SolveWarning::kMaxWalksReached)` 查询）。

### 2.2 配置系统的三种使用姿势

`sfs` 提供四套职责正交的配置结构体：`fdm::FDM2DConfig`、`fdm::FDM3DConfig`、`frw::FRWCompileConfig`、`frw::FRWSolveConfig`。所有求解器的默认并行度均为 **`num_threads = 1`**（防止嵌入多线程宿主工具时发生 OpenMP 嵌套超售抢核；若需独立占满整机多核，显式传入 `{"num_threads", 0}` 或指定核数即可）。

#### 姿势一：`ParamTable` 表格字面量直传（最简明优雅）

所有求解器构造函数、`CompiledScene3D` 构造函数、`set_config` 与 `FRW3DSolver::solve` 均直接接受 `{{key, val}, ...}` 表格结构。支持通过 `"preset"` 键先加载 `"fast"` / `"balanced"` / `"signoff"` 预设档位，再按需覆写个别参数；同时支持整型字面量（如 `{"halo_margin", 15}`）安全无损拓宽为 `double`：

```cpp
sfs::fdm::FDM3DSolver fdm3d({
    {"preset", "balanced"},
    {"h_min", 0.02},
    {"open_padding_xy", 8},      // int 字面量自动安全拓宽为 double 8.0
    {"linear_solver", "auto"},   // 优先使用 HYPRE BoomerAMG+PCG，无 HYPRE 时自动用 Eigen ICCG
    {"num_threads", 4},
});
```

#### 姿势二：`ConfigBuilder` 统一总工厂（推荐对接宿主配置文件/命令行）

```cpp
sfs::ParamTable user_params = {
    {"preset", "fast"},
    {"target_rel_error", 0.01},
    {"target_coupling_rel_error", 0.03},
};

sfs::frw::FRWSolveConfig solve_cfg;
if (sfs::Status st = sfs::ConfigBuilder::try_frw_solve(user_params, solve_cfg); !st.ok()) {
  // 无异常捕获拼写错误或范围越界，向宿主日志输出错误码与修改建议
  std::cerr << "[" << sfs::error_code_name(st.code) << "] " << st.message << "\n";
}
```

#### 姿势三：C++ 强类型结构体直改与 `to_table()` 导出审计

在求解热路径内部，`sfs` 完全直接读取编译期强类型结构体成员（**零哈希查找、零 `std::variant` 分发开销**）。你也可以直接修改结构体字段并导出为 `ParamTable` 写入运行日志：

```cpp
auto cfg = sfs::frw::FRWSolveConfig::signoff();
cfg.halo_margin = 20.0;
cfg.exec.num_threads = 1;
cfg.validate();  // 校验跨字段约束（如 min_walks <= max_walks）

for (const auto& [key, val] : cfg.to_table()) {
  std::cout << key << " = " << val.format() << "\n";
}
```

### 2.3 完整端到端示例（建模 $\rightarrow$ 配置校验 $\rightarrow$ 预编译批量提取 $\rightarrow$ 归宿拆解）

```cpp
#include <iostream>
#include <sfs/sfs.hpp>

int main() {
  // 1. 使用 SceneBuilder3D 以纳米 (1 nm = 0.001 um) 为输入单位构建双层互连场景
  sfs::SceneBuilder3D builder(/*unit_to_um=*/0.001);
  builder.set_boundary(sfs::DomainBoundary3D::chip_default());  // 底面 0V 硅衬底，余五面 Open

  const auto ild1 = builder.stack_dielectric(/*thickness=*/500.0, /*er=*/3.9);  // [0, 500nm] SiO2
  const auto ild2 = builder.stack_dielectric(/*thickness=*/800.0, /*er=*/2.7);  // [500, 1300nm] Low-k
  (void)ild1;
  (void)ild2;
  const int m1_band = builder.define_elevation_band(500.0, 800.0);

  // 主网络 net0：由两段不同子节点 tag (101, 102) 的曼哈顿折线组成，以便后续挂载到 RC 网表的不同节点
  const int net0 = builder.add_conductor("NET_VICTIM");
  builder.add_manhattan_path_on_band(
      net0,
      m1_band,
      {{0.0, 0.0}, {2000.0, 0.0}, {2000.0, 1500.0}},
      /*width=*/100.0,
      sfs::WireEndCap::HalfWidth,
      /*segment_tags=*/{101, 102});

  // 邻近攻击线 net1
  const int net1 = builder.add_conductor("NET_AGGR");
  builder.add_manhattan_segment_on_band(
      net1, m1_band, {0.0, 220.0}, {2000.0, 220.0}, /*width=*/100.0,
      sfs::WireEndCap::HalfWidth, /*tag=*/201);

  // 0V 电源地屏蔽轨 VSS（即使 tag 留默认 0，CouplingSink 也能将其与底面衬底严格区分）
  builder.add_ground_manhattan_segment_on_band(
      m1_band, {0.0, -220.0}, {2000.0, -220.0}, /*width=*/140.0);

  sfs::Scene3D scene = std::move(builder).build();

  // 2. 求解器物理特性能力预检（非抛异常）
  if (sfs::Status st = sfs::frw::CompiledScene3D::check_scene_support(scene); !st.ok()) {
    std::cerr << "Scene unsupported: " << st.message << "\n";
    return 1;
  }

  // 3. 一次性预编译全片空间索引与双层介质格林表（编译期可开启多线程加速建表）
  sfs::frw::CompiledScene3D compiled(std::move(scene), {
      {"preset", "balanced"},
      {"num_threads", 4},
  });

  // 4. 使用 ConfigBuilder 无异常校验并构造常规逐网提取器（默认 num_threads = 1，适合外层并发）
  sfs::frw::FRWSolveConfig base_cfg;
  sfs::Status cfg_st = sfs::ConfigBuilder::try_frw_solve({
      {"preset", "fast"},
      {"halo_margin", 15.0},
  }, base_cfg);
  if (!cfg_st.ok()) {
    std::cerr << "Config error [" << sfs::error_code_name(cfg_st.code) << "]: "
              << cfg_st.message << "\n";
    return 1;
  }
  sfs::frw::FRW3DSolver solver(base_cfg);

  // 5. 提取普通网络 net1（使用默认 fast 配置）
  sfs::SolveResult r_aggr = solver.solve(compiled, net1);

  // 6. 提取关键网络 net0：单次调用临时覆写为 signoff 精度，并开启子节点耦合明细与耦合误差联合监控
  sfs::SolveResult r_vic = solver.solve(compiled, net0, {
      {"preset", "signoff"},
      {"target_coupling_rel_error", 0.02},
      {"report_subnode_couplings", true},
  });

  // 7. 检查运行期非致命收敛警告（软状态不抛异常）
  if (!r_vic.stats.converged) {
    if (r_vic.stats.has_warning(sfs::SolveWarning::kMaxWalksReached)) {
      std::cerr << "[WARN] Reached max_walks=" << r_vic.stats.num_walks
                << ", current rel_err=" << r_vic.stats.achieved_error << "\n";
    }
  }

  // 8. 输出电路级电容与按 CouplingSink 细分的物理归宿电容
  std::cout << "NET_VICTIM C_total  = " << r_vic.total_self_capacitance() << " fF\n"
            << "NET_VICTIM C_couple = " << r_vic.coupling_capacitance(net1) << " fF\n"
            << "NET_VICTIM C_ground = " << r_vic.ground_capacitance() << " fF\n";

  double c_to_vss_shield = 0.0;
  double c_to_substrate = 0.0;
  for (const sfs::TagCoupling& tc : r_vic.tag_couplings) {
    if (tc.sink == sfs::CouplingSink::GroundShield) {
      c_to_vss_shield += -tc.capacitance;  // 非对角 Maxwell 分量为负，取相反数得正值电路电容
    } else if (tc.sink == sfs::CouplingSink::BoundaryGround) {
      c_to_substrate += -tc.capacitance;
    }
  }
  std::cout << "  -> GroundShield (VSS) : " << c_to_vss_shield << " fF\n"
            << "  -> Silicon Substrate  : " << c_to_substrate << " fF\n"
            << "NET_AGGR   C_total  = " << r_aggr.total_self_capacitance() << " fF\n";
  return 0;
}
```

---

## 附录 A：全部错误码、异常类型、软警告与枚举速查表

### A.1 `sfs::ErrorCode` 错误码全表（`include/sfs/core/Status.hpp`）

| 枚举值 (`sfs::ErrorCode`) | `error_code_name()` | 抛出时映射的 C++ 异常类型 | 触发条件说明 |
| :--- | :--- | :--- | :--- |
| `ErrorCode::Ok` | `"Ok"` | 不抛异常 | 操作成功（`Status::ok() == true`） |
| `ErrorCode::InvalidGeometry` | `"InvalidGeometry"` | `sfs::InvalidArgumentError` | 信号导体列表为空、导体内无几何块、包围盒上下界反转（如 `xr <= xl`）或非有限浮点数、多边形非正交/自相交 |
| `ErrorCode::InvalidDielectric` | `"InvalidDielectric"` | `sfs::InvalidArgumentError` | `dielectric_layers` 为空、介电常数 `er <= 0`、`background_er <= 0` 或层高 `z1 <= z0` |
| `ErrorCode::InvalidBoundary` | `"InvalidBoundary"` | `sfs::InvalidArgumentError` | `explicit_domain` 包围盒非法、导体越出非 `Open` 封闭求解域边界、`Periodic` 周期边界未在相对面上成对设置 |
| `ErrorCode::InvalidConfig` | `"InvalidConfig"` | `sfs::InvalidArgumentError` | `ParamTable` 含未知配置键名、参数值类型不兼容、单字段越界或跨字段约束冲突（如 `max_walks < min_walks`、`diel_z_slots` 不能整除 `unit_cube_panels`） |
| `ErrorCode::UnsupportedFeature` | `"UnsupportedFeature"` | `sfs::InvalidArgumentError` | `Scene` 启用了目标求解器未支持的 `SceneFeature`（如在 `FRW2DSolver` 中传入多层异质介质，或在 `FRW3DSolver` 中传入 `Neumann` 边壁） |
| `ErrorCode::IndexOutOfRange` | `"IndexOutOfRange"` | `sfs::OutOfRangeError` | `master_id`、`cond_id`、`float_id`、`band_id` 或格林表卡槽下标越界 |
| `ErrorCode::UninitializedState` | `"UninitializedState"` | `sfs::LogicStateError` | 对尚未调用 `set_scene` 的空 `CompiledScene3D` 或未绑定场景的 `FRW3DSolver::solve_bound()` 发起调用，或快照版本号不匹配 |
| `ErrorCode::BackendUnavailable` | `"BackendUnavailable"` | `sfs::RuntimeSolverError` | 编译期未启用 `HYPRE`（`SFS_HAS_HYPRE == 0`），但配置强行指定了 `"hypre_amg_pcg"` |
| `ErrorCode::NumericalBreakdown` | `"NumericalBreakdown"` | `sfs::RuntimeSolverError` | 稀疏矩阵直接分解（`SimplicialLDLT`）失败、系统矩阵奇异（如全 `Neumann` 边界缺少参考电位导致零空间崩溃）或 HYPRE 底层返回严重数值崩溃 |

### A.2 强类型异常继承层次（`include/sfs/core/Status.hpp`）

所有 `sfs` 异常类均提供成员函数 `ErrorCode error_code() const noexcept`：

| `sfs` 异常类 | 继承的 `std` 标准异常基类 | 覆盖的 `ErrorCode` 类别 |
| :--- | :--- | :--- |
| `sfs::InvalidArgumentError` | `std::invalid_argument` | `InvalidGeometry`, `InvalidDielectric`, `InvalidBoundary`, `InvalidConfig`, `UnsupportedFeature` |
| `sfs::OutOfRangeError` | `std::out_of_range` | `IndexOutOfRange` |
| `sfs::LogicStateError` | `std::logic_error` | `UninitializedState` |
| `sfs::RuntimeSolverError` | `std::runtime_error` | `BackendUnavailable`, `NumericalBreakdown` |

### A.3 `sfs::SolveWarning` 运行期软警告位掩码（`include/sfs/core/Result.hpp`）

存储于 `SolveResult::stats.warning_flags`，可通过 `res.stats.has_warning(flag)` 判定：

| 位常量 (`sfs::SolveWarning::*`) | 位值 | 触发求解器 | 诊断含义 |
| :--- | :--- | :--- | :--- |
| `kNone` | `0` | 全部 | 无任何运行期警告 |
| `kMaxItersReached` | `1u << 0` | `FDM3DSolver` | 三维迭代线性求解器（HYPRE PCG 或 Eigen ICCG）跑满 `max_iters` 仍未达到 `rtol`（此时 `stats.converged == false`） |
| `kMaxWalksReached` | `1u << 1` | `FRW2DSolver` / `FRW3DSolver` | 蒙特卡洛游走跑满 `max_walks` 组仍未达到 `target_rel_error` 或 `target_coupling_rel_error`（此时 `stats.converged == false`） |
| `kWalkHopsTruncated` | `1u << 2` | `FRW2DSolver` / `FRW3DSolver` | 存在随机游走路径超过 `max_hops_per_walk` 护栏被截断（具体条数记录于 `stats.truncated_walks`） |
| `kFallbackPreconditioner` | `1u << 3` | `FDM3DSolver` | `Eigen::IncompleteCholesky` 预条件分解未成功，已自动回退至对角预条件共轭梯度（Diagonal CG）继续求解 |

### A.4 `sfs::CouplingSink` 电通量吸收终点分类（`include/sfs/core/Result.hpp`）

| 枚举值 (`sfs::CouplingSink`) | `TagCoupling::dst_cond` | `TagCoupling::dst_tag` | 物理归宿说明 |
| :--- | :--- | :--- | :--- |
| `CouplingSink::SignalConductor` | `>= 0`（命中导体下标） | 命中导体子块的 `Box::tag` | 命中信号电极（含主导体自身回落自吸收与邻近信号电极耦合） |
| `CouplingSink::GroundShield` | `-1` | 命中屏蔽块的 `Box::tag` | 命中 `Scene::ground_shields` 中的 $0\text{V}$ 电源/地屏蔽金属 |
| `CouplingSink::BoundaryGround` | `-1` | `0` | 命中 `BoundaryMode::Grounded` 边壁（如默认底面 $0\text{V}$ 硅衬底） |
| `CouplingSink::FarFieldOrHalo` | `-1` | `0` | 跳出开放空间无穷远截断边界、撞击局部 `halo_margin` 电屏蔽截断框，或超过最大步数按 $0\text{V}$ 远场截断 |

### A.5 `sfs::SceneFeature` 物理特性与求解器支持矩阵（`include/sfs/core/Scene.hpp`）

| 位掩码常量 (`sfs::SceneFeature::*`) | 激活条件 | `FDM2DSolver` | `FDM3DSolver` | `FRW2DSolver` | `FRW3DSolver` / `CompiledScene3D` |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `kNone` | 均匀单层介质 + 底面 `Grounded`/`Open` + 其余面 `Open` | 支持 | 支持 | 支持 | 支持 |
| `kMultiLayerDiel` | `dielectric_layers` 含 $\ge 2$ 层不同介电常数的介质 | 支持 | 支持 | 显式拒收 | 支持 |
| `kLateralOrTopGrounded` | 侧面（`xl/xr/yl/yr`）或顶面（`zr`）设为 `BoundaryMode::Grounded` | 支持 | 支持 | 显式拒收 | 显式拒收 |
| `kNeumannBoundary` | 任一外边界设为 `BoundaryMode::Neumann` | 支持 | 支持 | 显式拒收 | 显式拒收 |
| `kExplicitDomain` | `boundary.explicit_domain` 非空 | 支持 | 支持 | 显式拒收 | 显式拒收 |
| `kLocalDielRegion` | `dielectric_regions` 非空（预留扩展池） | 显式拒收 | 显式拒收 | 显式拒收 | 显式拒收 |
| `kFloatingConductor` | `floating_conductors` 非空（预留扩展池） | 显式拒收 | 显式拒收 | 显式拒收 | 显式拒收 |
| `kPeriodicBoundary` | 任一外边界设为 `BoundaryMode::Periodic`（预留扩展） | 显式拒收 | 显式拒收 | 显式拒收 | 显式拒收 |

---

## 附录 B：全部配置类型与键值参数完整参考手册

### B.1 公共预设键与 `ParamValue` 类型转换规则

- **可选预设键 `"preset"`**：所有四种配置类型的 `ParamTable` 均支持传入 `{"preset", "fast"}`、`{"preset", "balanced"}` 或 `{"preset", "signoff"}`（大小写不敏感）。配置引擎会**优先第一遍加载 `"preset"` 基底**，再按表格声明顺序覆写其余具体参数键，因此 `"preset"` 在表格中的先后位置不影响覆写优先级（不允许在单张表内重复声明两个 `"preset"`）。
- **`ParamValue` 安全类型转换规则**：
  - `double` 目标字段：接受 `double`/`float`，并**允许有符号/无符号整型安全拓宽为 `double`**（拒绝 `bool` 与字符串）。
  - 整型目标字段（`int` / `size_t` / `uint64_t`）：仅接受数值在目标类型合法区间内的有符号/无符号整数（严格拒绝 `bool`、浮点数和字符串，防止 `0.01` 被静默截断为 `0`）。
  - `bool` 目标字段：仅接受布尔类型 `true` / `false`（C++20 `concepts` 重载确保字符串字面量 `"false"` 转为 `std::string` 而非隐式变 `bool(true)`）。
  - 字符串/枚举目标字段：仅接受 `const char*`、`std::string_view` 或 `std::string`（枚举名大小写不敏感）。

---

### B.2 `sfs::fdm::FDM2DConfig`（二维有限差分求解器配置）

工厂入口：`sfs::ConfigBuilder::fdm2d(table)` / `sfs::ConfigBuilder::try_fdm2d(table, out)`

| 表格键名 (`key`) | 兼容别名 (`alias`) | C++ 字段路径与类型 | 默认 (`balanced`) | `fast` 预设 | `signoff` 预设 | 合法范围约束 | 参数含义说明 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `"preset"` | — | 虚拟预设键 (`string`) | `"balanced"` | `"fast"` | `"signoff"` | `"fast"` / `"balanced"` / `"signoff"` | 加载对应精度/速度预设基底 |
| `"use_uniform_grid"` | — | `grid.use_uniform_grid` (`bool`) | `false` | `false` | `false` | `true` / `false` | `false` 使用双侧等比拉伸网格；`true` 使用步长 $\le h_{\min}$ 的全局均匀网格 |
| `"h_min"` | — | `grid.h_min` (`double`) | `0.005` | `0.01` | `0.0025` | `> 0` 且 `> coord_eps` | 导体边缘及介质分界面起始最密网格步长（$\mu\text{m}$） |
| `"stretch_ratio"` | — | `grid.stretch_ratio` (`double`) | `1.3` | `1.4` | `1.2` | `>= 1.0` | 相邻网格步长等比递增系数 |
| `"h_max"` | — | `grid.h_max` (`double`) | `1.0` | `1.0` | `1.0` | `>= h_min` | 远场稀疏区网格最大步长上限（$\mu\text{m}$） |
| `"open_padding_xy"` | `"padding_xy"` | `grid.open_padding_xy` (`double`) | `5.0` | `3.0` | `10.0` | `>= 0.0` | 水平侧边为 `BoundaryMode::Open` 时的外扩截断留白基准（$\mu\text{m}$；实际留白取 $\max(\text{open\_padding\_xy}, 5 \times \Delta Z)$） |
| `"open_padding_z"` | `"padding_z_top"` | `grid.open_padding_z` (`double`) | `5.0` | `3.0` | `10.0` | `>= 0.0` | 顶面或底面为 `BoundaryMode::Open` 时向外延伸的额外空气/背景层厚度（$\mu\text{m}$） |
| `"coord_eps"` | — | `grid.coord_eps` (`double`) | `1e-6` | `1e-6` | `1e-6` | `(0, h_min)` | 几何硬切分锚点去重合并容差（$\mu\text{m}$） |
| `"num_threads"` | — | `exec.num_threads` (`int`) | `1` | `1` | `1` | `>= 0` | 并行线程数：`1` 为单线程（默认），`0` 为自动使用全部 OpenMP 线程，`>1` 为指定线程数 |

---

### B.3 `sfs::fdm::FDM3DConfig`（三维有限差分求解器配置）

工厂入口：`sfs::ConfigBuilder::fdm3d(table)` / `sfs::ConfigBuilder::try_fdm3d(table, out)`

| 表格键名 (`key`) | 兼容别名 (`alias`) | C++ 字段路径与类型 | 默认 (`balanced`) | `fast` 预设 | `signoff` 预设 | 合法范围约束 | 参数含义说明 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `"preset"` | — | 虚拟预设键 (`string`) | `"balanced"` | `"fast"` | `"signoff"` | `"fast"` / `"balanced"` / `"signoff"` | 加载对应精度/速度预设基底 |
| `"use_uniform_grid"` | — | `grid.use_uniform_grid` (`bool`) | `false` | `false` | `false` | `true` / `false` | 是否关闭网格拉伸强制全局均匀网格 |
| `"h_min"` | — | `grid.h_min` (`double`) | `0.015` | `0.03` | `0.008` | `> 0` 且 `> coord_eps` | 三维导体边界起始最小网格步长（$\mu\text{m}$） |
| `"stretch_ratio"` | — | `grid.stretch_ratio` (`double`) | `1.3` | `1.45` | `1.22` | `>= 1.0` | 相邻网格步长等比拉伸率 |
| `"h_max"` | — | `grid.h_max` (`double`) | `1.0` | `1.0` | `1.0` | `>= h_min` | 远场最大网格步长上限（$\mu\text{m}$） |
| `"open_padding_xy"` | `"padding_xy"` | `grid.open_padding_xy` (`double`) | `5.0` | `3.0` | `8.0` | `>= 0.0` | $X/Y$ 侧面为 `Open` 时的外扩留白基准（$\mu\text{m}$；实际取 $\max(\text{open\_padding\_xy}, 3 \times \Delta Z)$） |
| `"open_padding_z"` | `"padding_z_top"` | `grid.open_padding_z` (`double`) | `5.0` | `3.0` | `8.0` | `>= 0.0` | $Z$ 顶/底面为 `Open` 时的额外空气/背景外扩留白（$\mu\text{m}$） |
| `"coord_eps"` | — | `grid.coord_eps` (`double`) | `1e-6` | `1e-6` | `1e-6` | `(0, h_min)` | 轴向硬切分锚点去重容差（$\mu\text{m}$） |
| `"linear_solver"` | `"solver_3d"` | `linear_solver` (`LinearSolver3D` / `string`) | `"auto"` | `"auto"` | `"auto"` | `"auto"`<br>`"hypre_amg_pcg"` (或 `"hypre"`)<br>`"eigen_iccg"` (或 `"iccg"`)<br>`"eigen_ldlt"` (或 `"ldlt"`) | 3D 稀疏对称正定线性求解器后端：`auto` 在启用 HYPRE 时优先选代数多重网格 BoomerAMG+PCG，否则选 Eigen ICCG |
| `"rtol"` | — | `rtol` (`double`) | `1e-8` | `1e-6` | `1e-10` | `(0.0, 1.0)` | 迭代线性求解器相对残差收敛阈值 |
| `"max_iters"` | — | `max_iters` (`int`) | `500` | `500` | `1000` | `>= 1` | 迭代线性求解器最大迭代步数上限 |
| `"num_threads"` | — | `exec.num_threads` (`int`) | `1` | `1` | `1` | `>= 0` | 求解并行线程数（默认 `1` 单线程；`0` 为全部可用线程） |

---

### B.4 `sfs::frw::FRWCompileConfig`（三维 FRW 场景预编译配置）

绑定对象：`sfs::frw::CompiledScene3D`（或 `FRW3DSolver::set_compile_config`）
工厂入口：`sfs::ConfigBuilder::frw_compile(table)` / `sfs::ConfigBuilder::try_frw_compile(table, out)`

| 表格键名 (`key`) | 兼容别名 (`alias`) | C++ 字段路径与类型 | 默认 (`balanced`) | `fast` 预设 | `signoff` 预设 | 合法范围约束 | 参数含义说明 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `"preset"` | — | 虚拟预设键 (`string`) | `"balanced"` | `"fast"` | `"signoff"` | `"fast"` / `"balanced"` / `"signoff"` | 加载预编译精度/内存预设档位 |
| `"enable_layered_diel"` | — | `enable_layered_diel` (`bool`) | `true` | `true` | `true` | `true` / `false` | 是否启用跨水平异质介质分界面的双层伴随 FDM 格林表与缩格对齐 |
| `"unit_cube_panels"` | — | `unit_cube_panels` (`int`) | `32` | `16` | `32` | 偶数且 `>= 4`，且须被 `diel_z_slots` 整除 | 3D 过渡立方体单边离散网格面元数 $N_p$（六面总面元数为 $6 N_p^2$） |
| `"diel_z_slots"` | — | `diel_z_slots` (`int`) | `16` | `8` | `16` | 偶数且 `>= 4`，且整除 `unit_cube_panels` | 双层异质立方体内水平介质分界面高度离散卡槽数 $N_z$ |
| `"open_kill_radius_factor"` | `"kill_radius_factor"` | `open_kill_radius_factor` (`double`) | `15.0` | `10.0` | `25.0` | `> 1.0` | 开放空间（`BoundaryMode::Open`）无穷远 $0\text{V}$ 逃逸截断盒半径相对于场景最大跨度的倍数 |
| `"octree_max_depth"` | — | `octree_max_depth` (`int`) | `8` | `7` | `9` | `[1, 16]` | 各向异性自适应四叉/八叉树候选表的最大细分深度 |
| `"octree_leaf_max_cands"` | — | `octree_leaf_max_cands` (`int`) | `12` | `12` | `10` | `>= 1` | 八叉树叶节点停止继续分裂的目标候选几何块数量阈值 |
| `"num_threads"` | — | `exec.num_threads` (`int`) | `1` | `1` | `1` | `>= 0` | 预计算双层异质介质格林表时的 OpenMP 并行线程数（默认 `1`；`0` 为全部核心） |

---

### B.5 `sfs::frw::FRWSolveConfig`（二维/三维 FRW 逐网采样求解配置）

绑定对象：`sfs::frw::FRW3DSolver`、`sfs::frw::FRW2DSolver`
工厂入口：`sfs::ConfigBuilder::frw_solve(table)` / `sfs::ConfigBuilder::try_frw_solve(table, out)`

| 表格键名 (`key`) | 兼容别名 (`alias`) | C++ 字段路径与类型 | 默认 (`balanced`) | `fast` 预设 | `signoff` 预设 | 合法范围约束 | 参数含义说明 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `"preset"` | — | 虚拟预设键 (`string`) | `"balanced"` | `"fast"` | `"signoff"` | `"fast"` / `"balanced"` / `"signoff"` | 加载采样精度/预算预设档位 |
| `"target_rel_error"` | — | `target_rel_error` (`double`) | `0.01` | `0.025` | `0.005` | `[0.0, 1.0)` | 主导体自电容 $C_{m,m}$ 的 $1\sigma$ 相对标准误停止阈值（设为 `0.0` 时禁用提前停止，固定跑满 `max_walks`） |
| `"target_coupling_rel_error"` | — | `target_coupling_rel_error` (`double`) | `0.0` | `0.0` | `0.02` | `[0.0, 1.0)` | `> 0` 时启用主耦合邻居联合收敛监控：所有满足 $\lvert C_{m,j}\rvert \ge \text{coupling\_min\_ratio} \cdot C_{m,m}$ 的显著耦合电容相对标准误也必须 $\le$ 该阈值才允许停止 |
| `"coupling_min_ratio"` | — | `coupling_min_ratio` (`double`) | `0.05` | `0.05` | `0.05` | `(0.0, 1.0)` | 判定“显著耦合邻居”占主导体总自电容 $C_{m,m}$ 的最小比例阈值（默认 $5\%$） |
| `"min_walks"` | — | `min_walks` (`size_t`) | `4096` | `1024` | `8192` | `>= 1` 且 `<= max_walks` | 最少采样组数下限（防止小样本方差估计抖动导致过早停止） |
| `"max_walks"` | — | `max_walks` (`size_t`) | `2000000` | `200000` | `5000000` | `>= min_walks` | 最大采样组数预算上限（当 `use_antithetic = true` 时，1 个采样组包含正负对偶 2 条游走路径） |
| `"batch_size"` | — | `batch_size` (`size_t`) | `4096` | `2048` | `8192` | `>= 1` | 每轮并行归约与在线误差检验的批处理粒度 |
| `"seed"` | — | `seed` (`uint64_t`) | `20261207` | `20261207` | `20261207` | 任意 `uint64_t` | 确定性随机数主种子（每条路径由 `(seed, walk_id)` 独立派生流，保证 `num_threads=1` 与任意多线程结果逐位一致） |
| `"use_antithetic"` | — | `use_antithetic` (`bool`) | `true` | `true` | `true` | `true` / `false` | 是否启用广义对偶负相关方差缩减采样（在同一高斯面起点成对发射反向首跳路径抵消零均值噪声） |
| `"report_subnode_couplings"` | `"enable_tag_attribution"` | `report_subnode_couplings` (`bool`) | `false` | `false` | `false` | `true` / `false` | 是否填充按 `Box::tag` 与 `CouplingSink` 细分的稀疏子节点耦合表 `SolveResult::tag_couplings`（关闭时零哈希开销） |
| `"absorb_eps"` | — | `absorb_eps` (`double`) | `1e-6` | `1e-6` | `1e-6` | `> 0.0` | 判定游走点贴靠导体或接地表面被吸收的距离容差（$\mu\text{m}$） |
| `"default_inflate"` | — | `default_inflate` (`double`) | `0.5` | `0.5` | `0.5` | `> 0.0` | 主导体某侧无紧邻障碍物时，外包高斯面默认向外膨胀的基准距离（$\mu\text{m}$） |
| `"max_hops_per_walk"` | — | `max_hops_per_walk` (`int`) | `500` | `500` | `500` | `>= 4` | 单条马尔可夫随机游走路径的最大跳跃步数安全护栏 |
| `"halo_margin"` | — | `halo_margin` (`double`) | `0.0` | `0.0` | `0.0` | `>= 0.0` | `> 0` 时启用以主导体包围盒向外扩展 `halo_margin`（$\mu\text{m}$）的局部电屏蔽截断窗，跳出窗口即按 `FarFieldOrHalo` 终止，使单网耗时与全芯片版图总面积脱钩 |
| `"open_kill_radius_factor"` | `"kill_radius_factor"` | `open_kill_radius_factor` (`double`) | `15.0` | `15.0` | `15.0` | `> 1.0` | 供无 `CompiledScene3D` 的 `FRW2DSolver` 使用的开放空间无穷远逃逸半径倍数（3D 预编译路径以 `FRWCompileConfig::open_kill_radius_factor` 为准） |
| `"num_threads"` | — | `exec.num_threads` (`int`) | `1` | `1` | `1` | `>= 0` | 单网蒙特卡洛游走并行线程数（默认 `1` 单线程；设为 `0` 自动使用全部 OpenMP 线程） |
