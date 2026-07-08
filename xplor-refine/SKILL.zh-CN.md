---
name: xplor-refine
description: >
  引导式 XPLOR-NIH 迭代精修工作流。接收实验约束与起始坐标，编写正确的 XPLOR Python
  脚本，在服务器上运行，分析输出，并迭代直至收敛的构象集合。本 skill 提供流程性知识
  （工作流、决策树、诊断）。关于具体 XPLOR 函数的 API 细节，请查阅 xplor-nih skill。
  当用户要求以下操作时触发：refine a structure from scratch（从零精修结构）、
  start a new refinement project（启动新精修项目）、debug a failed XPLOR run（调试失败的 XPLOR 运行）、
  improve convergence or violation statistics（改善收敛或违反统计）、
  analyze refinement output（分析精修输出）、iterate on protocol parameters（迭代协议参数）、
  or set up an ensemble refinement（设置集合精修）。
  也可在以下关键词时触发："refinement workflow"、"iterate refinement"、
  "debug XPLOR"、"improve convergence"、"analyze violations"、
  "tune parameters"、"new refinement"、"run refinement"、"check output"、
  "Q-factor"、"violation analysis"、"acceptance rate"、"refine this"。
allowed-tools: Read, Write, Edit, Bash, Grep, Glob
argument-hint: "[phase] [script.py] [--quick] [--ensemble N]"
---

> 中文文档 | [English](SKILL.md)

# XPLOR 迭代精修工作流

## 概述

本 skill 引导一个六阶段迭代精修循环：

```
GATHER -> PLAN -> GENERATE -> RUN -> ANALYZE -> ITERATE -> (回到 PLAN 或 GENERATE)
```

现有的 `xplor-nih` skill 是 **API 参考** — 需要函数签名、参数细节或代码片段时随时查阅。
本 skill 是 **工作流引擎** — 它告诉你做什么、按什么顺序做，以及如何诊断和修复问题。

将 `XPLOR_DIR` 设置为你的 XPLOR-NIH 安装路径，或更新下方路径引用以匹配你的服务器。可执行文件为 `$XPLOR_DIR/bin/xplor`。

维护一个工作项目目录，包含 `toppar/`（指向 `$XPLOR_DIR/toppar` 的符号链接）、
`input/`（PSF、PDB、约束表）和 `out/`（输出）。示例脚本 `refine.py`（单结构）
和 `refine_ensemble.py`（集合）应放在此目录中。

---

## 精修方法论：实践中的原则

这些原则提炼自一位经验丰富的 NMR 光谱学家撰写的约 40 个 XPLOR 精修脚本的演进历程。
它们捕捉协议设计背后的 *策略性* 思考 — 不仅是按哪些按钮，更是 *按什么顺序* 以及 *关注什么*。

### 原则 1：先单结构，后集合

永远不要从集合精修开始。首要目标是收敛的单结构协议：

```
Single-structure passes → dial in Da/Rh, force constants, temperature
    │
    └─ Only when NOE/RDC violations are acceptable
       → Add EnsembleSimulation layer (N=2)
```

集合精修会放大底层协议中的任何问题 —
若单结构无法收敛，集合 N=2 只会更糟。
将 **最佳单结构输出 PDB** 作为集合的起始坐标。

### 原则 2：先松后紧，逐步收紧

参数应遵循 **松→紧** 的轨迹，切勿反向：

| 参数 | 起始值 | 为何先松 | 何时收紧 |
|-----------|-------|-----------------|-------------|
| RAPPot tol | 4–10 A | 让成员探索不同取向 | 成员持续发散（RMSD >3 A）或 2–3 次稳定运行后 |
| NOE scale end | 30 | 避免以牺牲几何为代价过度约束 | 违反 > 约束的 10% |
| CDIH threshold | 2–5 deg | TALOS 预测存在固有不确定性 | CDIH 违反 < 10 |
| RDC scale end | 0.1 | 先让张量取向稳定 | 张量校准后 Q-factor > 0.3 |
| Rg ramp end | 0.5–1.0 | 避免压缩柔性尾部 | 结构膨胀超出预期 Rg |
| Annealing init_t | 3000K | 需要动能以逃离局部极小 | 结构过于发散（相对平均 RMSD > 4 A） |

**例外 — 折叠起始结构 + 纯 RDC 精修：**
3000K 默认值仅在 NOE 距离约束能在结构重折叠时"接住"结构时有效。
当用仅 RDC 约束精修预折叠结构（如晶体结构）时，高温会熔化 RDC 单独无法重建的二级结构。
**从 200K 开始**（最优）或最多 500K。
200K 时 kT ≈ 0.4 kcal/mol — 低于主链 H 键强度（2–6 kcal/mol），
但足以进行局部肽平面调整。见 [纯 RDC 精修](#pure-rdc-refinement-no-noe-restraints)。

典型的 RAPPot 路径：**4 → 10 → 0.5**。tol=4 早期过紧，
tol=10 过松，tol=0.5 是观察成员行为后得到的最终答案。
不要直接跳到最紧的值 — 先观察集合的表现。

### 原则 3：张量参数需要校准

Da 和 Rh 不是"设好就不管"。一个真实精修项目尝试过：

```
phage:  20/0.3 → 14/0.2          (Da dropped 30%)
bicell: 15/0.2 → 25/0.6 → -22/0.5 (sign flip + magnitude change)
```

校准方法：
1. 从文献值或粗略估计开始（Da=+-15 Hz, Rh=0.2-0.5）
2. 用 `varyDa, varyRh` 运行单结构精修
3. 检查输出中收敛的 Da/Rh 值 — 它们在结构间是否稳定？
4. 若 Da 大幅漂移或 Q-factor 持续偏高，调整初始估计
5. **Da 符号很重要**：符号翻转在物理上有意义（张量取向相对磁场）

在每个结构的高温阶段开始时始终运行 `calcTensorOrientation`，
使张量对当前坐标处于合理取向。

### 原则 4：迭代起始结构

每轮输出作为下轮输入：

```
Round 1: raw starting PDB → produces testA_*.pdb
Round 2: best testA_*.pdb  → produces testC_*.pdb
Round 3: best testC_*.pdb  → produces testf_*.pdb
...
```

选择下一轮起始结构的标准：
- 接受结构中总能量最低
- 约束违反最少（NOE + CDIH）
- RDC Q-factor 最佳
- 最接近平均结构（相对集合平均 RMSD 最低）

采用如 `round3_struct42.pdb` 的命名约定以保持可追溯性。

**例外 — 200K 纯 RDC：** 起始结构迭代 **无效**。
200K 下结构在第 1 轮后已处于局部平衡；从最佳输出重启只会重新采样同一 basin（CA RMSD 可能变差）。
高温（如 3000K 配合 NOE）下每轮重折叠并探索新空间 — 迭代在那里有效。
对于 200K 纯 RDC，应改变约束条件（各介质 RDC 权重、repel 强度）而非起始坐标。

### 原则 5：一次只改一件事

每个变体应 **只改一件事**：
```
refine_v1.py → refine_v1_tol4.py (tol changed) → refine_v1_newPDB.py (PDB changed)
```

这种纪律使输出变化可归因于具体参数变化。
若同时改三件事且结果改善，你无法知道哪项改动有效。

### 原则 6：并行探索分支

当某参数区间在 2–3 个周期后仍不收敛时，同时探索 2–3 种不同区间，
而非继续在死胡同路径上微调。若某分支成功，可节省时间。

### 原则 7：XPLOR 版本很重要

API 行为在不同版本间有变化：

| 特性 | XPLOR <= 3.4 | XPLOR >= 3.8 |
|---------|-------------|-------------|
| RDC 内置集合平均 | **否** — 必须包裹在 `AvePot` 中 | **是** — 不要包裹在 `AvePot` 中 |
| EnsembleSimulation | 可用 | 可用（相同 API） |

**始终检查安装的 XPLOR 版本** 并使用正确的 API 模式。运行 `xplor -version` 确认。

---

## 阶段 1：GATHER — 信息收集

在编写任何代码之前，从用户处收集以下输入。继续前呈现结构化摘要供确认。

### 1.1 精修类型
- **Single-structure**：单一构象，标准 NMR 精修
- **Ensemble**：N > 1 拷贝建模构象异质性
  - 若为集合，N 为多少？（通常 2–4）
  - 是否存在预精修的单结构？（集合 **必须** 从单结构开始。）

### 1.2 结构输入
- PSF 文件 — 每条链/结构域一个或单一复合物 PSF
- 起始 PDB 坐标
- 参数文件（默认：`toppar/protein-3.2.par`）
- 结构域/链信息：segid、残基范围、需排除的柔性尾部

### 1.3 约束表
- NOE 表（列出所有文件 + 类型：分子间、分子内、模糊、H 键）
- RDC 表 — 对 **每张** 表询问：哪种介质？哪个结构域/链？哪些核（NH, CH, COCA, NCO, CACO）？
- 二面角表（TALOS 衍生）
- HBDA/HBDB 表（氢键约束）
- 其他约束（J 耦合、PRE、Rg 目标）

### 1.4 对齐介质（用于 RDC）
- 介质列表（phage、bicelle、PEG 等）
- 哪种介质耦合哪个结构域？
- 每种介质的初始 Da 和 Rh 估计（若已知；否则用默认：Da=+-15, Rh=0.2-0.5）

### 1.5 运行参数
- 结构数量：quick=2，production=100，或自定义
- SMP CPU 数（默认：8，或用 `nproc` 检查）
- PDB 和日志的输出目录

### 1.6 验证
- 继续前验证每个文件路径存在
- 检查 PSF/PDB 一致性（segid、残基编号与约束表匹配）
- 若文件是指向 root 拥有目录的符号链接则警告（可能只读）

**若任何信息缺失，继续前询问用户。**

---

## 阶段 2：PLAN — 协议设计

基于收集的输入设计协议。生成代码前向用户呈现计划。

### 2.1 结构协议决策树

```
Is this the FIRST refinement pass for this system?
  YES → Single-structure refinement. Always.
         Goals: calibrate Da/Rh, find right force constants,
                verify restraint tables are consistent.
         Do NOT jump to ensemble — fix single-structure problems first.

  NO (single-structure already converged) →
    Is there evidence of conformational heterogeneity?
      (e.g., RDC Q-factor won't drop below 0.2 despite good tensor params,
       or some NOE violations persist in every structure at the same sites)
      YES → Ensemble refinement (N=2).
             Feed best single-structure output PDB as starting coordinates.
      NO  → Continue single-structure iteration (tune params, try new
             starting structures, explore parallel parameter branches)

Single domain + single medium?
  -> Simple single-tensor protocol

Multiple domains and/or multiple media?
  -> Multi-tensor protocol.
     Question: do domains tumble independently?
       YES → Per-domain tensors (4 tensors for 2 domains x 2 media)
       NO (rigid complex) → Shared tensors acceptable (1 set per medium)
     Default: use per-domain tensors. Only merge if both:
       (a) inter-domain interface is well-defined by NOEs, AND
       (b) shared tensors produce better or equal Q-factor

Ensemble (N > 1)?
  -> RAPPot needed to prevent member divergence
  -> RAPPot tol strategy: start at 4-10 A (loose), observe, THEN
     tighten to 0.3-0.5 A only after members show stable behavior
  -> XPLOR <= 3.4: RDC must be wrapped in AvePot (no built-in ensemble avg)
  -> XPLOR >= 3.8: RDC must NOT be wrapped in AvePot (has built-in ensemble avg)
```

### 2.2 默认力常数参数

除非用户覆盖，使用以下默认值：

| 约束 | 斜坡范围 (start->end) | Pot 类型 | 阈值 |
|-----------|------------------------|----------|-----------|
| NOE       | 2 -> 30                | soft     | 0         |
| RDC       | 0.001 -> 0.1           | harmonic | 0         |
| CDIH      | static 10 (HT) / 200  | harmonic | 2         |
| HBDA/HBDB | static 500            | harmonic | 0         |
| TorsionDB | 0.01 -> 0.2            | harmonic | —         |
| Rg        | 0.02 -> 1.0            | harmonic | —         |
| Repel     | 0.004 -> 4             | —        | —         |
| ANGL      | 0.4 -> 1               | harmonic | 5         |
| IMPR      | 0.1 -> 1               | harmonic | 5         |
| RAPPot    | static 100            | square   | tol=0.5   |

### 2.3 张量配置

- 初始 Da/Rh 来自用户估计（或默认：phage Da=14,Rh=0.2; bicelle Da=-22,Rh=0.5）
- 标准：`setFreedom("varyDa, varyRh")` — 运行中精修两者
- 集合：`setEnsembleDa(1)`, `setEnsembleRh(1)`，然后 `esim.sync()`，再 spread/scale 配置（精确代码见 xplor-nih skill）

### 2.4 退火 schedule

默认：`initTemp=3000, finalTemp=25, tempStep=12.5`
高温阶段：5000 步，50 ps，仅 CA repulsion
冷却：每温度 200 步，每步 0.5 ps

---

## 阶段 3：GENERATE — 脚本编写

**切勿从零编写。** 改编可用模板 — 来自 `$XPLOR_DIR/eginput/` 示例
或项目中先前成功的精修。

### 3.1 脚本结构（14 节，按顺序）

```
0. Module docstring + usage
1. Command-line parsing (xplor.parseArguments)
2. Imports
3. Seed (protocol.initRandomSeed) — BEFORE EnsembleSimulation
4. Parameters, topology, initial coordinates (initParams, initStruct, loadPDB, fixupCovalentGeom)
5. EnsembleSimulation setup — if ensemble, HERE, BEFORE any Pot/IVM
6. PotList construction: NOE, HBDA, torsionDB, Rg, tensors, RDC, CDIH, RAP(if ens), covalent+repel
7. Mass setup + IVM topology (torsion + Cartesian)
8. Tensor orientation initialization (calcTensorOrientation)
9. High-temperature repulsion config (CA-only repel)
10. AnnealIVM setup
11. structLoopAction function
12. accept function
13. StructureLoop invocation (+ tensorPots if ensemble)
```

### 3.2 关键正确性检查清单

运行前验证 **全部** 以下项：

1. `initRandomSeed()` 在 `EnsembleSimulation()` **之前** 调用
2. `EnsembleSimulation()` 在任何 Pot 或 IVM **之前** 创建
3. NOE：使用 `setPotType("soft")`
4. RDC：创建后调用 `scale_toNH()`
5. 集合：RDC **不** 包裹在 `AvePot` 中（XPLOR >= 3.8；3.4 则 **必须** 包裹）
6. 集合：张量有 `setEnsembleDa(1)`, `setEnsembleRh(1)`, `esim.sync()`，spread/scale 配置
7. 集合：`tensorPots` 加入主 `potList`
8. 使用 `RepelPot`（**非** `initNBond` + `XplorPot("VDW")`）以避免参数重复
9. 任何动力学前调用 `fixupCovalentGeom()`
10. IVM 拓扑设置前调用 `protocol.massSetup()`

### 3.3 改编规则

- **添加新介质/结构域张量**：在 `media` 字典添加 `create_VarTensor(name)` 条目，并在 `rdc_defs` 添加对应条目
- **添加 NOE 表**：在 `noe` PotList 添加 `create_NOEPot(name, file)` 条目
- **移除约束类型**：删除其 Pot 创建 **及** 斜坡条目
- **更改参数文件**：更新 `PARAM` 变量
- **集合**：查阅 xplor-nih skill 获取精确的 `AvePot`、`RAPPot` 和张量集合配置代码

---

## 阶段 4：RUN — 执行

### 4.1 环境设置

```bash
export LD_LIBRARY_PATH=$XPLOR_DIR/bin.$(uname -m)/xlibs:$LD_LIBRARY_PATH
# or, if xlibs is at a different path:
export LD_LIBRARY_PATH=$XPLOR_DIR/bin.Linux_x86_64/xlibs:$LD_LIBRARY_PATH
```

### 4.2 SMP 并非所有服务器都可用

在某些 Linux 系统上，XPLOR 包装脚本在 SMP 模式下将 `/etc/passwd` 重定向到
localhost 子进程的 stdin，导致 Python 将系统文件内容解析为代码。
若看到涉及 passwd 内容的 `SyntaxError` 或所有进程 "irregular exit"，
**不使用 `-smp` 运行**。

### 4.3 注意 `-i` 标志泄漏

在某些系统上 XPLOR 包装脚本不消费 `-i` 标志，将其泄漏给 `xplor.parseArguments()`。
若看到 "unrecognized option: -i"，使用位置脚本名：

```bash
# If this fails with "unrecognized option: -i":
xplor -py -i script.py -quick
# Use this instead:
xplor -py script.py -quick
```

### 4.4 始终先快速测试

```bash
$XPLOR_DIR/bin/xplor -py script.py -quick -o out/test_quick.out
```

这约 30 秒内捕获导入错误、缺失文件和 API 错误，
而非在长运行上浪费数小时。**不要跳过此步。**

若快速测试失败，继续前诊断错误（见阶段 6）。

完成完整退火循环（降至约 0K，带 "Powell::step: irregular exit" 警告）
并写入 PDB 输出文件的快速测试视为成功 — "irregular exit" 消息常见且非致命。

### 4.5 完整生产运行

```bash
$XPLOR_DIR/bin/xplor -py script.py -o out/run.out
```

- 若 SMP 在你的系统可用，添加 `-smp N`（N = `nproc` 或 8）
- 预期时长：2 结构约 20 分钟（quick），100 结构约 15 小时（单线程）
- 运行 >5 分钟时，使用 `run_in_background` 并在完成时通知
- 监控：`grep "AnnealLoop\|Structure\|accepted" out/run.out | tail -20`

### 4.6 常见运行时错误

| 错误 | 可能原因 |
|-------|-------------|
| `ImportError: No module named X` | 导入拼写错误或模块不在 XPLOR python 路径 |
| `IOError: ... No such file` | 文件路径相对工作目录；使用绝对路径或验证 cwd |
| `unrecognized option: -i` | `-i` 标志经包装泄漏；使用位置脚本名 |
| `SyntaxError` with `/etc/passwd` content | 此服务器 SMP 模式损坏；不使用 `-smp` 运行 |
| `Segmentation fault` at startup | PSF 损坏或 LD_LIBRARY_PATH 错误 |
| `corrupted size vs. prev_size` (glibc heap) | 内存损坏；尝试不同随机种子 |
| `Atom selection returned 0 atoms` | segid 或选择语法错误；验证 PDB segid 与约束匹配 |
| `Parameter XX not found` | PSF 中残基类型的参数文件错误 |
| `genTopParFilename: could not find` | 工作目录错误；必须从项目根（`toppar/` 所在处）运行 |

---

## 阶段 5：ANALYZE — 输出解析

### 5.1 提取关键指标

在输出文件上使用以下 grep 模式：

```bash
# Energy summary (final energies per structure)
grep -E "BOND|ANGL|IMPR|NOE|CDIH|RDC|VDW|HBDA|TOTAL" output.out | tail -40

# Violation counts
grep -i "violations" output.out

# Tensor parameters
grep -E "Da.*=|Rh.*=" output.out

# Structure acceptance
grep -E "accepted|rejected|Structure.*/" output.out

# Average RMSD
grep -E "RMSD|rmsd" output.out

# Q-factor (RDC quality)
grep -E "Q.*factor|R.*factor|correlation" output.out
```

### 5.2 阈值参考表

| 指标 | 良好 | 警告 | 差 | 差时的行动 |
|--------|------|---------|-----|---------------|
| BOND energy | <100 | 100-1000 | >1000 | 检查参数加载；改用 RepelPot |
| ANGL/IMPR energy | <5/res | 5-10/res | >10/res | 更长最小化；检查几何 |
| NOE violations | <20 | 20-50 | >50 | 增加 NOE scale (30->50) 或采样 |
| CDIH violations | <10 | 10-20 | >20 | 增加 CDIH scale (200->400) 或放宽阈值 (2->5) |
| RDC Q-factor | <0.3 | 0.3-0.5 | >0.5 | 调整张量 Da/Rh 或取向 |
| Acceptance rate | >40% | 20-40% | <20% | 放宽 accept() 阈值 |
| RMSD to average | <1.5 A | 1.5-2.5 A | >2.5 A | 增加采样或检查收敛 |
| Ensemble member RMSD | <1.5 A | 1.5-2.5 A | >2.5 A | 收紧 RAPPot tol (0.5->0.3)；检查预精修 |

### 5.3 结构合理性检查

- **BOND energy > 1e6 或 NaN**：参数重复（initNBond + initParams）。改用 RepelPot。
- **总能量先降后爆**：斜坡过激进；降低终值或减慢冷却。
- **所有结构相同**：随机种子未生效；检查 `initRandomSeed` 位置。
- **所有结构被拒绝**：`accept()` 过严；放宽违反阈值。
- **VDW energy 大正值**：原子严重 clash；检查起始结构几何。
- **"Powell::step: irregular exit: Line search abandoned"**：常见且非致命。这些警告出现在能量最小化期间，**不** 表示问题。只要写入 PDB 输出且温度达约 0K，运行即成功。

#### 关键：RMSD 解读

XPLOR 的 `StructureLoop` 报告 **两种** RMSD：
- **"fit RMSD"**：拟合原子相对 **集合平均** 的 RMSD（衡量精度）
- **"comparison RMSD"**：比较原子相对集合平均的 RMSD

**两者都不是相对起始结构的 RMSD。** 始终用 Kabsch 叠合单独计算相对起始结构的 RMSD
（如 `Bio.PDB.Superimposer`）。集合精度 RMSD 可 < 0.1 Å，而相对起始结构的真实偏差为 4+ Å。

```python
from Bio.PDB import PDBParser, Superimposer
parser = PDBParser(QUIET=True)
start = parser.get_structure('start', 'input/start.pdb')
ref   = parser.get_structure('ref', 'output/ave.pdb')
start_ca = sorted([a for a in start.get_atoms() if a.get_name()=='CA'],
                  key=lambda a: a.get_parent().get_id()[1])
ref_ca   = sorted([a for a in ref.get_atoms() if a.get_name()=='CA'],
                  key=lambda a: a.get_parent().get_id()[1])
sup = Superimposer()
sup.set_atoms(start_ca, ref_ca)
sup.apply(ref.get_atoms())
print('CA RMSD: %.3f A' % sup.rms)
```

#### 关键：Phi/Psi ≠ 二级结构

DSSP 和 PyMOL 按 **主链 H 键模式** 分配二级结构
（α 螺旋 O(i)···N(i+4)，β 折叠链间 O···N），**非** phi/psi 角。
螺旋可解旋 — 失去 i→i+4 H 键 register — 而个别残基仍在 Ramachandran 图 α 区。
始终验证：

```python
# Check alpha helix H-bonds directly
for i in range(helix_start, helix_end - 4):
    d = distance(O(i), N(i+4))
    if d > 3.5:  # BROKEN
```

切勿仅基于 phi/psi 分类声称"二级结构保持"。

#### 三指标评估

对纯 RDC 和多介质运行，**同时** 评估 **RMSD + H 键完整性 + 能量**。
更低的 TOTAL 能量 **不** 保证更好结构 — Pf1+bicelle 组合运行能量可能更高但 CA RMSD 更好，
因多介质张力膨胀 torsionDB/repel 项同时提高精度。

### 5.4 呈现结果

分析后向用户呈现清晰表格：

```
Metric          Value      Status
──────────────────────────────────
BOND energy      45.2      OK
NOE violations   12        OK
CDIH violations   8        OK
RDC Q-factor      0.22     OK
Acceptance       45%       OK
RMSD to avg      1.2 A     OK
```

---

## 阶段 6：ITERATE — 决策循环

将每个症状映射到具体修复，然后循环回到相应阶段。

### 决策树

```
ANALYSIS COMPLETE
│
├─ Script crashed or XPLOR error?
│   ├─ "irregular exit" + passwd content in output → SMP broken; rerun without -smp → RUN
│   ├─ "unrecognized option: -i" → Drop -i, use positional script name → RUN
│   ├─ ImportError → Fix module name; see xplor-nih skill → GENERATE
│   ├─ FileNotFound → Fix path (use absolute paths or verify working dir) → GENERATE
│   ├─ "genTopParFilename: could not find" → Wrong working directory → RUN
│   ├─ Segfault → Check PSF/params; try without SMP → RUN
│   ├─ "corrupted size vs. prev_size" → Memory corruption; try different seed → RUN
│   └─ API error → Check xplor-nih skill for correct signature → GENERATE
│
├─ BOND/ANGL/IMPR abnormally high?
│   ├─ BOND > 1e10 → Replace initNBond with RepelPot → GENERATE
│   ├─ ANGL > 5/residue → Increase minimization steps → PLAN
│   └─ IMPR > 5/residue → More fixupCovalentGeom iterations → PLAN
│
├─ NOE violations high?
│   ├─ Ramp start too low → Increase MultRamp start (2->5) → PLAN
│   ├─ Ramp end too low → Increase MultRamp end (30->50) → PLAN
│   ├─ Sampling insufficient → Increase high-temp steps (5000->10000) → PLAN
│   └─ Conflicting restraints → Check NOE table for bad assignments → GATHER
│
├─ RDC Q-factor high?
│   ├─ Da/Rh wrong → Adjust initial estimates → PLAN
│   ├─ Media-domain mapping wrong → Reassign which medium goes where → PLAN
│   ├─ Scale too low → Increase RDC ramp end (0.1->0.2) → PLAN
│   └─ Orientation not optimized → Ensure calcTensorOrientation runs at high-temp phase → GENERATE
│
├─ CDIH violations high?
│   ├─ Scale too low → Increase CDIH ramp (200->400) → PLAN
│   ├─ TALOS/structure mismatch → Loosen threshold (2->5) → PLAN
│   └─ Ramachandran outliers → Add TorsionDB or RAMA potential → GENERATE
│
├─ Ensemble members diverging?
│   ├─ RAPPot tol too loose → Tighten (0.5->0.3) → PLAN
│   ├─ RAPPot scale too low → Increase (100->200) → PLAN
│   ├─ Not pre-refined → Run single-structure pass first → PLAN
│   └─ Too few cooling steps → Increase AnnealIVM steps → PLAN
│
├─ Acceptance rate too low?
│   ├─ accept() too strict → Loosen violation thresholds in accept() → GENERATE
│   ├─ topFraction too small → Increase (0.2->0.3) → GENERATE
│   └─ Structures poor quality → Diagnose which term causes rejection → ANALYZE
│
└─ All metrics acceptable?
    └─ DONE. Present final summary. Suggest running analyze.py for detailed stats.
       Consider: compute average structure, per-residue RMSD, order parameters.
```

### 迭代是正常的

新协议调参通常需 3–5 个周期。每周期应至少改善一项指标。
若改动使情况变差，尝试其他前先回退。一次只改 **一个** 参数。

**起始结构迭代**：每次成功的单结构运行后，识别最佳输出 PDB（最低能量 + 最少违反 +
最佳 Q-factor）并作为下轮的 `initCoords` 输入。这往往是最有效的优化 —
比微调力常数影响更大。**例外：** 200K 纯 RDC — 见原则 4 例外。

**何时分支**：若 2–3 个周期后某参数区间仍不收敛，以不同初始 Da/Rh 或
不同退火 schedule 启动并行探索分支，而非继续在死胡同路径微调。

**何时升级到集合**：仅当单结构精修在多种起始结构的多轮中产生一致、低违反结构
（NOE 违反 < 20，CDIH 违反 < 10，RDC Q < 0.3）后。若单结构模式无法满足这些指标，
集合精修 **不会** 帮助 — 问题在约束集或张量模型，而非构象采样。

**无 NOE 的纯 RDC：** 在 XPLOR 3.8 上集合精修 **不可行**。
AvePot 包裹的 BOND/ANGL/IMPR/VDW 项因 subSim 参数继承失败使能量膨胀约 100×。
先穷尽单结构优化（温度、差异化各介质 RDC 权重）。见
[纯 RDC 的集合注意事项](#ensemble-caveats-for-pure-rdc) 和
`references/pure-rdc-lessons.md` 获取完整调试记录。

---

## 快速参考：常见修复配方

### "NOE violations are high"
```python
# In GENERATE: increase NOE ramp
rampedParams.append(MultRamp(5, 50, "noe.setScale( VALUE )"))  # was (2, 30)
```

### "RDC Q-factor > 0.4"
```python
# In PLAN: adjust tensor Da/Rh
tensor.setDa(18)   # was 14 — try different value
tensor.setRh(0.3)  # was 0.2
# Re-run calcTensorOrientation
```

### "Ensemble members flying apart"
```python
# In GENERATE: tighten RAPPot
potList.append(RAPPot("rap", "name CA or name C or name N", tol=0.3))  # was 0.5
```

### "Script crashes with 'Atom selection returned 0 atoms'"
Check segids in restraint tables match those in PSF/PDB:
```bash
grep -o "segid [A-Z]" restraints/*.tbl | sort -u
grep "SEGI" *.pdb
```

### "SMP: all processes irregular exit" / "SyntaxError with passwd content"
The XPLOR wrapper may feed `/etc/passwd` to child process stdin in SMP mode.
**Fix**: Do not use `-smp`. Run single-threaded:
```bash
xplor -py script.py -quick
```

### "unrecognized option: -i"
The `-i` flag may leak through the XPLOR wrapper into the script's argument parser.
**Fix**: Use positional script name (no `-i`):
```bash
# WRONG: xplor -py -i script.py
# RIGHT: xplor -py script.py
```

---

<a id="pure-rdc-refinement-no-noe-restraints"></a>

## 纯 RDC 精修（无 NOE 约束）

当仅有 RDC 数据（无 NOE 距离约束）时，协议必须与标准 NMR 精修根本不同。
RDC 约束键矢量 **取向** 而非原子 **位置** — 折叠起始结构会解旋，
除非二级结构被显式保护。

完整实验记录（8 次生产运行、集合调试、.sa 输出）见 `references/pure-rdc-lessons.md`。

### 问题

标准退火温度（3000K）下，kT ≈ 6 kcal/mol 超过主链 H 键强度（2–6 kcal/mol）。
有 NOE 距离约束时，结构在冷却时重折叠。**无 NOE 则保持展开。** 单独 HBPot
不足 — 它是统计势，知道残基类型倾向 H 键但不知道 *哪些具体配对* 应配对。

### 协议优化优先级

基于生产运行的定量比较：

| 优先级 | 优化 | 预期收益 | 状态 |
|----------|-------------|:------------:|--------|
| 1 | 降低温度 (500→200K) | CA RMSD: 4→1.3 Å | 已确认 |
| 2 | 按介质差异化 RDC 权重 | bicell RMS −30% | 已确认 |
| 3 | 调整张量 Da/Rh | 边际 (< 0.05 Å) | 边际 |
| 4 | 迭代起始结构 (200K) | 无 | 200K 下无效 |
| 5 | 集合 (N=2, pure RDC) | 负向 | XPLOR 3.8 上不可行 |

### 推荐协议（200K）

折叠起始结构 + 1–2 种对齐介质：

| 参数 | 单介质 | 双介质 | 理由 |
|-----------|:---:|:---:|-----------|
| init_t | 200K | 200K | 低于 H 键熔点 |
| tempStep | 5K | 5K | 双介质折中需更慢冷却 |
| HBPot scale | 2.5 | 2.5 | 统计 H 键支持 |
| Explicit HB restraints | 10→50 (soft) | 10→50 (soft) | 维持特定 register |
| torsionDB | 0.01→0.5 | 0.01→0.5 | Ramachandran 偏置 |
| RDC scale (single) | 0.2→4.0 | — | 单斜坡 |
| RDC scale (under-fit medium) | — | 0.2→6.0 | 对组合模式下违反更高的介质给予更大权重 |
| RDC scale (other medium) | — | 0.2→3.0 | 降低已拟合介质的权重 |
| Repel scale | 0.004→4 | 0.004→6 | 双介质张力需更强 repel |
| High-temp steps | 15000 | 15000 | 延长采样 |
| Cooling steps | 300/temp | 300/temp | 每步充分弛豫 |

**双介质经验法则：** 若某介质 RDC RMS 在组合模式相对单介质模式显著增加，
给予其比例更大的斜坡终点（如 under-fit 用 4.0→6.0，已拟合用 4.0→3.0）。

### 生成显式 H 键约束

从起始 PDB 提取已知二级结构的 O...N 距离：

```python
# Alpha helix: O(i) -> N(i+4) for i in helix_start..helix_end-4
# Beta sheet: inter-strand O...N pairs within 3.5 A
# Write XPLOR NOE table: assign (sel1) (sel2) d d+ d-
```

在精修脚本中加载：
```python
from noePotTools import create_NOEPot
hb_explicit = create_NOEPot("hb_explicit", "hbond_restraints.tbl")
hb_explicit.setPotType("soft")
hb_explicit.setScale(10)
potList.append(hb_explicit)
rampedParams.append(MultRamp(10, 50, "hb_explicit.setScale( VALUE )"))
```

### 验证检查清单

每次运行后验证 **全部** 以下项（不仅是 RDC Q-factor）：

- [ ] CA RMSD to starting structure (Kabsch superposition) — NOT XPLOR fit RMSD
- [ ] Alpha helix H-bonds: O(i) → N(i+4) distances < 3.5 Å
- [ ] Beta sheet H-bonds: inter-strand O···N distances < 3.5 Å
- [ ] Per-residue phi/psi compared to starting (angular difference)
- [ ] RDC Q-factor / RMS per medium
- [ ] Tensor Da/Rh convergence (sign and magnitude)
- [ ] Covalent geometry: BOND < 100, ANGL < 5/residue, IMPR < 5/residue

### XPLOR 注意事项（纯 RDC）

- **NOE table format**: `assign (sel1) (sel2) dist dplus dminus` — NOT d_low d_high force
- **Repel minimum**: protein-4.0 requires `repel >= 1.0` in `initRepel()`
- **StaticRamp strings**: single-line only. Multiline strings cause `IndentationError`
  because `simulationTools.runAction()` calls `exec()` on them.
- **loadPDB vs initCoords**: `loadPDB()` regenerates PSF internally. When PSF already
  exists, use `initStruct()` + `initCoords()` separately to avoid atom name mismatches.
- **Tensor pseudoatoms**: multiple media need unique pseudoatom resids. Use
  `addAxisAtoms(resid=N)` before `create_VarTensor(axis=(segid, N))`.
- **Dihedral sign**: use `math.atan2(sin, cos)` not `atan2(-sin, cos)`. Verify:
  right-handed alpha-helix should show phi ≈ -60°, psi ≈ -45°.
- **averageTopFraction**: with N=2 quick tests and topFraction=0.5, only 1 structure
  appears in the average stats. Both structure PDBs are still written to disk.

---

<a id="ensemble-caveats-for-pure-rdc"></a>

## 纯 RDC 的集合注意事项

标准集合路径（`setEnsembleDa/Rh` + `esim.sync()`，RDC 不在 AvePot 中）
在 XPLOR 3.8 上与自定义 Python 势（RepelPot、torsionDB、HBPot）组合且无 NOE 约束时
**崩溃或失败**。

可行替代模式（来自 `refine2Ex.py`，需 NOE+RDC）不同：

| 设计选择 | xplor-nih Skill 路径 | refine2Ex.py 路径 |
|---------------|:---:|:---:|
| RDC | 不包裹在 AvePot 中 (3.8) | 包裹在 AvePot 中 |
| Tensor | setEnsembleDa/Rh + esim.sync | 两者都不用 |
| Nonbonded | RepelPot | initNBond + AvePot(VDW) |
| RAPPot tol | 0.5 | 10 (很松) |
| torsionDB/HBPot | 不包裹 | 包裹在 AvePot 中 |

对 **XPLOR 3.8 纯 RDC**，无论哪种模式集合都 **不可行**：
集合模式下 `AvePot(XplorPot("BOND"))` 为 API 要求，但 AvePot 的 subSim
在动力学期间不保留力场参数（约 100× 能量膨胀，确认无 C++ 改动无法修复）。决策矩阵：

| 条件 | 集合可行？ |
|-----------|:---:|
| 有 NOE + RDC 约束 | 是 — 遵循 refine2Ex.py 或 GB3 示例 |
| 纯 RDC，无 NOE | XPLOR 3.8 上 **否** |
| fixupCovalentGeom + initNBond | 集合模式中切勿组合 |
| StaticRamp strings | 仅单行 |
| create_VarTensor | 始终从 addAxisAtoms 传入 `axis=` |
| updatePseudoAtoms | setFreedom 之后、torsionTopology 之前 |

---

## XPLOR .sa → 标准 PDB 输出

StructureLoop 之后，能量排序排名出现在 `.sa.stats` 文件 **末尾**。
从那里读取前 N 个结构 — 无需解析单个 `.sa` 文件。

XPLOR `.sa` 文件使用非标准 PDB 格式（链 ID 为空格，segment ID 在 cols 73-76，
无元素列，ANI 伪原子 resid 5000）。为 PyMOL 兼容，对每条 ATOM 行应用：

1. Set chain ID (col 22) to "A"
2. Replace segment ID (cols 73-76) with spaces
3. Set element (cols 77-78) right-justified from atom name
4. Remove ANI pseudoatoms (resid 5000)
5. Copy HELIX/SHEET records from a **standard** RCSB PDB (e.g. `1D3Z.pdb`) —
   NOT from CHARMM-generated PDBs, which also lack secondary structure records

完整输出脚本模式与故障排除表见 `references/pure-rdc-lessons.md`。
