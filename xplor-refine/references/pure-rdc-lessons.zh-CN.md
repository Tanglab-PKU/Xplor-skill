> 中文文档 | [English](pure-rdc-lessons.md)

# XPLOR-NIH 纯 RDC 精修：经验总结

## 核心原则

**RDC 约束的是键矢量取向，而非原子坐标。**
在没有距离约束（NOE）的情况下，折叠的起始结构在退火过程中会解折叠，
除非显式保护二级结构。

## 曾犯的关键错误及修正

### 1. 误报 RMSD
- **错误**：将 XPLOR 的 "fit RMSD"（约 0.09 Å）报告为相对起始结构的 RMSD。
  这是相对*系综平均*的 RMSD，衡量的是精密度而非准确度。
- **正确**：在 Kabsch 叠合到起始结构后计算 RMSD。
  使用 `Bio.PDB.Superimposer` 或等效工具。真实值为 4.08 Å，而非 0.09。

### 2. Phi/Psi ≠ 二级结构
- **错误**：通过检查 phi/psi 是否落在 Ramachandran α/β 区域来分类二级结构。
  在螺旋氢键实际已断裂时，仍声称"二级结构得以维持"。
- **正确**：DSSP/PyMOL 通过**氢键模式**分配二级结构。
  螺旋可以在残基仍位于 Ramachandran α 区域的同时解旋（失去 i→i+4 氢键）。
  应始终直接检查氢键距离：
  O(i) → N(i+4) 应 < 3.5 Å 才构成 α 螺旋。

### 3. HBPot 不够用
- **错误**：假设 `HBPot`（统计氢键势）在退火过程中能维持二级结构。
- **正确**：HBPot 知道 X 型残基倾向于形成氢键，但不知道
  *哪些特定残基对*应该配对。500K 以上的 RDC 力可以将链拉出正确 register。
  **为已知二级结构元件中的 O...N 对添加显式 NOE 型距离约束。**

### 4. 折叠起始结构的温度选择
- **错误**：对预折叠的晶体结构使用 3000K（标准 de novo 方案）。
  这会破坏氢键（3000K 时 kT ≈ 6 kcal/mol，而氢键强度为 2–6 kcal/mol）。
- **正确**：精修已有折叠结构时，使用 **500K** 或更低温度。
  500K 时 kT ≈ 1 kcal/mol，不足以破坏主链氢键，但足以进行局部肽平面调整。

### 5. 二面角符号约定
- **错误**：使用 `math.atan2(-sin, cos)` 计算二面角，导致所有 phi/psi 符号翻转。
- **正确**：标准约定为 `math.atan2(sin, cos)`。对照
  `Bio.PDB.vectors.calc_dihedral` 或已知结构验证（α 螺旋应有 phi ≈ -60°，psi ≈ -45°）。

## XPLOR 特定技术说明

### 多介质 RDC 表
- 每个 VarTensor 需要唯一的伪原子。在 `create_VarTensor(name, axis=("A", N))` 之前
  使用 `addAxisAtoms(resid=N, segid="A")`。
- 若所有 RDC 表均使用 `resid 5000`，将其中一个改为 `resid 5001` 等。
- RDC 表中的 tensor 伪原子 resid 必须与 VarTensor axis 一致。

### NOE/距离约束表格式
```
assign (sel1) (sel2) distance dplus dminus
```
**不是** `d_low d_high force`。力常数通过 PotList 中的 `setScale()` 设置，
而非写在表文件中。

### PSF + 坐标加载
- `protocol.loadPDB()` 会在内部重新生成 PSF → 可能与已有 PSF 产生原子名不匹配。
- 当 PSF 已存在时，应分别使用 `protocol.initStruct("file.psf")` + `protocol.initCoords("file.pdb")`。

### Repel 值
- `initRepel(repel=0.8)` 在 protein-4.0 参数下会失败。最小 repel ≈ 1.0，
  标准值为 1.2。

### StaticRamp 字符串格式
- 仅支持单行字符串。缩进的多行字符串在 `simulationTools.runAction()` 内部调用 `exec()` 时会引发 `IndentationError`。

### StructureLoop 统计量
- `averageTopFraction=0.5` 表示仅对最优 50% 的结构取平均。
  N=2 的快速测试中，平均统计量里只会出现 1 个结构。
- `fit RMSD` = 拟合原子相对系综平均的 RMSD（精密度）。
- `comparison RMSD` = 比较原子相对系综平均的 RMSD。
- 两者均不是相对起始结构的 RMSD。

## 推荐的纯 RDC 方案

对于折叠的起始结构（例如晶体结构）：

| 参数 | 值 | 理由 |
|------|-----|------|
| init_t | 500K | 低于氢键熔点 |
| HBPot scale | 2.5 | 统计氢键支持 |
| Explicit HB restraints | scale 10→50 | 维持特定 register |
| torsionDB | 0.01→0.5 | 维持 Ramachandran 而不锁死 |
| RDC scale | 0.2→4.0 | 驱动局部调整 |
| Repel scale | 0.004→4 | 标准值 |
| High-temp steps | 10000-15000 | 低温下延长采样 |
| Cooling steps | 200-300/temp | 缓慢弛豫 |

## 结构验证检查清单

- [ ] Kabsch 叠合后相对起始结构的 CA RMSD
- [ ] α 螺旋氢键：O(i) → N(i+4) 距离 < 3.5 Å
- [ ] β 折叠氢键：链间 O...N 距离 < 3.5 Å
- [ ] 逐残基 phi/psi 与起始结构比较（角差）
- [ ] 各介质的 RDC Q-factor
- [ ] Tensor Da/Rh 收敛（符号与量级）
- [ ] 共价几何：BOND < 100，ANGL < 5/residue，IMPR < 5/residue

---

## 温度选择：定量证据

温度是折叠起始结构纯 RDC 精修中的**主导变量**——
其影响远大于 tensor 参数调优。

| 方案 | 温度 | 介质 | CA RMSD (Å) | TOTAL energy | BOND | ANGL |
|------|------|--------|:------:|:------:|:------:|:------:|
| refine_pf1 | 500K | Pf1 | 3.98 | 761 | 2.07 | 31.8 |
| refine_pf1_t200 | 200K | Pf1 | 1.64 | 657 | 1.60 | 28.7 |
| refine_bicell | 500K | Bicelle | 3.92 | 732 | 1.78 | 29.9 |
| refine_bicell_t200 | 200K | Bicelle | 1.28 | 640 | **1.25** | **26.4** |
| refine_bicell_da15 | 200K | Bicelle (Da=-15) | 1.24 | 643 | 1.32 | 26.4 |

单介质 500K 时，结构漂移约 4 Å——仅靠 RDC 无法重建二级结构，结构会解折叠。
500K 联合运行（Pf1+bicelle）能维持 1.85 Å，仅因两个 tensor 相互约束。

200K 时 kT ≈ 0.4 kcal/mol，低于主链氢键强度（2–6 kcal/mol），
但足以进行局部肽平面调整。**200K 是折叠起始结构纯 RDC 精修的最优退火温度。**

温度调优主导参数调优：将 Da 从 -9.8 改为 -15 仅使 CA RMSD 降低 0.04 Å（1.28→1.24），
而 500K→200K 改善了 2.64 Å（3.92→1.28）。

## 多介质 RDC 张力

同时使用两种对齐介质时，其 tensor 会将结构拉向不同方向，
产生**真实的物理张力**：

| 指标 | Bicell only (200K) | Pf1 only (200K) | Comb uniform (200K) | Comb diff (200K) |
|------|:------:|:------:|:------:|:------:|
| CA RMSD | 1.28 | 1.64 | **1.09** | **1.09** |
| TOTAL energy | 640 | 657 | 687 | 691 |
| Bicelle RDC RMS | 0.055 Hz | — | 0.124 Hz | 0.087 Hz |
| Pf1 RDC RMS | — | 0.035 Hz | 0.050 Hz | 0.065 Hz |
| repel | 7.3 | 5.3 | 12.7 | 12.0 |
| BOND | 1.25 | 1.60 | 2.45 | 3.33 |

统一 RDC 权重（两介质均 ramp 0.2→4.0）下，bicelle RDC RMS 从
0.055 Hz（单介质）增至 0.124 Hz（联合），增幅超过一倍。
Pf1 RDC RMS 也上升但幅度较小（0.035→0.050 Hz）。这种不对称表明
在统一方案中 **bicelle 权重偏低**。

联合运行的**能量更差但 CA RMSD 更好**——冲突 RDC 介质之间的折中
使结构更接近起始坐标。这种张力不是方案缺陷，而是反映真实实验约束
朝不同方向拉扯。

**不要**将联合运行更高的能量解读为方案失败。应始终结合 RMSD + 氢键完整性 + 能量评估，
而非只看能量。

### 差异化 RDC 权重——实验验证

给 bicelle 更强 ramp（0.2→6.0），Pf1 更弱 ramp（0.2→3.0）：

| 指标 | Uniform (bic=4.0, pf1=4.0) | Differentiated (bic=6.0, pf1=3.0) |
|------|:------:|:------:|
| RDC total RMS | 0.099 Hz | **0.082 Hz** (−17%) |
| Bicelle RDC RMS | 0.124 Hz | **0.087 Hz** (−30%) |
| Pf1 RDC RMS | 0.050 Hz | 0.065 Hz (+30%, still low) |
| CA RMSD | 1.088 Å | 1.094 Å (identical) |
| BOND | 2.45 | 3.33 |
| repel | 12.7 | 12.0 |
| α-helix broken | 3/12 | 3/12 |

差异化加权是联合介质纯 RDC 精修中最有效的单一优化。
bicelle RDC 拟合 30% 的改善以 BOND/ANGL 能量略升为代价——
为更好符合实验数据，这是可接受的权衡。

**经验法则**：若某介质在联合模式下的 RDC RMS 相对单介质模式显著升高，
应给予其成比例更大的 ramp 终点。可从 1.5× 比例起步
（例如欠拟合介质 4.0→6.0，已拟合介质 4.0→3.0），再据此调整。

## 结构评估：三大陷阱

### 陷阱 1：XPLOR 的 "fit RMSD" 衡量精密度，而非准确度

XPLOR 的 `StructureLoop` 报告 fit RMSD（相对系综平均）和 comparison RMSD，
通常为 0.05–0.15 Å。这些衡量系综聚类紧密度，
**不是**结构相对起始坐标移动了多少。应单独用 Kabsch 叠合计算相对起始结构的 CA RMSD：

```python
from Bio.PDB import PDBParser, Superimposer
parser = PDBParser(QUIET=True)
start = parser.get_structure('start', 'input/start.pdb')
ref   = parser.get_structure('ref', 'output/ave.pdb')
start_ca = sorted([a for a in start.get_atoms() if a.get_name()=='CA'], key=lambda a: a.get_parent().get_id()[1])
ref_ca   = sorted([a for a in ref.get_atoms()   if a.get_name()=='CA'], key=lambda a: a.get_parent().get_id()[1])
sup = Superimposer()
sup.set_atoms(start_ca, ref_ca)
sup.apply(ref.get_atoms())
print('CA RMSD: %.3f A' % sup.rms)
```

### 陷阱 2：phi/psi ≠ 二级结构

残基可仍位于 Ramachandran α 区域，而螺旋氢键 register 已断裂。
DSSP 和 PyMOL 按主链氢键模式（α 螺旋为 O(i)···N(i+4)）分配二级结构，
而非按 phi/psi 角。应始终直接检查氢键距离：

```python
for i in range(helix_start, helix_end - 4):
    d = distance(O(i), N(i+4))
    if d > 3.5:  # BROKEN — helix unwound at this register
```

在泛素中，α 螺旋 C 端帽（残基 32–34）在纯 RDC 精修中 consistently 解旋——
这是缺乏螺旋末端 NOE 约束的真实效应，而非方案错误。

### 陷阱 3：仅凭能量无法判断哪个方案最优

更低的 TOTAL energy **并不**保证更好的结构质量。联合 Pf1+bicell 运行
TOTAL=687（差于 bicell-only 的 640），但 CA RMSD=1.09 Å（优于 bicell-only 的 1.28 Å）。
多介质张力会抬高能量项（torsionDB、repel），同时实际改善结构准确度。

**三指标评估**：RMSD + 氢键完整性 + 能量——永远不要只看能量。

## 方案优化优先级

基于 8 次生产运行（各 100 个结构）的定量比较，
以及受控迭代与系综实验：

| 优先级 | 优化项 | 预期收益 | 状态 |
|--------|--------|:--------:|------|
| 1 | 降低温度（500→200K） | CA RMSD: 4→1.3 Å | **已确认** |
| 2 | 按介质差异化 RDC 权重 | bicell RMS −30%，total RMS −17% | **已确认** |
| 3 | 调 tensor Da/Rh | 边际（< 0.05 Å） | 已确认边际 |
| 4 | 迭代起始结构（200K） | **无** | 已确认无效 |
| 5 | 系综（N=2，纯 RDC） | **负面**——破坏结构 | **不可行**（XPLOR 3.8） |

**迭代起始结构**（xplor-refine 原则 #4）在 200K **无效**。
以最优 comb_t200 结构（TOTAL=655）为 round 2 起点，统计结果与 round 1 几乎相同
（TOTAL=689 vs 687，在 ±18 标准差内），且 **CA RMSD 更差**（1.58 vs 1.09 Å）。
200K 下结构已处于局部平衡——从邻近点重启会收敛回同一 basin。
高退火温度（如 3000K）下每轮会重新折叠并探索新构象空间，迭代才有效。
200K 下迭代只是对同一分布重新采样。

**Tensor 参数调优是最弱杠杆**——bicelle Da 从 -9.8 改为 -15
仅改善 CA RMSD 0.04 Å（1.28→1.24），能量无显著改善。
Da/Rh 按文献值校准一次即可，重点放在温度与各介质 RDC 权重。

## 何时不应使用系综精修

以下情况**不适合**系综精修（N>1）：
- 单结构方案尚未收敛（xplor-refine 原则 #1）
- 问题是对齐介质之间的张力（系综增加拷贝但不解决测量冲突）
- 无 NOE 距离约束（RAPPot 是防止成员发散的唯一空间约束；
  无 NOE 时 RAPPot tol 必须很松，系综在功能上等价于独立单结构运行）

纯 RDC 精修中，在考虑系综前应穷尽单结构迭代与差异化介质加权。

## 系综精修：完整调试记录

### 阶段 1：xplor-nih Skill 路径（setEnsembleDa/esim.sync）——失败

最初尝试遵循 xplor-nih skill 文档：`setEnsembleDa(1)`、
`setEnsembleRh(1)`、`esim.sync()`，RDC **未**包在 AvePot 中。结果：

| 测试 | 条件 | 结果 |
|------|------|------|
| Minimal (all pots, tensorPots, RepelPot, 1 struct) | 无系综配置 | OK |
| + 2 structures | 无系综配置 | **core dump** |
| + `esim.sync()` only | 1 struct | OK |
| + `setEnsembleDa/Rh(1)` + esim.sync() | 1 struct | **core dump** |
| + VDW instead of RepelPot | 1 struct | **core dump** |
| + initNBond instead of RepelPot | 1 struct | **core dump** |

`setEnsembleDa/Rh` + `esim.sync()` 路径与本服务器上的自定义 Python 势
（RepelPot、torsionDB、HBPot）不兼容。GB3 系综示例能工作是因为
**仅**使用标准 XPLOR 项 + NOE 约束。

### 阶段 2：可行模式（来自 refine2Ex.py）——成功

可行系综脚本（`/smb/liyh/MD/Xplor/refine2Ex.py`）采用
**完全不同**的模式。该方案运行 32 个结构、N=2、NOE+RDC+CDIH+HBDA 约束，无崩溃：

| 设计选择 | xplor-nih Skill 路径 | refine2Ex.py 路径 |
|----------|:---:|:---:|
| RDC | 不包在 AvePot 中 | **包在 AvePot 中** |
| Tensor | setEnsembleDa/Rh + esim.sync | **均不使用** |
| Nonbonded | RepelPot | **initNBond + AvePot(VDW)** |
| RAPPot tol | 0.5 | **10**（非常宽松） |
| esim.setAveType | default | **'sum'** |
| torsionDB/HBPot | 未包装 | **包在 AvePot 中** |
| tensorPots | 必需 | **不使用** |
| esim.setWeights | 必需 | **不调用** |

### 阶段 3：发现并修复的五个 Bug

将 refine2Ex.py 模式适配到 UbWT 纯 RDC 时，暴露出五个 silent bug，
均产生 `.crash` 后缀 PDB 与 "no acceptable structures"：

**Bug 1：多行 StaticRamp → IndentationError**
```python
# WRONG — multiline string causes exec() IndentationError
highTempParams.append(StaticRamp("""
for medium in media.values():
    calcTensorOrientation(medium)
"""))

# RIGHT — single line only
highTempParams.append(StaticRamp(
    "for medium in media.values(): calcTensorOrientation(medium)"))
```
因 `simulationTools.runAction()` 对 StaticRamp 字符串调用 `exec()`，
全部 100 个结构 silent 崩溃并带 `.crash` 后缀。

**Bug 2：fixupCovalentGeom + initNBond 冲突 → singular D matrix**
```python
# WRONG — fixupCovalentGeom(useVDW=1) duplicates VDW params,
# then initNBond fails with "singular D matrix. Bad topology?"
protocol.fixupCovalentGeom(maxIters=100, useVDW=1)
# ...later...
protocol.initNBond(repel=1.2)

# RIGHT — ensemble mode: skip fixupCovalentGeom entirely
protocol.initNBond(repel=1.2)  # handles VDW setup internally
```

**Bug 3：create_VarTensor 无 axis → singular D matrix**
```python
# WRONG — missing axis causes topology failure in ensemble mode
tensor = create_VarTensor("bicell")

# RIGHT — always pass axis from addAxisAtoms
tensor = create_VarTensor("bicell", axis=("A", 5000))
```

**Bug 4：updatePseudoAtoms 位置错误 → singular D matrix**
```python
# WRONG — called before tensor orientation / IVM setup
protocol.massSetup()
protocol.updatePseudoAtoms()
# ... tensor orientation ...
dyn = IVM()
protocol.torsionTopology(dyn)

# RIGHT — called AFTER setFreedom, RIGHT BEFORE torsionTopology
protocol.massSetup()
# ... tensor orientation ...
dyn = IVM()
for m in media.values():
    m.setFreedom("varyDa, varyRh")
protocol.updatePseudoAtoms()
protocol.torsionTopology(dyn)
```

**Bug 5：AvePot 包装的势与 averageAccept 不兼容**
StructureLoop 默认 accept 函数在势被 AvePot 包装时会拒绝所有结构
（违规计数与未包装时不同）。`averageAccept` 参数在 writeStructure 路径中似乎被忽略。
解决：移除 `averageAccept` 与 `averageTopFraction`，使用与 refine2Ex.py 一致的最小 StructureLoop 参数。

### 阶段 4：力常数必须重新调优

五个 bug 全部修复后，系综方案可运行 100 个结构零崩溃。
但单结构力常数对系综模式完全错误：

| 指标 | bicell_t200 (single) | ens_v2 (200K) |
|------|:------:|:------:|
| TOTAL | 640 | **133,451** |
| BOND | 1.25 | 49,502 |
| ANGL | 26.4 | 13,400 |
| RDC RMS | 0.20 Hz | **6.01 Hz** |
| CA RMSD | 1.28 Å | **2.53 Å** |
| α-helix H-bonds | 3/12 broken | **11/12 broken** |

AvePot 包装从根本上改变有效力标度。单结构可用的 RDC ramp（0.2→2.0）
比系综参考（refine2Ex 用 0.001→0.1）强约 200×。
VDW、BOND、ANGL 项被放大 100–1000×。**系综模式下每个力常数都必须从零重调**——
这是数周实验 campaign，而非单次参数改动。

### 阶段 5：系综选择性破坏非局部结构

200K 系综 v2 平均结构分析显示：

```
Alpha-helix (local i→i+4):
  O(23)→N(27): 3.64 Å  ← uniformly stretched ~1Å, still recognizable
  C-cap (32-34): 8-12 Å  ← broken (same as single-structure)

Beta-sheet (non-local inter-strand):
  beta1-beta5 (seq distance ~60):  5-21 Å  ← destroyed
  beta2-beta3 (seq distance ~30): 17-22 Å  ← completely destroyed
  beta3-beta4 (seq distance 3):    3-4 Å   ← preserved!
```

局部结构得以保留（共价链约束），非局部结构失败（ distant 片段间无约束）。
RAPPot tol=10 过松，无法维持链间 register。需要 12–15 条显式 β 氢键约束。

### 阶段 6：参数对齐实验——AvePot 才是问题

为隔离能量膨胀来自系综机制（AvePot）还是不同非系综参数（RDC ramp、步数等），
将错位参数校正为与 bicell_t200 一致：

| 参数 | ens_v2 (misaligned) | ens_aligned (matching bicell_t200) |
|------|:---:|:---:|
| RDC ramp end | 2.0 | **4.0** |
| High-T steps | 5000 | **15000** |
| Cooling steps | 200 | **300** |
| calcTensor in rampedParams | No | **Yes** |
| dyn.setETolerance | No | **Yes** |

结果：TOTAL 从 133,451 增至 **143,423**。对齐非系综参数反而**更差**。
100× 能量放大 definitively 由 AvePot 包装引起，而非采样参数。

### 阶段 7：最小 AvePot 实验——API 硬限制

尝试物理上合理的设计：仅 RDC 用 AvePot，其余项 bare（同单结构）。脚本初始化失败：

```
SystemError: XplorPot::XplorPot: requires an XplorSimulation.
```

系综模式下无法直接创建 `XplorPot("BOND")`，因其需要系综感知仿真上下文。
系综模式下创建标准 XPLOR 项的唯一方式是 `AvePot(XplorPot, "BOND")`。
各 term 必需的 AvePot 包装：

| 项 | 必须 AvePot? | 原因 |
|------|:---:|------|
| BOND/ANGL/IMPR | **Yes** | API 硬性要求 |
| VDW | **Yes** | RepelPot 崩溃；initNBond 需要 AvePot |
| RDC | Optional | 系综平均需要 |
| torsionDB/HBPot/hb_explicit | No | 自行创建上下文 |
| RAPPot | No | 原生系综支持 |

### 根因（已确认）：AvePot subSim 缺少力场参数

100× 能量膨胀 definitively 追溯到 AvePot 内部 subSim 未继承力场参数。证据链：

**1. AvePot 构造函数在 bare subSim 中创建 XplorPot：**
```python
# avePot.py, line 26-35
subSim = sim.subSim()                           # fresh Simulation object
pot = args[0](*args[1:] + (subSim,))            # XplorPot binds to subSim
```

**2. `esim.members(0)` ≠ `esim.subSim()`——不同对象：**
```python
type(esim.members(0))     # EnsembleMemberSimulation
type(esim.subSim())       # Simulation — completely different!
esim.members(0) is esim.subSim()  # False
```

**3. 参数传播在隔离测试中有效，动力学中无效。**
诊断：`protocol.initParams("protein", simulation=esim.members(0))`
在 AvePot 创建**之前** → BOND=1.16，ANGL=28.25，IMPR=2.86（正确！）。
但在 structLoopAction 中 calcEnergy **之前**同样调用 → BOND=45,312（仍约 40,000×）。
动力学/最小化步骤永久破坏 subSim 参数状态。

**4. 重传播位置与方法均无法修复：**
- 初始化时（AvePot 创建前）：隔离有效，动力学后丢失
- structLoopAction 入口（动力学前）：动力学后丢失
- writeStructure 时（动力学后、calcEnergy 前）：参数已加载但势忽略它们
- `.subSim()` vs `.members(0)`：均无法 survive 动力学循环
- `initParams` + `initNBond` 组合：无改善

**结论**：XPLOR 3.8 系综架构对 AvePot 包装的 XplorPot 使用 bare `Simulation` 子对象。
参数可在创建时加载到 subSim，但动力学引擎会覆盖或 invalidate 参数状态。
修复需修改 XPLOR C++ 层，使 ensemble subSim 正确继承参数库。

### AveType 参考

`setAveType()` 是可观测势（RDC、NOE、PRE）的 per-pot 方法，
**不是** AvePot 包装能量项的全局设置。能量项始终使用
`E = Σ w_i × E_i`（成员加权求和）。

| AveType | 含义 | 使用者 |
|---------|---------|---------|
| `sum` | Σ w_i × calc_i | RDC (default), NOE |
| `ave` / `average` | 成员均值 | NOE |
| `pairwise` | 成对 | RDC |
| `center` | 中心位置 | EEFx, NOE |
| `shortest` / `closest` | 最小距离 | NOE |
| `r-6` | r⁻⁶ 加权 | PRE |

默认系综权重（未设置）可能为 `[1.0, 1.0]`，在 subSim 参数问题之前
就已使 AvePot 包装项能量加倍。

### 系综决策矩阵

| 条件 | 系综可行? |
|------|:---:|
| 有 NOE + RDC 约束 | **是** — 遵循 refine2Ex.py 模式（initParams 正确传播，因 NOE 势使用不同 subSim 路径） |
| 纯 RDC，无 NOE | **否** — AvePot 在无参数的 subSim 中包装 BOND/ANGL/IMPR/VDW；100× 能量膨胀已确认无 C++ 修改无法修复 |
| XPLOR 版本 | 仅测试 3.8；subSim 参数继承为框架级设计问题 |
| RAPPot tol | 纯 RDC 使用 **10** |
| StaticRamp 字符串 | **仅单行** — 多行 → IndentationError → .crash |
| fixupCovalentGeom + initNBond | 系综模式下 **切勿组合** |
| tensor axis | **始终向 create_VarTensor 传入 axis=** |
| updatePseudoAtoms | **在 setFreedom 之后、torsionTopology 之前** |
| 系综中 bare XplorPot | **不可能** — API 要求 AvePot 包装 |
| 对齐非系综参数 | **无帮助** — 能量膨胀在 subSim 层面 |
| subSim 上 `protocol.initParams` | **隔离有效、动力学中失败** — 加载的参数无法保留 |

## 更新的纯 RDC 方案（200K）

对来自 1–2 种对齐介质的 RDC 数据、折叠起始结构：

| 参数 | 单介质 | 双介质 | 理由 |
|------|:---:|:---:|-----------|
| init_t | 200K | 200K | 低于氢键熔点 |
| tempStep | 5K | 5K | 双介质折中需更慢冷却 |
| HBPot scale | 2.5 | 2.5 | 统计氢键支持 |
| Explicit HB restraints | 10→50 (soft) | 10→50 (soft) | 维持特定 register |
| torsionDB | 0.01→0.5 | 0.01→0.5 | Ramachandran 偏置 |
| RDC scale (single) | 0.2→4.0 | — | 单 ramp |
| RDC scale (media with more violations) | — | 0.2→6.0 | 差异化：欠拟合介质加大权重 |
| RDC scale (other medium) | — | 0.2→3.0 | 已拟合介质降低权重 |
| Repel scale | 0.004→4 | 0.004→6 | 双介质张力需更强 repel |
| High-temp steps | 15000 | 15000 | 延长采样 |
| Cooling steps | 300/temp | 300/temp | 每步充分弛豫 |

### Round 2 迭代——实验结果

受控迭代实验：最优 comb_t200 结构（#48，TOTAL=655，fitRMS=0.53Å）
作为 `initCoords`，其余 200K 方案相同（仅随机种子不同）。

| 指标 | comb_t200 (R1) | comb_t200_iter2 (R2) | Δ |
|------|:------:|:------:|:--|
| CA RMSD | **1.088 Å** | 1.579 Å | +0.49 |
| TOTAL | 687.40 ± 17.96 | 689.09 ± 17.25 | +1.69 (ns) |
| bicell RDC RMS | 0.98 | 0.92 | −0.06 |
| pf1 RDC RMS | 0.13 | 0.12 | −0.01 |
| BOND | 2.45 | 2.70 | +0.25 |
| repel | 12.73 | 12.62 | −0.11 |
| α-helix broken | 3/8 | 3/8 | same |

Round 2 **无系统性改善**。TOTAL 差（+1.69）在一个标准差（~18）内。
CA RMSD 变差（1.09→1.58 Å）暗示 round-2 起点可能是 outlier，弛豫回系综均值。
bicelle RDC RMS 边际改善（0.98→0.92 Hz）但在噪声范围内。

**要点**：200K 下 round 1 后结构已在局部平衡。相同方案迭代只是对同一 energy basin 重新采样。
要超越 200K 平衡，应改变约束条件（各介质 RDC 权重、repel 强度），
而非起始坐标。

---

## XPLOR .sa → 多结构 PDB 输出

### 查找按能量排序的结构

StructureLoop 运行后，一个 `.sa.stats` 文件含排序。排序表在文件**末尾**：

```
                                     sort        fit      comparison
Filename:                           energy       RMSD       RMSD
prod_xxx/refine_xxx_15.sa       29.89      1.083      1.656
prod_xxx/refine_xxx_41.sa       32.43      1.713      2.045
...
```

- `sort energy` = BOND + ANGL + IMPR + rdcs（用于排序的项）
- 直接从该表读取 top N——无需解析 100 个单独 .sa 文件

### 源 .sa 文件格式

XPLOR .sa 文件使用非标准 PDB 格式：
- **Chain ID (col 22)**：空格（非 "A"）
- **Segment ID (cols 73-76)**："A   "（XPLOR 段标识，**不是** chain）
- **Element (cols 77-78)**：空格（未填充）
- resid 5000 的 ANI 伪原子：X、Y、Z、OO、OO2、PA1、PA2

### 标准 PDB 输出必需修正

以下修正对 PyMOL 兼容性**均为 mandatory**：

| # | 修正 | 原因 |
|---|-----|-----|
| 1 | 将 chain ID (col 22) 设为 "A" | HELIX/SHEET 记录引用 chain A；不匹配 → 无法显示二级结构 |
| 2 | 将 segment ID (cols 73-76) 替换为空格 | XPLOR segment "A   " 不是 chain；保留会错位 element 列 |
| 3 | 将 element (cols 77-78) 右对齐 | 标准 PDB 要求；由原子名推导：首字符（若首位为数字则取第二字符） |
| 4 | 移除 ANI 伪原子 (resid 5000) | 对齐 tensor 伪影，非真实原子 |
| 5 | 从**标准** PDB 条目复制 HELIX/SHEET（如 RCSB `1D3Z.pdb`） | XPLOR `.sa` 与 CHARMM 生成 PDB 均无二级结构记录。**不要**从 CHARMM PDB（如 `1d3z_1_charmm.pdb`）取——同样无 HELIX/SHEET。 |

### 元素列推导

```python
def elem_from_name(atom_name):
    name = atom_name.strip()
    if not name:
        return ' '
    if name[0].isdigit():
        return name[1] if len(name) > 1 else name[0]
    return name[0]
```

### 正确列格式

```python
# cols 1-72: keep from XPLOR .sa line (sets chain ID at col 21 to 'A')
# cols 73-76: 4 spaces (overwrite XPLOR segment ID)
# cols 77-78: element, right-justified
# cols 79-80: 2 spaces (charge)
line = line[:21] + 'A' + line[22:]              # fix chain ID
line = line[:72] + "    " + f"{elem:>2s}" + "  "  # fix segment + element
```

### 完整输出脚本模式

```python
# 1. Read ranking from .sa.stats
TOP10_IDS = [15, 41, 73, 87, 49, 72, 38, 0, 8, 95]  # parsed from stats

# 2. Read each .sa file, filter ANI atoms
for sid in TOP10_IDS:
    with open(f"refine_xxx_{sid}.sa") as f:
        for line in f:
            if line.startswith('ATOM'):
                if 'ANI' in line[17:20] or '5000' in line[22:26]:
                    continue  # skip ANI pseudoatoms
                atoms.append(line.rstrip())

# 3. Write multi-model PDB
#   - REMARK header from lowest-energy structure
#   - HELIX/SHEET records from standard PDB entry (e.g., RCSB 1D3Z.pdb), NOT CHARMM PDB
#   - MODEL/ENDMDL for each structure
#   - Each ATOM line with chain=A, element column set
#   - File ends with "END"

# 4. Average structure
#   - Arithmetic mean of x,y,z across selected structures (per-atom)
#   - Same format fixes as multi-model output
#   - Single structure (no MODEL/ENDMDL)
```

### 故障排查

| 症状 | 根因 | 修复 |
|------|------|------|
| PyMOL 全为 coil，无螺旋/折叠 | chain ID (col 22) 为空格但 HELIX/SHEET 引用 chain A | 将 col 22 设为 "A" |
| chain=A 仍全为 coil | **完全没有 HELIX/SHEET 记录** — CHARMM PDB（如 `1d3z_1_charmm.pdb`）与 XPLOR `.sa` 均无二级结构记录 | 从标准 PDB（如 RCSB `1D3Z.pdb`）复制 HELIX/SHEET。同一蛋白可共用二级结构注释。 |
| 添加 HELIX/SHEET 后仍无二级结构 | HELIX/SHEET 残基名与原子不匹配（如 HIS vs HSD） | 核对参考与 .sa 的 resName 一致性；若不同，写入前重映射 |
| Element 列错位/位置错误 | cols 73-76 的 XPLOR segment ID "A" 未移除 | 基准用 `line[:72]` 而非 `line[:76]` |
| 输出含 ANI 伪原子 | 未过滤 resid 5000 | 跳过含 `'ANI' in line[17:20]` 的行 |

**重要**：HELIX/SHEET 记录应放在 REMARK 头**之后**、第一个 MODEL/ATOM **之前**。
多模型 PDB 中它们只出现一次（MODEL 1 之前），不逐 model 重复。
平均结构中它们出现在 ATOM 行之前一次。
