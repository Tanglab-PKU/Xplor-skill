---
name: xplor-nih
description: >
  运行 XPLOR-NIH NMR 结构精修。当用户要求运行 XPLOR、精修结构、进行模拟退火、
  系综精修、设置 NOE/RDC/二面角约束、编写或调试 XPLOR Python 脚本，或分析
  精修输出（违规、能量、收敛）时触发。
  也可在以下关键词时触发："xplor"、"refinement"、"structure calculation"、
  "torsion dynamics"、"NMR structure"、"PSF"、"alignment tensor"、
  "StructureLoop"、"AnnealIVM"、"AvePot"、"EnsembleSimulation"、
  "精修"、"结构计算"、"模拟退火"、"系综精修"、"NMR 结构"、"对齐张量"、
  "扭转动力学"、"约束"。
allowed-tools: Read, Write, Edit, Bash, Grep, Glob, WebSearch
argument-hint: "[script.py] [--quick] [--smp N]"
---

> 中文文档 | [English](SKILL.md)

# XPLOR-NIH 结构精修

将 `XPLOR_DIR` 设置为你的 XPLOR-NIH 安装路径。可执行文件位于
`$XPLOR_DIR/bin/xplor`。若未设置该变量，请将下方示例中的路径
更新为与你的安装一致。

## 环境

运行前，设置库路径：

```bash
export LD_LIBRARY_PATH=$XPLOR_DIR/bin.Linux_x86_64/xlibs:$LD_LIBRARY_PATH
```

验证是否可访问：

```bash
$XPLOR_DIR/bin/xplor --version
```

## 执行

```bash
xplor -py script.py -quick       # quick test: 2 structures
xplor -py script.py              # full run: 100 structures
xplor -py -smp N script.py       # with SMP parallel (N CPUs)
```

| Flag | Purpose |
|------|---------|
| `-py` | Python scripting mode (always use this) |
| `-smp N` | SMP parallel, N CPUs (typically 8). May not work on all servers. |
| `-o output.out` | Log output file |
| `-quick` | Passed to script; typically limits to 2 test structures |

**注意**：在某些系统上，`-i` 标志会穿透 XPLOR 包装器进入
脚本的参数解析器。若出现 "unrecognized option: -i"，请使用
位置参数形式的脚本名（`xplor -py script.py`），而非 `xplor -py -i script.py`。

## 项目布局

典型的 XPLOR-NIH 项目目录：

```
my-refinement/
├── refine.py                     # Single-structure refinement script
├── refine_ensemble.py            # Ensemble refinement script
├── analyze.py                    # Post-run analysis
├── input/
│   ├── psf/                      # PSF topology files
│   ├── pdb/                      # Starting PDB coordinates
│   └── restraints/               # NOE, RDC, HBDA, TALOS tables
├── toppar/ -> $XPLOR_DIR/toppar  # Symlink to parameter files
└── out/                          # Output directory
```

## XPLOR Python 脚本模式

### 1. 初始化

```python
import protocol
from xplorPot import XplorPot
from potList import PotList
from ivm import IVM
from varTensorTools import create_VarTensor, calcTensorOrientation
from rdcPotTools import create_RDCPot, scale_toNH
from noePotTools import create_NOEPot
from torsionDBPotTools import create_TorsionDBPot
from dihedralPotTools import create_DihedralPot
from gyrPotTools import create_GyrPot
from repelPotTools import create_RepelPot, initRepel
from simulationTools import (
    MultRamp, StaticRamp, InitialParams, FinalParams,
    AnnealIVM, StructureLoop,
)

protocol.initRandomSeed(322335)
```

### 2. 加载参数、拓扑、坐标

```python
protocol.initParams("toppar/protein-3.2.par")
protocol.initStruct(["input/psf/chainA.psf", "input/psf/chainB.psf"])
protocol.loadPDB("input/pdb/start.pdb", deleteUnknownAtoms=True)
protocol.fixupCovalentGeom(maxIters=100, useVDW=1)
```

`$XPLOR_DIR/toppar/` 中可用的参数文件：
- `protein-3.2.par` / `protein-3.2.top` — standard (latest)
- `protein-4.0.par` / `protein-4.0.top` — updated
- `protein-1.0.par` — older, compatible with GB3 examples
- `nucleic-*.par` / `nucleic-*.top` — DNA/RNA

### 3. PotList 与约束

构建 `potList = PotList()` 并填充：

| Term | Creation | Typical Scale | Notes |
|------|----------|---------------|-------|
| NOE | `create_NOEPot(name, file)` | ramp to 30 | Use `setPotType("soft")` |
| RDC | `create_RDCPot(label, file, tensor)` | ramp to 0.1 | Call `scale_toNH(rdc)` after creation |
| Dihedral | `protocol.initDihedrals(file)` -> `XplorPot("CDIH")` | 200 | TALOS-derived |
| HBDA/HBDB | `protocol.initHBDA(file)` + `XplorPot("HBDA")` | 500 | H-bond donor/acceptor |
| TorsionDB | `create_TorsionDBPot("tDB")` | ramp to 0.2 | Conformational database |
| Rg | `create_GyrPot(name, selection)` | ramp to 1 | Per-domain radius of gyration |
| Repel | `create_RepelPot("repel")` | ramp to 4 | VDW-like repulsion |
| BOND/ANGL/IMPR | `XplorPot("BOND")` etc. | 1 (ANGL ramp 0.4->1) | Covalent terms |

### 4. Ramps（力常数调度）

```python
rampedParams = []
highTempParams = []

# Ramps scale from weak to strong during cooling:
rampedParams.append(MultRamp(2, 30, "noe.setScale( VALUE )"))
rampedParams.append(MultRamp(0.001, 0.1, "rdcs.setScale( VALUE )"))
rampedParams.append(MultRamp(0.004, 4, "repel.setScale(VALUE)"))

# Static ramps set values at a specific phase:
highTempParams.append(StaticRamp("potList['CDIH'].setScale(10)"))
```

### 5. 对齐张量

```python
from varTensorTools import create_VarTensor, calcTensorOrientation

media = {}
for name, Da, Rh in [("phage_domainA", 14, 0.2), ("bicell_domainA", -22, 0.5)]:
    tensor = create_VarTensor(name)
    tensor.setDa(Da)
    tensor.setRh(Rh)
    media[name] = tensor
```

每个张量的自由度：
- `tensor.setFreedom("varyDa, varyRh")` — refine during run
- `tensor.setFreedom("fixDa, fixRh")` — keep fixed
- `calcTensorOrientation(tensor)` — initial grid search for orientation

### 6. 动力学与最小化

```python
# Torsion-angle dynamics
dyn = IVM()
for m in media.values():
    m.setFreedom("varyDa, varyRh")
protocol.torsionTopology(dyn)

# Cartesian minimization
minc = IVM()
protocol.initMinimize(minc)
for m in media.values():
    m.setFreedom("varyDa, varyRh")
protocol.cartesianTopology(minc)
```

### 7. 模拟退火与 StructureLoop

```python
cool = AnnealIVM(initTemp=3000, finalTemp=25, tempStep=12.5,
                 ivm=dyn, rampedParams=rampedParams)

def structLoopAction(loopInfo):
    InitialParams(rampedParams)
    InitialParams(highTempParams)

    # High-temp dynamics (explore conformational space)
    protocol.initDynamics(dyn, potList=potList, bathTemp=3000,
                          initVelocities=1, finalTime=50,
                          numSteps=5000, printInterval=100)
    dyn.run()

    # Reset, then anneal
    InitialParams(rampedParams)
    protocol.initDynamics(dyn, potList=potList, numSteps=200,
                          finalTime=0.5, printInterval=100)
    cool.run()

    # Final minimization
    FinalParams(rampedParams)
    protocol.initMinimize(dyn, printInterval=50)
    dyn.run()
    protocol.initMinimize(minc, potList=potList, dEPred=10)
    minc.run()

    loopInfo.writeStructure(potList)

StructureLoop(
    numStructures=100,
    pdbTemplate="out/test_STRUCTURE.pdb",
    structLoopAction=structLoopAction,
    genViolationStats=1,
    averagePotList=potList,
    averageTopFraction=0.2,
    averageFilename="out/SCRIPT_ave.pdb",
    averageFitSel="name CA",
).run()
```

## 系综精修模式

当 `N > 1`（多拷贝系综）时：

### 关键规则
1. **在任何 pot 或 IVM 之前创建 `EnsembleSimulation`**
2. **RDC 与 AvePot**：取决于 XPLOR 版本 — 见下文
3. **所有其他项：用 `AvePot` 包装**（BOND、ANGL、IMPR、VDW、CDIH、NOE、HBDA）
4. **使用 `RAPPot`** 保持各成员对齐（骨架容差约 0.3–0.5 Å）
5. **从已精修结构起步**（NOE 已满足）
6. **张量系综配置**：`setEnsembleDa(1)`、`setEnsembleRh(1)`，然后 sync + 设置 spread/scale

### 关键：RDC + AvePot 取决于 XPLOR 版本

| XPLOR Version | RDC in ensemble mode |
|--------------|---------------------|
| <= 3.4 | **Must** wrap in `AvePot` (no built-in ensemble averaging) |
| >= 3.8 | **Do NOT** wrap in `AvePot` (has built-in ensemble averaging) |

用 `xplor -version` 检查版本。使用错误模式会导致
双重平均（3.8 + AvePot）或缺少系综平均（3.4 未用 AvePot）。

```python
from ensembleSimulation import EnsembleSimulation
from avePot import AvePot

N_MEMBERS = 2
esim = EnsembleSimulation('ens', N_MEMBERS)
esim.setWeights([0.5, 0.5])

# RDC tensors: ensemble config (no AvePot for XPLOR >= 3.8)
tensor.setEnsembleDa(1)
tensor.setEnsembleRh(1)
esim.sync()
tensor.setSpreadDa(1e-5 * abs(Da))
tensor.setSpreadRh(1e-5)
tensor.setScaleDa(1e5)
tensor.setScaleRh(1e5)

# XPLOR terms: wrap in AvePot
potList.append(AvePot(XplorPot("BOND")))

# Keep members aligned
from posRMSDPotTools import RAPPot
potList.append(RAPPot("rap", "name CA or name C or name N", tol=0.5))
```

### AveType

`setAveType()` 是**每个 pot 的方法**，用于可观测量 pot（RDC、NOE、PRE），
**不是** AvePot 包装能量项的全局设置。能量项始终
使用 `E = Σ w_i × E_i`（各成员加权求和）。

| AveType | Meaning | Used By |
|---------|---------|---------|
| `sum` | Σ w_i × calc_i | RDC (default), NOE |
| `ave` / `average` | Mean over members | NOE |
| `pairwise` | Pairwise | RDC |
| `center` | Center position | EEFx, NOE |
| `shortest` / `closest` | Minimum distance | NOE |
| `r-6` | r⁻⁶ weighted | PRE |

默认系综权重（未设置）可能为 `[1.0, 1.0]`，这会使
AvePot 包装项的能量翻倍。

### 系综注意事项（XPLOR 3.8，纯 RDC）

上述模式（RDC 不用 AvePot、`setEnsembleDa/Rh` + `esim.sync`）适用于
带 NOE 约束和标准 XPLOR 项的 GB3 风格脚本。

对于使用 **RepelPot、torsionDB 或 HBPot** 且无 NOE 的脚本：
- `setEnsembleDa/Rh` + `esim.sync()` 可能 **core dump**
- AvePot 包装的 BOND/ANGL/IMPR/VDW 为 API 要求，但会导致约 100× 能量
  膨胀，因为 AvePot 的 subSim 不保留力场参数
- **XPLOR 3.8 上纯 RDC 系综不可行** — 改用单结构
  精修（见 `xplor-refine` skill 的 Pure RDC 部分）

可行的 NOE+RDC 系综替代方案（来自 `refine2Ex.py`）：
- 将 RDC、torsionDB、HBPot 用 AvePot 包装；使用 `initNBond` + `AvePot(VDW)` 而非 RepelPot
- RAPPot tol=10；不要使用 setEnsembleDa/Rh 或 tensorPots
- 使用 initNBond 时跳过 `fixupCovalentGeom`；始终向 create_VarTensor 传入 `axis=`
- 在 setFreedom 之后、torsionTopology 之前调用 `updatePseudoAtoms()`
- StaticRamp 字符串必须为单行（多行会通过 exec 导致 IndentationError）

## 示例脚本（来自 XPLOR-NIH 发行版）

位于 `$XPLOR_DIR/eginput/`：

| Directory | Content |
|-----------|---------|
| `protG/` | Simple single-chain NMR: NOE+RDC+J, good starting point |
| `gb1_rdc/` | Multi-RDC refinement |
| `gb3_ensemble/` | Ensemble N=1,2 with NH/CH/NCO/CACO RDCs |
| `pasd/` | Automatic NOE assignment |
| `pre/` | PRE restraints |
| `dna/`, `dna_refi/` | DNA refinement |
| `prot_prot/` | Protein-protein docking |

## 关键陷阱

- **`initNBond` + `initParams`** 可能重复 VDW 参数。优先使用 `RepelPot`，或确保仅一处加载 VDW。
- **`protocol.loadPDB(deleteUnknownAtoms=True)`** 会从 PSF 中移除原子 — 后续对该 PDB 的 `initCoords` 会为缺失原子赋予 9999 坐标。
- **`fixupCovalentGeom(useVDW=1)`** 可能与后续 `initNBond` 调用冲突。在 initNBond 的系综模式下，完全跳过 fixupCovalentGeom。
- **系综必须从已精修结构起步** — NOE 应已满足。
- **系综模式下的 RDC**（XPLOR >= 3.8）：切勿用 AvePot 包装；使用张量内置的 `setEnsembleDa/Rh`。
- **系综模式下的 RDC**（XPLOR <= 3.4）：必须用 AvePot 包装；不存在内置系综平均。
- **XPLOR 3.8 上纯 RDC + 系综**：不可行 — AvePot subSim 参数继承失败。见 xplor-refine skill。
- **StaticRamp 多行字符串**：被 runAction 通过 exec 执行时会导致 IndentationError — 仅使用单行。
- **create_VarTensor 未指定 axis**：在系综模式下会导致 D 矩阵奇异 — 始终从 addAxisAtoms 传入 axis。

## 运行后分析

精修完成后，分析结果：
- 检查 `out/SCRIPT_ave.pdb` 获取平均结构
- 检查 `out/` 中各结构的 PDB
- 从 `.sa.stats` **末尾**读取按能量排序的排名（对能量列排序）
- 运行 `analyze.py` 获取违规/能量统计
- 最佳结构具有最低总能量和最少的违规

### .sa 文件格式说明

XPLOR `.sa` 输出使用非标准 PDB：链 ID 为空格（第 22 列），segment ID
位于第 73–76 列，无元素列，ANI 伪原子 resid 为 5000。供 PyMOL 或
外部工具使用时，需转换为标准 PDB（chain=A、修正元素列、移除 ANI、
从 RCSB 参考添加 HELIX/SHEET）。完整转换模式见 `xplor-refine` skill 或
`xplor-refine/references/pure-rdc-lessons.md`。

## 编写或修改脚本时

- 始终设置 `protocol.initRandomSeed(N)` 以保证可复现
- 使用 `parseArguments` 处理命令行标志（如 `-quick`、`-init file.pdb`）
- 力常数从弱到强 ramp（切勿一开始就用全强度）
- 高温阶段：弱非键相互作用以探索构象空间
- 冷却：随温度下降逐渐加强约束
- 最终阶段：全强度约束 + 笛卡尔最小化
