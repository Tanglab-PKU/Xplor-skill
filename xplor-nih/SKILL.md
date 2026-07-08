---
name: xplor-nih
description: >
  Run XPLOR-NIH NMR structure refinement. Trigger when the user asks to run
  XPLOR, refine a structure, do simulated annealing, ensemble refinement,
  set up NOE/RDC/dihedral restraints, write or debug XPLOR Python scripts,
  or analyze refinement outputs (violations, energies, convergence).
  Also trigger on: "xplor", "refinement", "structure calculation",
  "torsion dynamics", "NMR structure", "PSF", "alignment tensor",
  "StructureLoop", "AnnealIVM", "AvePot", "EnsembleSimulation".
allowed-tools: Read, Write, Edit, Bash, Grep, Glob, WebSearch
argument-hint: "[script.py] [--quick] [--smp N]"
---

> English | [中文](SKILL.zh-CN.md)

# XPLOR-NIH Structure Refinement

Set `XPLOR_DIR` to your XPLOR-NIH installation path. The binary is at
`$XPLOR_DIR/bin/xplor`. If you don't set this variable, update the paths
in the examples below to match your installation.

## Environment

Before running, set the library path:

```bash
export LD_LIBRARY_PATH=$XPLOR_DIR/bin.Linux_x86_64/xlibs:$LD_LIBRARY_PATH
```

Verify it's accessible:

```bash
$XPLOR_DIR/bin/xplor --version
```

## Execution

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

**Note**: on some systems the `-i` flag leaks through the XPLOR wrapper to
your script's argument parser. If you see "unrecognized option: -i", use
positional script name (`xplor -py script.py`) instead of `xplor -py -i script.py`.

## Project Layout

A typical XPLOR-NIH project directory:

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

## XPLOR Python Scripting Pattern

### 1. Bootstrapping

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

### 2. Load Parameters, Topology, Coordinates

```python
protocol.initParams("toppar/protein-3.2.par")
protocol.initStruct(["input/psf/chainA.psf", "input/psf/chainB.psf"])
protocol.loadPDB("input/pdb/start.pdb", deleteUnknownAtoms=True)
protocol.fixupCovalentGeom(maxIters=100, useVDW=1)
```

Available parameter files in `$XPLOR_DIR/toppar/`:
- `protein-3.2.par` / `protein-3.2.top` — standard (latest)
- `protein-4.0.par` / `protein-4.0.top` — updated
- `protein-1.0.par` — older, compatible with GB3 examples
- `nucleic-*.par` / `nucleic-*.top` — DNA/RNA

### 3. PotList and Restraints

Build `potList = PotList()` and populate:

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

### 4. Ramps (Force Constant Scheduling)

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

### 5. Alignment Tensors

```python
from varTensorTools import create_VarTensor, calcTensorOrientation

media = {}
for name, Da, Rh in [("phage_domainA", 14, 0.2), ("bicell_domainA", -22, 0.5)]:
    tensor = create_VarTensor(name)
    tensor.setDa(Da)
    tensor.setRh(Rh)
    media[name] = tensor
```

Per-tensor freedom:
- `tensor.setFreedom("varyDa, varyRh")` — refine during run
- `tensor.setFreedom("fixDa, fixRh")` — keep fixed
- `calcTensorOrientation(tensor)` — initial grid search for orientation

### 6. Dynamics and Minimization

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

### 7. Simulated Annealing and StructureLoop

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

## Ensemble Refinement Pattern

When `N > 1` (multi-copy ensemble):

### Key Rules
1. **Create `EnsembleSimulation` BEFORE any pots or IVMs**
2. **RDC and AvePot**: depends on XPLOR version — see below
3. **All other terms: wrap in `AvePot`** (BOND, ANGL, IMPR, VDW, CDIH, NOE, HBDA)
4. **Use `RAPPot`** to keep members aligned (tolerance ~0.3-0.5 A on backbone)
5. **Start from pre-refined structure** (NOEs already satisfied)
6. **Tensor ensemble config**: `setEnsembleDa(1)`, `setEnsembleRh(1)`, then sync + set spread/scale

### Critical: RDC + AvePot Depends on XPLOR Version

| XPLOR Version | RDC in ensemble mode |
|--------------|---------------------|
| <= 3.4 | **Must** wrap in `AvePot` (no built-in ensemble averaging) |
| >= 3.8 | **Do NOT** wrap in `AvePot` (has built-in ensemble averaging) |

Check your version with `xplor -version`. Using the wrong pattern
causes either double-averaging (3.8 + AvePot) or missing ensemble
averaging (3.4 without AvePot).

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

`setAveType()` is a **per-pot method** for observable pots (RDC, NOE, PRE),
NOT a global setting for AvePot-wrapped energy terms. Energy terms always
use `E = Σ w_i × E_i` (weighted sum over members).

| AveType | Meaning | Used By |
|---------|---------|---------|
| `sum` | Σ w_i × calc_i | RDC (default), NOE |
| `ave` / `average` | Mean over members | NOE |
| `pairwise` | Pairwise | RDC |
| `center` | Center position | EEFx, NOE |
| `shortest` / `closest` | Minimum distance | NOE |
| `r-6` | r⁻⁶ weighted | PRE |

Default ensemble weights (unset) are likely `[1.0, 1.0]`, which can double
the energy of AvePot-wrapped terms.

### Ensemble Caveats (XPLOR 3.8, Pure RDC)

The pattern above (RDC not in AvePot, `setEnsembleDa/Rh` + `esim.sync`) works
for GB3-style scripts with NOE restraints and standard XPLOR terms only.

For scripts using **RepelPot, torsionDB, or HBPot** without NOEs:
- `setEnsembleDa/Rh` + `esim.sync()` may **core dump**
- AvePot-wrapped BOND/ANGL/IMPR/VDW are API-required but cause ~100× energy
  inflation because AvePot's subSim does not retain force field parameters
- **Pure RDC ensemble is not viable on XPLOR 3.8** — use single-structure
  refinement instead (see `xplor-refine` skill, Pure RDC section)

A working ensemble alternative with NOE+RDC (from `refine2Ex.py`):
- Wrap RDC, torsionDB, HBPot in AvePot; use `initNBond` + `AvePot(VDW)` not RepelPot
- RAPPot tol=10; do NOT use setEnsembleDa/Rh or tensorPots
- Skip `fixupCovalentGeom` when using initNBond; always pass `axis=` to create_VarTensor
- `updatePseudoAtoms()` after setFreedom, before torsionTopology
- StaticRamp strings must be single-line (multiline causes IndentationError via exec)

## Example Scripts (from XPLOR-NIH distribution)

Located in `$XPLOR_DIR/eginput/`:

| Directory | Content |
|-----------|---------|
| `protG/` | Simple single-chain NMR: NOE+RDC+J, good starting point |
| `gb1_rdc/` | Multi-RDC refinement |
| `gb3_ensemble/` | Ensemble N=1,2 with NH/CH/NCO/CACO RDCs |
| `pasd/` | Automatic NOE assignment |
| `pre/` | PRE restraints |
| `dna/`, `dna_refi/` | DNA refinement |
| `prot_prot/` | Protein-protein docking |

## Critical Pitfalls

- **`initNBond` + `initParams`** can duplicate VDW parameters. Prefer `RepelPot` or ensure only one loads VDW.
- **`protocol.loadPDB(deleteUnknownAtoms=True)`** removes atoms from PSF — subsequent `initCoords` of that PDB will get 9999 coords for missing atoms.
- **`fixupCovalentGeom(useVDW=1)`** may conflict with later `initNBond` calls. In ensemble mode with initNBond, skip fixupCovalentGeom entirely.
- **Ensemble MUST start from pre-refined structure** — NOEs should already be satisfied.
- **RDC in ensemble mode** (XPLOR >= 3.8): never wrap in AvePot; use tensor's built-in `setEnsembleDa/Rh`.
- **RDC in ensemble mode** (XPLOR <= 3.4): must wrap in AvePot; built-in ensemble averaging does not exist.
- **Pure RDC + ensemble on XPLOR 3.8**: not viable — AvePot subSim parameter inheritance fails. See xplor-refine skill.
- **StaticRamp multiline strings**: cause IndentationError when exec'd by runAction — use single-line only.
- **create_VarTensor without axis**: causes singular D matrix in ensemble mode — always pass axis from addAxisAtoms.

## Post-Run Analysis

After refinement completes, analyze results:
- Check `out/SCRIPT_ave.pdb` for the averaged structure
- Check per-structure PDBs in `out/`
- Read energy-sorted rankings from the **end** of `.sa.stats` (sort energy column)
- Run `analyze.py` for violation/energy statistics
- Best structures have lowest total energy + fewest violations

### .sa File Format Notes

XPLOR `.sa` output uses non-standard PDB: chain ID is space (col 22), segment ID
at cols 73-76, no element column, ANI pseudoatoms at resid 5000. For PyMOL or
external tools, convert to standard PDB (chain=A, fix element column, remove ANI,
add HELIX/SHEET from RCSB reference). See `xplor-refine` skill or
`xplor-refine/references/pure-rdc-lessons.md` for the full conversion pattern.

## When Writing or Modifying Scripts

- Always set `protocol.initRandomSeed(N)` for reproducibility
- Use `parseArguments` for command-line flags (e.g., `-quick`, `-init file.pdb`)
- Ramp force constants from weak -> strong (never start at full strength)
- High-temp phase: weak non-bonded interactions to explore conformational space
- Cooling: gradually strengthen restraints as temperature drops
- Final phase: full-strength restraints with Cartesian minimization
