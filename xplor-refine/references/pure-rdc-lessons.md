> English | [中文](pure-rdc-lessons.zh-CN.md)

# XPLOR-NIH Pure RDC Refinement: Lessons Learned

## Core Principle

**RDCs constrain bond vector orientations, not atomic positions.**
Without distance restraints (NOEs), a folded starting structure will unravel
during annealing unless secondary structure is explicitly protected.

## Critical Mistakes Made & Corrected

### 1. Misreporting RMSD
- **Wrong**: Reported XPLOR's "fit RMSD" (~0.09 Å) as RMSD to starting structure.
  This is RMSD to the *ensemble average*, measuring precision not accuracy.
- **Right**: Compute RMSD after Kabsch superposition to the starting structure.
  Use `Bio.PDB.Superimposer` or equivalent. The real value was 4.08 Å, not 0.09.

### 2. Phi/Psi ≠ Secondary Structure
- **Wrong**: Classified secondary structure by checking if phi/psi fall in
  Ramachandran alpha/beta regions. Claimed "secondary structure maintained"
  when helix H-bonds were actually broken.
- **Right**: DSSP/PyMOL assign secondary structure by **H-bond patterns**.
  A helix can unwind (losing i→i+4 H-bonds) while residues stay in the
  alpha region of Ramachandran space. Always check H-bond distances directly:
  O(i) → N(i+4) should be < 3.5 Å for alpha helix.

### 3. HBPot Is Not Enough
- **Wrong**: Assumed `HBPot` (statistical H-bond potential) would maintain
  secondary structure during annealing.
- **Right**: HBPot knows residues of type X tend to H-bond, but doesn't know
  *which specific residue pairs* should be paired. RDC forces at 500K+ can
  pull the chain out of register. **Add explicit NOE-type distance restraints**
  for O...N pairs in known secondary structure elements.

### 4. Temperature Selection for Folded Starts
- **Wrong**: Used 3000K (standard de novo protocol) for a pre-folded crystal
  structure. This melts H-bonds (kT ≈ 6 kcal/mol at 3000K vs H-bond strength
  2-6 kcal/mol).
- **Right**: For refining an existing folded structure, use **500K** or lower.
  kT ≈ 1 kcal/mol at 500K, insufficient to break backbone H-bonds but enough
  for local peptide plane adjustments.

### 5. Dihedral Angle Sign Convention
- **Wrong**: Used `math.atan2(-sin, cos)` for dihedral calculation, flipping
  all phi/psi signs.
- **Right**: Standard convention is `math.atan2(sin, cos)`. Verify against
  `Bio.PDB.vectors.calc_dihedral` or a known structure (alpha helix should
  have phi ≈ -60°, psi ≈ -45°).

## XPLOR-Specific Technical Notes

### RDC Tables with Multiple Media
- Each VarTensor needs unique pseudoatoms. Use `addAxisAtoms(resid=N, segid="A")`
  before `create_VarTensor(name, axis=("A", N))`.
- If RDC tables all use `resid 5000`, rename one to `resid 5001` etc.
- The tensor pseudoatom resid in the RDC table must match the VarTensor axis.

### NOE/ Distance Restraint Table Format
```
assign (sel1) (sel2) distance dplus dminus
```
NOT `d_low d_high force`. The force constant is set via `setScale()` in the
PotList, not in the table file.

### PSF + Coordinates Loading
- `protocol.loadPDB()` regenerates PSF internally → may cause atom name
  mismatches with existing PSF.
- Use `protocol.initStruct("file.psf")` + `protocol.initCoords("file.pdb")`
  separately when PSF already exists.

### Repel Value
- `initRepel(repel=0.8)` fails with protein-4.0 parameters. Minimum repel ≈ 1.0,
  standard value is 1.2.

### StaticRamp String Formatting
- Single-line strings only. Indented multiline strings cause `IndentationError`
  when `exec()` is called internally by `simulationTools.runAction()`.

### StructureLoop Stats
- `averageTopFraction=0.5` means only the best 50% of structures are averaged.
  With N=2 quick tests, only 1 structure appears in the average stats.
- `fit RMSD` = RMSD of fit atoms to ensemble average (precision).
- `comparison RMSD` = RMSD of comparison atoms to ensemble average.
- Neither is RMSD to the starting structure.

## Recommended Pure-RDC Protocol

For a folded starting structure (e.g., crystal structure):

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| init_t | 500K | Below H-bond melting point |
| HBPot scale | 2.5 | Statistical H-bond support |
| Explicit HB restraints | scale 10→50 | Maintain specific register |
| torsionDB | 0.01→0.5 | Maintain Ramachandran without pinning |
| RDC scale | 0.2→4.0 | Drive local adjustments |
| Repel scale | 0.004→4 | Standard |
| High-temp steps | 10000-15000 | Extended sampling at low T |
| Cooling steps | 200-300/temp | Slow relaxation |

## Structure Validation Checklist

- [ ] CA RMSD to starting structure after Kabsch superposition
- [ ] Alpha helix H-bonds: O(i) → N(i+4) distances < 3.5 Å
- [ ] Beta sheet H-bonds: O...N distances between strand pairs < 3.5 Å
- [ ] Per-residue phi/psi compared to starting (angular difference)
- [ ] RDC Q-factor per medium
- [ ] Tensor Da/Rh convergence (sign and magnitude)
- [ ] Covalent geometry: BOND < 100, ANGL < 5/residue, IMPR < 5/residue

---

## Temperature Selection: Quantitative Evidence

The temperature is the **dominant variable** in pure-RDC refinement of folded
starting structures — far more impactful than tensor parameter tuning.

| Protocol | Temp | Medium | CA RMSD (Å) | TOTAL energy | BOND | ANGL |
|----------|------|--------|:------:|:------:|:------:|:------:|
| refine_pf1 | 500K | Pf1 | 3.98 | 761 | 2.07 | 31.8 |
| refine_pf1_t200 | 200K | Pf1 | 1.64 | 657 | 1.60 | 28.7 |
| refine_bicell | 500K | Bicelle | 3.92 | 732 | 1.78 | 29.9 |
| refine_bicell_t200 | 200K | Bicelle | 1.28 | 640 | **1.25** | **26.4** |
| refine_bicell_da15 | 200K | Bicelle (Da=-15) | 1.24 | 643 | 1.32 | 26.4 |

At 500K with a single medium, the structure drifts ~4 Å — it unravels because
RDCs alone cannot rebuild secondary structure. The 500K combined run (Pf1+bicelle)
maintains 1.85 Å only because the two tensors restrain each other.

At 200K, kT ≈ 0.4 kcal/mol, below backbone H-bond strength (2-6 kcal/mol)
but sufficient for local peptide-plane adjustments. **200K is the optimal
annealing temperature for pure-RDC refinement of folded starts.**

Temperature tuning dominates parameter tuning: changing Da from -9.8 to -15
reduced CA RMSD by only 0.04 Å (1.28→1.24), while 500K→200K improved it by
2.64 Å (3.92→1.28).

## Multi-Medium RDC Tension

When two alignment media are used simultaneously, their tensors pull the
structure in different directions. This produces **real physical tension**:

| Metric | Bicell only (200K) | Pf1 only (200K) | Comb uniform (200K) | Comb diff (200K) |
|--------|:------:|:------:|:------:|:------:|
| CA RMSD | 1.28 | 1.64 | **1.09** | **1.09** |
| TOTAL energy | 640 | 657 | 687 | 691 |
| Bicelle RDC RMS | 0.055 Hz | — | 0.124 Hz | 0.087 Hz |
| Pf1 RDC RMS | — | 0.035 Hz | 0.050 Hz | 0.065 Hz |
| repel | 7.3 | 5.3 | 12.7 | 12.0 |
| BOND | 1.25 | 1.60 | 2.45 | 3.33 |

With uniform RDC weights (both media ramp 0.2→4.0), bicelle RDC RMS more than
doubles from 0.055 Hz (single-medium) to 0.124 Hz (combined). Pf1 RDC RMS also
increases but less dramatically (0.035→0.050 Hz). This asymmetry reveals that
**bicelle is under-weighted** relative to Pf1 in the uniform protocol.

The combined run has **worse energy but better CA RMSD** — the compromise
between conflicting RDC media produces a structure closer to the starting
coordinates. This tension is not a protocol flaw; it reflects real
experimental constraints pulling in different directions.

Do NOT interpret higher combined-run energy as protocol failure. Always
evaluate with RMSD + H-bond integrity + energy, not energy alone.

### Differentiated RDC Weights — Experimental Confirmation

Giving bicelle a stronger ramp (0.2→6.0) and Pf1 a weaker one (0.2→3.0):

| Metric | Uniform (bic=4.0, pf1=4.0) | Differentiated (bic=6.0, pf1=3.0) |
|--------|:------:|:------:|
| RDC total RMS | 0.099 Hz | **0.082 Hz** (−17%) |
| Bicelle RDC RMS | 0.124 Hz | **0.087 Hz** (−30%) |
| Pf1 RDC RMS | 0.050 Hz | 0.065 Hz (+30%, still low) |
| CA RMSD | 1.088 Å | 1.094 Å (identical) |
| BOND | 2.45 | 3.33 |
| repel | 12.7 | 12.0 |
| α-helix broken | 3/12 | 3/12 |

Differentiated weighting is the most effective single optimization for
combined-media pure-RDC refinement. The 30% improvement in bicelle RDC fit
comes at the cost of slightly elevated BOND/ANGL energies — an acceptable
trade-off for better agreement with experimental data.

**Rule of thumb**: if one medium's RDC RMS increases significantly in
combined mode vs. single-medium mode, give it a proportionally larger
ramp endpoint. Start with a 1.5× ratio (e.g. 4.0→6.0 for the under-fit
medium, 4.0→3.0 for the already-fit medium) and adjust from there.

## Structure Evaluation: Three Traps

### Trap 1: XPLOR's "fit RMSD" measures precision, not accuracy

XPLOR's `StructureLoop` reports fit RMSD (to ensemble average) and comparison
RMSD, typically 0.05-0.15 Å. These measure how tightly the ensemble clusters,
NOT how far the structure moved from the starting coordinates. Always compute
CA RMSD to starting structure separately using Kabsch superposition:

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

### Trap 2: phi/psi ≠ secondary structure

Residues can remain in the alpha region of Ramachandran space while the
helix H-bond register is broken. DSSP and PyMOL assign secondary structure
by backbone H-bond patterns (O(i)···N(i+4) for α-helix), not by phi/psi
angles. Always check H-bond distances directly:

```python
for i in range(helix_start, helix_end - 4):
    d = distance(O(i), N(i+4))
    if d > 3.5:  # BROKEN — helix unwound at this register
```

In ubiquitin, the α-helix C-cap (residues 32-34) consistently unwinds
in pure-RDC refinement — this is a real effect of lacking NOE constraints
at the helix terminus, not a protocol error.

### Trap 3: Energy alone doesn't tell you which protocol is best

Lower TOTAL energy does NOT guarantee better structure quality. The combined
Pf1+bicell run had TOTAL=687 (worse than bicell-only at 640) but CA RMSD=1.09 Å
(better than bicell-only at 1.28 Å). Multi-medium tension inflates energy terms
(torsionDB, repel) while actually improving structural accuracy.

**Three-metric evaluation**: RMSD + H-bond integrity + energy — never energy alone.

## Protocol Optimization Hierarchy

Based on quantitative comparison of 8 production runs (100 structures each) plus
controlled iteration and ensemble experiments:

| Priority | Optimization | Expected Gain | Status |
|----------|-------------|:------------:|--------|
| 1 | Lower temperature (500→200K) | CA RMSD: 4→1.3 Å | **Confirmed** |
| 2 | Differentiate RDC weights per medium | bicell RMS −30%, total RMS −17% | **Confirmed** |
| 3 | Tune tensor Da/Rh | Marginal (< 0.05 Å) | Confirmed marginal |
| 4 | Iterate starting structure (200K) | **None** | Confirmed ineffective |
| 5 | Ensemble (N=2, pure RDC) | **Negative** — destroys structure | **Not viable** on XPLOR 3.8 |

**Iterating starting structures** (xplor-refine principle #4) does NOT help at
200K. Round 2 from the best comb_t200 structure (TOTAL=655) produced statistically
identical results (TOTAL=689 vs 687, well within ±18 std dev) and **worse** CA RMSD
(1.58 vs 1.09 Å). The structure is already at local equilibrium at 200K — restarting
from a nearby point converges back to the same basin. At high annealing temperatures
(e.g. 3000K), each round re-folds the structure and explores new conformational space,
making iteration effective. At 200K, iteration is just re-sampling the same distribution.

**Tensor parameter tuning is the weakest lever** — changing bicelle Da from
-9.8 to -15 improved CA RMSD by only 0.04 Å (1.28→1.24) with no significant
energy improvement. Calibrate Da/Rh once from literature values, then focus
on temperature and per-medium RDC weighting.

## When NOT to Use Ensemble Refinement

Ensemble refinement (N>1) is NOT appropriate when:
- Single-structure protocol has not converged (xplor-refine Principle #1)
- The problem is tension between alignment media (ensemble adds copies but
  does not resolve measurement conflict)
- No NOE distance restraints exist (RAPPot is the only spatial constraint
  preventing member divergence; without NOEs, RAPPot tol must be very loose,
  making ensemble functionally equivalent to independent single-structure runs)

For pure-RDC refinement, exhaust single-structure iteration and differentiated
media weighting before considering ensemble.

## Ensemble Refinement: Complete Debugging Record

### Phase 1: The xplor-nih Skill Path (setEnsembleDa/esim.sync) — FAILED

Initial attempts followed the xplor-nih skill documentation: `setEnsembleDa(1)`,
`setEnsembleRh(1)`, `esim.sync()`, with RDC NOT wrapped in AvePot. Result:

| Test | Condition | Result |
|------|-----------|--------|
| Minimal (all pots, tensorPots, RepelPot, 1 struct) | No ensemble config | OK |
| + 2 structures | No ensemble config | **core dump** |
| + `esim.sync()` only | 1 struct | OK |
| + `setEnsembleDa/Rh(1)` + esim.sync() | 1 struct | **core dump** |
| + VDW instead of RepelPot | 1 struct | **core dump** |
| + initNBond instead of RepelPot | 1 struct | **core dump** |

The `setEnsembleDa/Rh` + `esim.sync()` path is incompatible with custom Python
potentials (RepelPot, torsionDB, HBPot) on this server. The GB3 ensemble
example works because it uses ONLY standard XPLOR terms + NOE restraints.

### Phase 2: The Working Pattern (from refine2Ex.py) — SUCCESS

A working ensemble script (`/smb/liyh/MD/Xplor/refine2Ex.py`) uses a
**completely different** pattern. This protocol runs 32 structures with
N=2, NOE+RDC+CDIH+HBDA restraints, no crashes:

| Design Choice | xplor-nih Skill Path | refine2Ex.py Path |
|---------------|:---:|:---:|
| RDC | Do NOT wrap in AvePot | **Wrap in AvePot** |
| Tensor | setEnsembleDa/Rh + esim.sync | **Neither** |
| Nonbonded | RepelPot | **initNBond + AvePot(VDW)** |
| RAPPot tol | 0.5 | **10** (very loose) |
| esim.setAveType | default | **'sum'** |
| torsionDB/HBPot | Unwrapped | **Wrapped in AvePot** |
| tensorPots | Required | **Not used** |
| esim.setWeights | Required | **Not called** |

### Phase 3: Five Bugs Found and Fixed

Adapting the refine2Ex.py pattern to UbWT pure RDC revealed five silent bugs
that all produced `.crash` suffix PDBs and "no acceptable structures":

**Bug 1: Multiline StaticRamp → IndentationError**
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
All 100 structures crashed silently with `.crash` suffix because
`simulationTools.runAction()` calls `exec()` on StaticRamp strings.

**Bug 2: fixupCovalentGeom + initNBond conflict → singular D matrix**
```python
# WRONG — fixupCovalentGeom(useVDW=1) duplicates VDW params,
# then initNBond fails with "singular D matrix. Bad topology?"
protocol.fixupCovalentGeom(maxIters=100, useVDW=1)
# ...later...
protocol.initNBond(repel=1.2)

# RIGHT — ensemble mode: skip fixupCovalentGeom entirely
protocol.initNBond(repel=1.2)  # handles VDW setup internally
```

**Bug 3: create_VarTensor without axis → singular D matrix**
```python
# WRONG — missing axis causes topology failure in ensemble mode
tensor = create_VarTensor("bicell")

# RIGHT — always pass axis from addAxisAtoms
tensor = create_VarTensor("bicell", axis=("A", 5000))
```

**Bug 4: updatePseudoAtoms wrong placement → singular D matrix**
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

**Bug 5: AvePot-wrapped pots don't work with averageAccept**
StructureLoop's default accept function rejects all structures when pots are
wrapped in AvePot (violation counting differs from unwrapped). The
`averageAccept` parameter appears to be ignored in the writeStructure path.
Solution: remove `averageAccept` and `averageTopFraction`, use bare minimum
StructureLoop arguments (matching refine2Ex.py).

### Phase 4: Force Constants Must Be Retuned

With all five bugs fixed, the ensemble protocol runs 100 structures with zero
crashes. However, the single-structure force constants are completely wrong
for ensemble mode:

| Metric | bicell_t200 (single) | ens_v2 (200K) |
|--------|:------:|:------:|
| TOTAL | 640 | **133,451** |
| BOND | 1.25 | 49,502 |
| ANGL | 26.4 | 13,400 |
| RDC RMS | 0.20 Hz | **6.01 Hz** |
| CA RMSD | 1.28 Å | **2.53 Å** |
| α-helix H-bonds | 3/12 broken | **11/12 broken** |

AvePot wrapping fundamentally changes the effective force scale. The RDC ramp
(0.2→2.0) that works in single-structure is 200× stronger than the ensemble
reference (refine2Ex uses 0.001→0.1). The VDW, BOND, and ANGL terms are
amplified 100-1000×. **Every force constant must be retuned from scratch for
ensemble mode** — this is a multi-week experimental campaign, not a single
parameter change.

### Phase 5: Ensemble Destroys Non-Local Structure Selectively

Analysis of the 200K ensemble v2 average structure reveals:

```
Alpha-helix (local i→i+4):
  O(23)→N(27): 3.64 Å  ← uniformly stretched ~1Å, still recognizable
  C-cap (32-34): 8-12 Å  ← broken (same as single-structure)

Beta-sheet (non-local inter-strand):
  beta1-beta5 (seq distance ~60):  5-21 Å  ← destroyed
  beta2-beta3 (seq distance ~30): 17-22 Å  ← completely destroyed
  beta3-beta4 (seq distance 3):    3-4 Å   ← preserved!
```

Local structure survives (held by covalent chain), non-local structure fails
(no constraint between distant segments). RAPPot tol=10 is too loose to
maintain inter-strand register. 12-15 explicit beta H-bond restraints would
be needed.

### Phase 6: Parameter Alignment Experiment — AvePot IS the Problem

To isolate whether the energy inflation was due to the ensemble machinery
(AvePot) or the different non-ensemble parameters (RDC ramp, step counts,
etc.), the misaligned parameters were corrected to match bicell_t200:

| Parameter | ens_v2 (misaligned) | ens_aligned (matching bicell_t200) |
|-----------|:---:|:---:|
| RDC ramp end | 2.0 | **4.0** |
| High-T steps | 5000 | **15000** |
| Cooling steps | 200 | **300** |
| calcTensor in rampedParams | No | **Yes** |
| dyn.setETolerance | No | **Yes** |

Result: TOTAL increased from 133,451 → **143,423**. Aligning non-ensemble
parameters made it WORSE. The 100× energy amplification is definitively
caused by AvePot wrapping, not by sampling parameters.

### Phase 7: Minimal AvePot Experiment — API Hard Limit

Attempted the physically-sensible design: AvePot only on RDC, all other terms
bare (same as single-structure). Failed at script initialization:

```
SystemError: XplorPot::XplorPot: requires an XplorSimulation.
```

In ensemble mode, `XplorPot("BOND")` cannot be created directly because it
needs an ensemble-aware simulation context. The only way to create standard
XPLOR terms in ensemble mode is `AvePot(XplorPot, "BOND")`. The required
AvePot wrapping per term:

| Term | Must AvePot? | Why |
|------|:---:|------|
| BOND/ANGL/IMPR | **Yes** | API hard requirement |
| VDW | **Yes** | RepelPot crashes; initNBond needs AvePot |
| RDC | Optional | But needed for ensemble averaging |
| torsionDB/HBPot/hb_explicit | No | Create their own context |
| RAPPot | No | Native ensemble support |

### Root Cause (Confirmed): AvePot subSim Lacks Force Field Parameters

The 100× energy inflation was definitively traced to AvePot's internal
subSim not inheriting force field parameters. The evidence chain:

**1. AvePot's constructor creates XplorPot in a bare subSim:**
```python
# avePot.py, line 26-35
subSim = sim.subSim()                           # fresh Simulation object
pot = args[0](*args[1:] + (subSim,))            # XplorPot binds to subSim
```

**2. `esim.members(0)` ≠ `esim.subSim()` — different objects:**
```python
type(esim.members(0))     # EnsembleMemberSimulation
type(esim.subSim())       # Simulation — completely different!
esim.members(0) is esim.subSim()  # False
```

**3. Parameter propagation works in isolation but not during dynamics.**
Diagnostic test: `protocol.initParams("protein", simulation=esim.members(0))` 
BEFORE AvePot creation → BOND=1.16, ANGL=28.25, IMPR=2.86 (correct!).
But the same call in structLoopAction before calcEnergy → BOND=45,312
(still 40,000×). The dynamics/minimization step permanently invalidates
the subSim's parameter state.

**4. Neither re-propagation location nor method fixes it:**
- Init-time (before AvePot creation): works in isolation, lost after dynamics
- structLoopAction entry (before dynamics): lost after dynamics
- writeStructure time (after dynamics, before calcEnergy): params loaded but pots ignore them
- `.subSim()` vs `.members(0)`: neither survives the dynamics cycle
- `initParams` + `initNBond` combined: no improvement

**Conclusion**: XPLOR 3.8's ensemble architecture uses a bare `Simulation`
sub-object for AvePot-wrapped XplorPot instances. While params CAN be loaded
into this subSim at creation time, the dynamics engine overwrites or
invalidates the parameter state. Fixing this requires modifying the XPLOR
C++ layer to properly inherit parameter databases into ensemble subSims.

### AveType Reference

`setAveType()` is a per-pot method for observable pots (RDC, NOE, PRE),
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

Default ensemble weights (unset) are likely `[1.0, 1.0]`, doubling the energy
of AvePot-wrapped terms even before the subSim parameter issue.

### Ensemble Decision Matrix

| Condition | Ensemble Viable? |
|-----------|:---:|
| Has NOE + RDC restraints | **Yes** — follow refine2Ex.py pattern (initParams propagates correctly because NOE pots use different subSim path) |
| Pure RDC, no NOEs | **No** — AvePot wraps BOND/ANGL/IMPR/VDW in subSim without params; 100× energy inflation confirmed unfixable without C++ changes |
| XPLOR version | 3.8 only tested; subSim param inheritance is a framework-level design issue |
| RAPPot tol | Use **10** for pure RDC |
| StaticRamp strings | **Single-line only** — multiline → IndentationError → .crash |
| fixupCovalentGeom + initNBond | **Never combine** in ensemble mode |
| tensor axis | **Always pass axis=** to create_VarTensor |
| updatePseudoAtoms | **After setFreedom, before torsionTopology** |
| Bare XplorPot in ensemble | **Impossible** — API requires AvePot wrapping |
| Aligning non-ensemble params | **Does NOT help** — energy inflation is subSim-level |
| `protocol.initParams` on subSim | **Works in isolation, fails during dynamics** — loaded params don't survive |

## Updated Pure-RDC Protocol (200K)

For folded starting structures with RDC data from 1-2 alignment media:

| Parameter | Single Medium | Two Media | Rationale |
|-----------|:---:|:---:|-----------|
| init_t | 200K | 200K | Below H-bond melting point |
| tempStep | 5K | 5K | Slower cooling for two-media compromise |
| HBPot scale | 2.5 | 2.5 | Statistical H-bond support |
| Explicit HB restraints | 10→50 (soft) | 10→50 (soft) | Maintain specific register |
| torsionDB | 0.01→0.5 | 0.01→0.5 | Ramachandran bias |
| RDC scale (single) | 0.2→4.0 | — | Single ramp |
| RDC scale (media with more violations) | — | 0.2→6.0 | Differentiated: give more weight to under-fit medium |
| RDC scale (other medium) | — | 0.2→3.0 | Reduce weight on already-fit medium |
| Repel scale | 0.004→4 | 0.004→6 | Stronger repel for two-media tension |
| High-temp steps | 15000 | 15000 | Extended sampling |
| Cooling steps | 300/temp | 300/temp | Sufficient relaxation per step |

### Round 2 Iteration — Experimental Result

A controlled iteration experiment was performed: the best comb_t200 structure
(#48, TOTAL=655, fitRMS=0.53Å) was used as `initCoords` for an otherwise
identical 200K protocol (different random seed only).

| Metric | comb_t200 (R1) | comb_t200_iter2 (R2) | Δ |
|--------|:------:|:------:|:--|
| CA RMSD | **1.088 Å** | 1.579 Å | +0.49 |
| TOTAL | 687.40 ± 17.96 | 689.09 ± 17.25 | +1.69 (ns) |
| bicell RDC RMS | 0.98 | 0.92 | −0.06 |
| pf1 RDC RMS | 0.13 | 0.12 | −0.01 |
| BOND | 2.45 | 2.70 | +0.25 |
| repel | 12.73 | 12.62 | −0.11 |
| α-helix broken | 3/8 | 3/8 | same |

Round 2 produced **no systematic improvement**. The TOTAL difference (+1.69)
is within one standard deviation (~18). The CA RMSD degradation (1.09→1.58 Å)
suggests the round-2 starting point may have been an outlier that relaxed back
to the ensemble mean. RDC RMS improved marginally for bicelle (0.98→0.92 Hz)
but this is within noise.

**Takeaway**: At 200K, the structure is already at local equilibrium after
round 1. Iteration with the same protocol only re-samples the same energy basin.
To progress beyond the 200K equilibrium, change constraint conditions (per-medium
RDC weights, repel strength) rather than the starting coordinates.

---

## XPLOR .sa → Multi-Structure PDB Output

### Finding Energy-Sorted Structures

After a StructureLoop run, one `.sa.stats` file contains sorted rankings.
The sort table is at the **end** of the file:

```
                                     sort        fit      comparison
Filename:                           energy       RMSD       RMSD
prod_xxx/refine_xxx_15.sa       29.89      1.083      1.656
prod_xxx/refine_xxx_41.sa       32.43      1.713      2.045
...
```

- `sort energy` = BOND + ANGL + IMPR + rdcs (terms used for ranking)
- Read top N from this table directly — no need to parse 100 individual .sa files

### Source .sa File Format

XPLOR .sa files use a non-standard PDB format:
- **Chain ID (col 22)**: space (not "A")
- **Segment ID (cols 73-76)**: "A   " (XPLOR segment identifier, NOT chain)
- **Element (cols 77-78)**: spaces (not filled)
- ANI pseudoatoms at resid 5000: X, Y, Z, OO, OO2, PA1, PA2

### Required Fixes for Standard PDB Output

All fixes are **mandatory** for PyMOL compatibility:

| # | Fix | Why |
|---|-----|-----|
| 1 | Set chain ID (col 22) to "A" | HELIX/SHEET records reference chain A; mismatch → no secondary structure display |
| 2 | Replace segment ID (cols 73-76) with spaces | XPLOR segment "A   " is NOT chain; keeping it shifts element column |
| 3 | Set element (cols 77-78) right-justified | Standard PDB requirement; derive from atom name: first char (or second if first is digit) |
| 4 | Remove ANI pseudoatoms (resid 5000) | Alignment tensor artifacts, not real atoms |
| 5 | Copy HELIX/SHEET records from a **standard** PDB entry (e.g., RCSB `1D3Z.pdb`) | XPLOR `.sa` files AND CHARMM-generated PDBs both lack secondary structure records. **Do NOT** source from a CHARMM PDB (e.g., `1d3z_1_charmm.pdb`) — it also has no HELIX/SHEET. |

### Element Column Derivation

```python
def elem_from_name(atom_name):
    name = atom_name.strip()
    if not name:
        return ' '
    if name[0].isdigit():
        return name[1] if len(name) > 1 else name[0]
    return name[0]
```

### Correct Column Formatting

```python
# cols 1-72: keep from XPLOR .sa line (sets chain ID at col 21 to 'A')
# cols 73-76: 4 spaces (overwrite XPLOR segment ID)
# cols 77-78: element, right-justified
# cols 79-80: 2 spaces (charge)
line = line[:21] + 'A' + line[22:]              # fix chain ID
line = line[:72] + "    " + f"{elem:>2s}" + "  "  # fix segment + element
```

### Complete Output Script Pattern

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

### Troubleshooting

| Symptom | Root Cause | Fix |
|---------|-----------|-----|
| PyMOL shows all coil, no helices/sheets | chain ID (col 22) is space but HELIX/SHEET reference chain A | Set col 22 to "A" |
| PyMOL shows all coil despite chain=A | **No HELIX/SHEET records at all** — CHARMM-generated PDBs (e.g., `1d3z_1_charmm.pdb`) and XPLOR `.sa` files lack secondary structure records | Copy HELIX/SHEET from a standard PDB entry (e.g., `1D3Z.pdb` from RCSB). Same protein = same secondary structure annotation applies. |
| PyMOL still no secondary structure after adding HELIX/SHEET | HELIX/SHEET residue names don't match atoms (e.g., HIS vs HSD) | Verify resName consistency between reference and .sa files; if resNames differ, remap before writing |
| Element column shifted / wrong position | XPLOR segment ID "A" at cols 73-76 not removed | Use `line[:72]` not `line[:76]` as base |
| ANI pseudoatoms in output | Not filtering resid 5000 | Skip lines with `'ANI' in line[17:20]` |

**Important**: HELIX/SHEET records should be placed **after** the REMARK header and **before** the first MODEL/ATOM record. For multi-model PDBs, they appear once before MODEL 1 (not repeated per model). For average structures, they appear once before the ATOM lines.
