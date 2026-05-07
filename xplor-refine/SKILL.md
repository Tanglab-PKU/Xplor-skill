---
name: xplor-refine
description: >
  Guided XPLOR-NIH iterative refinement workflow. Takes experimental
  restraints and starting coordinates, writes correct XPLOR Python
  scripts, runs them on the server, analyzes output, and iterates toward
  a converged ensemble. This skill provides the PROCEDURAL knowledge
  (workflow, decision trees, diagnostics). For API details on specific
  XPLOR functions, consult the xplor-nih skill.
  Trigger when the user asks to: refine a structure from scratch, start
  a new refinement project, debug a failed XPLOR run, improve convergence
  or violation statistics, analyze refinement output, iterate on protocol
  parameters, or set up an ensemble refinement.
  Also trigger on: "refinement workflow", "iterate refinement",
  "debug XPLOR", "improve convergence", "analyze violations",
  "tune parameters", "new refinement", "run refinement", "check output",
  "Q-factor", "violation analysis", "acceptance rate", "refine this".
allowed-tools: Read, Write, Edit, Bash, Grep, Glob
argument-hint: "[phase] [script.py] [--quick] [--ensemble N]"
---

# XPLOR Iterative Refinement Workflow

## Overview

This skill guides a six-phase iterative refinement loop:

```
GATHER -> PLAN -> GENERATE -> RUN -> ANALYZE -> ITERATE -> (back to PLAN or GENERATE)
```

The existing `xplor-nih` skill is the **API reference** — consult it
whenever you need function signatures, parameter details, or code snippets.
This skill is the **workflow engine** — it tells you what to do, in what
order, and how to diagnose and fix problems.

Set `XPLOR_DIR` to your XPLOR-NIH installation path, or update the path
references below to match your server. The binary is `$XPLOR_DIR/bin/xplor`.

Keep a working project directory with `toppar/` (symlink to
`$XPLOR_DIR/toppar`), `input/` (PSF, PDB, restraint tables), and
`out/` (output). Example scripts named `refine.py` (single-structure)
and `refine_ensemble.py` (ensemble) should live in this directory.

---

## Refinement Methodology: Principles from Practice

These principles are distilled from the evolution of ~40 XPLOR refinement
scripts written by an experienced NMR spectroscopist. They capture the
*strategic* thinking behind protocol design — not just what buttons to
push, but *in what order* and *what to watch for*.

### Principle 1: Single First, Ensemble Second

Never start with ensemble refinement. The first goal is a converged
single-structure protocol:

```
Single-structure passes → dial in Da/Rh, force constants, temperature
    │
    └─ Only when NOE/RDC violations are acceptable
       → Add EnsembleSimulation layer (N=2)
```

Ensemble refinement amplifies any problem in the underlying protocol —
if single-structure doesn't converge, ensemble N=2 will be worse.
Feed the **best single-structure output PDB** as the starting
coordinates for ensemble.

### Principle 2: Start Loose, Tighten Progressively

Parameters should follow a **loose→tight** trajectory across runs,
never the reverse:

| Parameter | Start | Why Loose First | Tighten When |
|-----------|-------|-----------------|-------------|
| RAPPot tol | 4–10 A | Let members explore different orientations | Members consistently diverge (>3 A RMSD) or after 2–3 stable runs |
| NOE scale end | 30 | Avoid over-constraining at expense of geometry | Violations > 10% of restraints |
| CDIH threshold | 2–5 deg | TALOS predictions have intrinsic uncertainty | CDIH violations < 10 |
| RDC scale end | 0.1 | Let tensor orientation settle first | Q-factor > 0.3 after tensor calibration |
| Rg ramp end | 0.5–1.0 | Avoid compressing flexible tails | Structure expands beyond expected Rg |
| Annealing init_t | 3000K | Need kinetic energy to escape local minima | Structures too divergent (RMSD > 4 A to average) |

The canonical RAPPot path: **4 → 10 → 0.5**. tol=4 was too tight early,
tol=10 was too loose, tol=0.5 was the final answer reached after observing
member behavior. Don't jump straight to the tightest value — watch what
the ensemble does first.

### Principle 3: Tensor Parameters Need Calibration

Da and Rh are NOT "set and forget." A real refinement project tried:

```
phage:  20/0.3 → 14/0.2          (Da dropped 30%)
bicell: 15/0.2 → 25/0.6 → -22/0.5 (sign flip + magnitude change)
```

Calibration approach:
1. Start with literature values or rough estimates (Da=+-15 Hz, Rh=0.2-0.5)
2. Run single-structure refinement with `varyDa, varyRh`
3. Check converged Da/Rh values in output — are they stable across structures?
4. If Da drifts dramatically or Q-factor stays high, adjust initial estimates
5. **Da sign matters**: sign flips are physically meaningful (tensor
   orientation relative to magnetic field)

Always run `calcTensorOrientation` at the start of each structure's
high-temp phase so the tensor starts in a sensible orientation for the
current coordinates.

### Principle 4: Iterate Starting Structures

Each round's output feeds the next round's input:

```
Round 1: raw starting PDB → produces testA_*.pdb
Round 2: best testA_*.pdb  → produces testC_*.pdb
Round 3: best testC_*.pdb  → produces testf_*.pdb
...
```

Criteria for picking the next starting structure:
- Lowest total energy among accepted structures
- Fewest restraint violations (NOE + CDIH)
- Best RDC Q-factor
- Closest to average structure (lowest RMSD to ensemble average)

Adopt a naming convention like `round3_struct42.pdb` to keep provenance
traceable.

### Principle 5: Change One Thing at a Time

Each variant should change **exactly one thing**:
```
refine_v1.py → refine_v1_tol4.py (tol changed) → refine_v1_newPDB.py (PDB changed)
```

This discipline makes it possible to attribute changes in output to
specific parameter changes. If you change three things at once and
results improve, you don't know which change helped.

### Principle 6: Run Parallel Exploration Branches

When a parameter regime isn't converging after 2-3 cycles, explore
2-3 different regimes simultaneously rather than continuing to tweak
a dead-end path. If one branch succeeds, you've saved time.

### Principle 7: XPLOR Version Matters

API behaviors changed between versions:

| Feature | XPLOR <= 3.4 | XPLOR >= 3.8 |
|---------|-------------|-------------|
| RDC built-in ensemble averaging | **No** — must wrap in `AvePot` | **Yes** — do NOT wrap in `AvePot` |
| EnsembleSimulation | Available | Available (same API) |

**Always check which XPLOR version is installed** and use the correct
API patterns. Run `xplor -version` to confirm.

---

## Phase 1: GATHER — Information Collection

Before writing any code, collect these inputs from the user. Present a
structured summary for confirmation before proceeding.

### 1.1 Refinement Type
- **Single-structure**: one conformer, standard NMR refinement
- **Ensemble**: N > 1 copies modeling conformational heterogeneity
  - If ensemble, what N? (typically 2-4)
  - Does a pre-refined single structure exist? (Ensemble MUST start from one.)

### 1.2 Structural Inputs
- PSF file(s) — one per chain/domain or single complex PSF
- Starting PDB coordinates
- Parameter file (default: `toppar/protein-3.2.par`)
- Domain/chain info: segids, residue ranges, any flexible tails to exclude

### 1.3 Restraint Tables
- NOE tables (list all files + types: intermolecular, intramolecular, ambiguous, H-bond)
- RDC tables — for EACH table ask: which medium? which domain/chain? which nuclei (NH, CH, COCA, NCO, CACO)?
- Dihedral tables (TALOS-derived)
- HBDA/HBDB tables (hydrogen bond restraints)
- Any other restraints (J-coupling, PRE, Rg targets)

### 1.4 Alignment Media (for RDCs)
- List of media (phage, bicelle, PEG, etc.)
- Which medium couples to which domain?
- Initial Da and Rh estimates for each medium (if known; otherwise use defaults: Da=+-15, Rh=0.2-0.5)

### 1.5 Run Parameters
- Number of structures: quick=2, production=100, or custom
- SMP CPUs (default: 8, or check with `nproc`)
- Output directory for PDBs and log files

### 1.6 Validation
- Verify every file path exists before proceeding
- Check PSF/PDB consistency (segids, residue numbers match restraint tables)
- Warn if files are symlinks to root-owned directories (may be read-only)

**If any information is missing, ask the user before proceeding.**

---

## Phase 2: PLAN — Protocol Design

Based on gathered inputs, design the protocol. Present the plan to the user
before generating code.

### 2.1 Structural Protocol Decision Tree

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

### 2.2 Default Force-Constant Parameters

Use these defaults unless the user overrides:

| Restraint | Ramp Range (start->end) | Pot Type | Threshold |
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

### 2.3 Tensor Configuration

- Initial Da/Rh from user estimates (or defaults: phage Da=14,Rh=0.2; bicelle Da=-22,Rh=0.5)
- Standard: `setFreedom("varyDa, varyRh")` — refine both during run
- Ensemble: `setEnsembleDa(1)`, `setEnsembleRh(1)`, then `esim.sync()`, then spread/scale config (see xplor-nih skill for exact code)

### 2.4 Annealing Schedule

Default: `initTemp=3000, finalTemp=25, tempStep=12.5`
High-temp phase: 5000 steps, 50 ps, CA-only repulsion
Cooling: 200 steps per temperature, 0.5 ps per step

---

## Phase 3: GENERATE — Script Writing

**Never write from scratch.** Adapt a working template — either from
`$XPLOR_DIR/eginput/` examples or from a previous successful refinement
in your project.

### 3.1 Script Structure (14 sections, in order)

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

### 3.2 Critical Correctness Checklist

Before running, verify ALL of these:

1. `initRandomSeed()` called **before** `EnsembleSimulation()`
2. `EnsembleSimulation()` created **before** any Pot or IVM
3. NOE: uses `setPotType("soft")`
4. RDC: `scale_toNH()` called after creation
5. Ensemble: RDC is **NOT** wrapped in `AvePot` (for XPLOR >= 3.8; for 3.4, it MUST be)
6. Ensemble: tensors have `setEnsembleDa(1)`, `setEnsembleRh(1)`, `esim.sync()`, spread/scale config
7. Ensemble: `tensorPots` added to main `potList`
8. Uses `RepelPot` (NOT `initNBond` + `XplorPot("VDW")`) to avoid parameter duplication
9. `fixupCovalentGeom()` called before any dynamics
10. `protocol.massSetup()` called before IVM topology setup

### 3.3 Adaptation Rules

- **Adding a new medium/domain tensor**: add entry to `media` dict with `create_VarTensor(name)`, then add corresponding entries to `rdc_defs`
- **Adding NOE tables**: add `create_NOEPot(name, file)` entries to the `noe` PotList
- **Removing a restraint type**: delete its Pot creation AND its ramp entry
- **Changing parameter file**: update the `PARAM` variable
- **For ensemble**: consult xplor-nih skill for exact `AvePot`, `RAPPot`, and tensor ensemble config code

---

## Phase 4: RUN — Execution

### 4.1 Environment Setup

```bash
export LD_LIBRARY_PATH=$XPLOR_DIR/bin.$(uname -m)/xlibs:$LD_LIBRARY_PATH
# or, if xlibs is at a different path:
export LD_LIBRARY_PATH=$XPLOR_DIR/bin.Linux_x86_64/xlibs:$LD_LIBRARY_PATH
```

### 4.2 SMP May Not Work on All Servers

On some Linux systems, the XPLOR wrapper script redirects `/etc/passwd` to
stdin for localhost child processes in SMP mode, causing Python to parse
system file contents as code. If you see `SyntaxError` involving passwd
content or "irregular exit" on all processes, **run without `-smp`**.

### 4.3 Watch for `-i` Flag Leakage

On some systems the XPLOR wrapper does not consume the `-i` flag, leaking
it to `xplor.parseArguments()`. If you see "unrecognized option: -i",
use positional script name:

```bash
# If this fails with "unrecognized option: -i":
xplor -py -i script.py -quick
# Use this instead:
xplor -py script.py -quick
```

### 4.4 ALWAYS Quick Test First

```bash
$XPLOR_DIR/bin/xplor -py script.py -quick -o out/test_quick.out
```

This catches import errors, missing files, and API mistakes in ~30 seconds
instead of wasting hours on a long run. **Do not skip this step.**

If the quick test fails, diagnose the error (see Phase 6) before proceeding.

A quick test that completes through the full annealing cycle (down to ~0K
with "Powell::step: irregular exit" warnings) and writes PDB output files
is considered successful — the "irregular exit" messages are common and
non-fatal.

### 4.5 Full Production Run

```bash
$XPLOR_DIR/bin/xplor -py script.py -o out/run.out
```

- If SMP works on your system, add `-smp N` (N = `nproc` or 8)
- Expected duration: ~20 min for 2 structures (quick), ~15 hours for 100 (single-threaded)
- For runs >5 min, use `run_in_background` and notify when done
- Monitor with: `grep "AnnealLoop\|Structure\|accepted" out/run.out | tail -20`

### 4.6 Common Runtime Errors

| Error | Likely Cause |
|-------|-------------|
| `ImportError: No module named X` | Typo in import or module not in XPLOR python path |
| `IOError: ... No such file` | File path is relative to working directory; use absolute paths or verify cwd |
| `unrecognized option: -i` | The `-i` flag leaked through wrapper; use positional script name |
| `SyntaxError` with `/etc/passwd` content | SMP mode broken on this server; run without `-smp` |
| `Segmentation fault` at startup | Corrupted PSF or wrong LD_LIBRARY_PATH |
| `corrupted size vs. prev_size` (glibc heap) | Memory corruption; try different random seed |
| `Atom selection returned 0 atoms` | Wrong segid or selection syntax; verify PDB segids match restraints |
| `Parameter XX not found` | Wrong parameter file for residue types in PSF |
| `genTopParFilename: could not find` | Wrong working directory; must run from project root (where `toppar/` lives) |

---

## Phase 5: ANALYZE — Output Parsing

### 5.1 Extract Key Metrics

Use these grep patterns on the output file:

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

### 5.2 Threshold Reference Table

| Metric | Good | Warning | Bad | Action if Bad |
|--------|------|---------|-----|---------------|
| BOND energy | <100 | 100-1000 | >1000 | Check param loading; switch to RepelPot |
| ANGL/IMPR energy | <5/res | 5-10/res | >10/res | Longer minimization; check geometry |
| NOE violations | <20 | 20-50 | >50 | Increase NOE scale (30->50) or sampling |
| CDIH violations | <10 | 10-20 | >20 | Increase CDIH scale (200->400) or loosen threshold (2->5) |
| RDC Q-factor | <0.3 | 0.3-0.5 | >0.5 | Adjust tensor Da/Rh or orientation |
| Acceptance rate | >40% | 20-40% | <20% | Loosen accept() thresholds |
| RMSD to average | <1.5 A | 1.5-2.5 A | >2.5 A | Increase sampling or check convergence |
| Ensemble member RMSD | <1.5 A | 1.5-2.5 A | >2.5 A | Tighten RAPPot tol (0.5->0.3); check pre-refinement |

### 5.3 Structural Sanity Checks

- **BOND energy > 1e6 or NaN**: parameter duplication (initNBond + initParams). Switch to RepelPot.
- **Total energy decreasing then exploding**: ramp too aggressive; reduce end values or slow cooling.
- **All structures identical**: random seed not working; check `initRandomSeed` placement.
- **All structures rejected**: `accept()` too strict; loosen violation thresholds.
- **VDW energy large positive**: bad atomic clashes; check starting structure geometry.
- **"Powell::step: irregular exit: Line search abandoned"**: COMMON AND NON-FATAL. These warnings appear during energy minimization and do NOT indicate a problem. The run is successful as long as PDB output files are written and the temperature reaches ~0K.

### 5.4 Present Results

After analysis, present the user with a clear table:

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

## Phase 6: ITERATE — Decision Loop

Map each symptom to a specific fix, then loop back to the appropriate phase.

### Decision Tree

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

### Iteration is Normal

3-5 cycles is typical for dialing in a new protocol. Each cycle should
improve at least one metric. If a change makes things worse, revert it
before trying something else. Only change ONE parameter at a time.

**Starting structure iteration**: after each successful single-structure
run, identify the best output PDB (lowest energy + fewest violations +
best Q-factor) and use it as the `initCoords` input for the next round.
This is often the single most effective optimization — more impactful
than fine-tuning force constants.

**When to branch**: if after 2-3 cycles a parameter regime isn't
converging, start a parallel exploration branch with different initial
Da/Rh values or a different annealing schedule, rather than continuing
to tweak a dead-end path.

**When to escalate to ensemble**: only after single-structure refinement
produces consistent, low-violation structures (NOE violations < 20,
CDIH violations < 10, RDC Q < 0.3) across multiple rounds with different
starting structures. If these metrics can't be met in single-structure
mode, ensemble refinement will not help — the problem is in the
restraint set or tensor model, not in conformational sampling.

---

## Quick Reference: Common Fix Recipes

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
