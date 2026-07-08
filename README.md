# Xplor-skill

> English | [中文](README.zh-CN.md)

Claude Code skills for XPLOR-NIH NMR structure refinement. Two complementary
skills that turn Claude into an expert XPLOR-NIH assistant.

## Skills

| Skill | Role | When to use |
|-------|------|-------------|
| `xplor-nih` | **API reference** — function signatures, parameter tables, code snippets | "How do I create an RDCPot?", "What's the syntax for StructureLoop?" |
| `xplor-refine` | **Workflow engine** — protocol design, diagnostics, iterative refinement | "Refine this structure", "Why are my NOE violations high?", "Set up ensemble refinement" |

## Quick Start

```bash
# Install to your personal skills directory
mkdir -p ~/.claude/skills
cp -r xplor-nih ~/.claude/skills/
cp -r xplor-refine ~/.claude/skills/
```

Then in any Claude Code session, just describe what you want:
- `"Refine this PDB with the NOE and RDC tables in ./restraints/"`
- `"Analyze the XPLOR output for violations"`
- `"Set up an ensemble refinement, N=2, starting from refined.pdb"`

## Prerequisites

- **XPLOR-NIH** installed (version 3.4+). Set `XPLOR_DIR` to your installation path,
  or edit the SKILL.md files to hardcode your path.
- **Claude Code** (the Anthropic CLI).
- **NMR data**: PSF topology files, starting PDB coordinates, and restraint tables
  (NOE, RDC, dihedral, HBDA).

## Configuration

Before first use, update these paths in the skill files or set environment variables:

| What | Where to change | Default placeholder |
|------|----------------|---------------------|
| XPLOR binary | `xplor-nih/SKILL.md` line ~16 | `<XPLOR_DIR>/bin/xplor` |
| Parameter files | `xplor-nih/SKILL.md` line ~22 | `<XPLOR_DIR>/toppar/` |
| LD_LIBRARY_PATH | `xplor-refine/SKILL.md` Phase 4 | `<XPLOR_DIR>/bin.<arch>/xlibs` |
| Working directory | `xplor-refine/SKILL.md` line ~40 | your project root |

Or set a single environment variable and the skills will use it:
```bash
export XPLOR_DIR=/path/to/your/xplor-nih
```

## Repository Structure

```
Xplor-skill/
├── README.md / README.zh-CN.md
├── xplor-nih/
│   ├── SKILL.md / SKILL.zh-CN.md   # API reference skill
│   └── references/
│       └── potlist.md              # Quick PotList construction reference
├── xplor-refine/
│   ├── SKILL.md / SKILL.zh-CN.md   # Iterative workflow skill
│   └── references/
│       ├── pure-rdc-lessons.md     # Pure RDC lessons (quantitative)
│       └── pure-rdc-lessons.zh-CN.md
└── examples/
    └── (example scripts)
```

## Methodology

The `xplor-refine` skill encodes seven principles distilled from ~40
XPLOR refinement scripts:

1. **Single first, ensemble second** — converge single-structure before adding copies
2. **Start loose, tighten progressively** — RAPPot tol: 4→10→0.5 is the canonical path
3. **Tensor parameters need calibration** — Da/Rh are not "set and forget"
4. **Iterate starting structures** — round N's best output feeds round N+1
5. **Change one thing at a time** — makes attribution possible
6. **Parallel exploration branches** — try different parameter regimes simultaneously
7. **XPLOR version matters** — RDC+AvePot correct in 3.4, wrong in 3.8

Additional lessons from pure RDC refinement (Ubiquitin, Pf1+bicelle):
- **200K annealing** for folded starts without NOEs (not 3000K or even 500K)
- **Differentiate RDC weights** per alignment medium in combined runs
- **Pure RDC ensemble is not viable** on XPLOR 3.8 — see `xplor-refine/references/pure-rdc-lessons.md`

## Server-Specific Notes

The skill files include notes about common XPLOR quirks. Some are universal,
some are server-specific. In particular:

- **SMP on Linux**: the XPLOR wrapper may redirect `/etc/passwd` to child
  process stdin, causing Python SyntaxError. If you see this, run without `-smp`.
- **`-i` flag**: the wrapper may not consume `-i`, leaking it to your script's
  argument parser. Use `xplor -py script.py` (positional) instead of
  `xplor -py -i script.py`.

## Contributing

If you discover new XPLOR pitfalls, useful diagnostic patterns, or
parameter-tuning heuristics, please open a PR to update the skill files.
