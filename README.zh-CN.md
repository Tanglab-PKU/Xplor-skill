中文文档 | [English](README.md)

# Xplor-skill

用于 XPLOR-NIH NMR 结构精修的 Claude Code 技能。两个互补的技能，可将 Claude 转变为 XPLOR-NIH 专家助手。

## Skills

| Skill | Role | When to use |
|-------|------|-------------|
| `xplor-nih` | **API 参考** — 函数签名、参数表、代码片段 | "How do I create an RDCPot?", "What's the syntax for StructureLoop?" |
| `xplor-refine` | **工作流引擎** — 协议设计、诊断、迭代精修 | "Refine this structure", "Why are my NOE violations high?", "Set up ensemble refinement" |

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

- **XPLOR-NIH** 已安装（版本 3.4+）。将 `XPLOR_DIR` 设置为你的安装路径，
  或编辑 SKILL.md 文件以硬编码你的路径。
- **Claude Code**（Anthropic CLI）。
- **NMR 数据**：PSF 拓扑文件、起始 PDB 坐标，以及约束表
  （NOE、RDC、二面角、HBDA）。

## Configuration

首次使用前，请在技能文件中更新以下路径，或设置环境变量：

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
├── README.md
├── xplor-nih/
│   ├── SKILL.md              # API reference skill
│   └── references/
│       └── potlist.md        # Quick PotList construction reference
├── xplor-refine/
│   ├── SKILL.md              # Iterative workflow skill
│   └── references/
│       └── pure-rdc-lessons.md  # Pure RDC refinement lessons (quantitative)
└── examples/
    └── (example scripts)
```

## Methodology

`xplor-refine` 技能编码了从约 40 个
XPLOR 精修脚本中提炼出的七条原则：

1. **先单结构，后 ensemble** — 在添加副本之前先收敛单结构
2. **从宽松开始，逐步收紧** — RAPPot tol: 4→10→0.5 是标准路径
3. **张量参数需要校准** — Da/Rh 不是"设置后就不用管了"
4. **迭代起始结构** — 第 N 轮的最佳输出作为第 N+1 轮的输入
5. **一次只改一件事** — 便于归因分析
6. **并行探索分支** — 同时尝试不同的参数方案
7. **XPLOR 版本很重要** — RDC+AvePot 在 3.4 中正确，在 3.8 中错误

来自纯 RDC 精修的额外经验（泛素、Pf1+bicelle）：
- **200K 退火** 适用于无 NOE 的折叠起始结构（而非 3000K 或甚至 500K）
- **在组合运行中按对齐介质区分 RDC 权重**
- **纯 RDC ensemble 在 XPLOR 3.8 上不可行** — 参见 `xplor-refine/references/pure-rdc-lessons.md`

## Server-Specific Notes

技能文件包含关于常见 XPLOR 怪癖的说明。有些是通用的，
有些是特定于服务器的。特别是：

- **Linux 上的 SMP**：XPLOR 包装器可能将 `/etc/passwd` 重定向到子
  进程的 stdin，导致 Python SyntaxError。如果遇到此问题，请不使用 `-smp` 运行。
- **`-i` 标志**：包装器可能不消费 `-i`，使其泄漏到你的脚本的
  参数解析器。请使用 `xplor -py script.py`（位置参数）而不是
  `xplor -py -i script.py`。

## Contributing

如果你发现了新的 XPLOR 陷阱、有用的诊断模式，或
参数调优启发式方法，请提交 PR 以更新技能文件。
