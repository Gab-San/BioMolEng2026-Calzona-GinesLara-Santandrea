# Repository guidance

## Scope

This repository investigates thermostable mutations of yeast cofilin (1COF). Its automated workflow uses Bash for orchestration, FoldX for mutation analysis and model construction, VMD/Tcl for structure preparation and trajectory analysis, NAMD for molecular dynamics, and Python/Poetry for plotting. Preserve the existing scientific parameters and workflow unless the task explicitly changes them. Do not run simulations or modify molecular input data or generated results merely to update documentation.

## Q-value analysis and plotting

- When an analysis changes the mathematics, state the formula and define its indices, contributing runs, normalization, and treatment of missing values. If the user asks to approve the formula before coding, render it and wait for explicit approval.
- Verify assumptions against the saved analysis tables. Use `analysis/qvalue.dat` for overall Q and `analysis/qvalue_per_residue/residue_*.dat` for per-residue Q. Select the final quarter by saved frame index, starting at `floor(0.75 * n) + 1` in one-based notation, then discard non-finite Q values. For per-residue means across runs, average the usable frames within each run first and give each contributing run equal weight for that residue.
- Keep run discovery, data loading, calculation, and rendering separate. Reuse the grouping rules in `eda/mutation_groups.py` and the run-mean boxplot statistics in `eda/q_boxplot_stats.py`. Amino-acid groups use the introduced residues, and structural groups use the substituted positions. Multi-point variants spanning groups are `mixed`, and unassigned structural positions are `rest`.
- Describe duration choices, defaults, required flags, and exclusive options in `--help`. Overall-Q plots select WT and mutant durations independently. Per-residue 1 ns plots require class or region grouping and show the WT mean in every facet where it is defined. The 10 ns view shows separate WT and DA18E boxes at each residue.
- Use one run mean per observation in replicate boxplots. Show a dotted mean, solid median, 25th and 75th percentiles, and whiskers ending at the observed extremes within the mean ± two sample standard deviations. Plot observations beyond that interval as outliers. Use the sample denominator `number of contributing runs - 1` and omit the SD band for a single WT run. In the 10 ns per-residue view, show WT through its boxes. The horizontal WT line and shaded band belong to the overall-Q view.
- Keep tables aligned and label plot markers in the legend. In faceted per-residue comparisons, mark missing WT Q only where a mutant in the same facet has a usable mean. Verify CLI behavior and render representative plots from saved data.
- When a documented definition changes, update `docs/per-residue-q-notation.tex` and rebuild `docs/per-residue-q-notation.pdf` together. Reuse existing symbols consistently, distinguish overall Q from per-residue Q, and inspect the rendered equations and page placement.

## Architecture documentation

Maintain four version-controlled Markdown files under `docs/architecture/`, each with one primary fenced `mermaid` diagram and concise explanatory notes. Create them if missing. The diagrams describe the **actual current implementation**, not an idealized or proposed architecture. Source code and configuration take precedence over outdated documentation. Keep proposed architecture separate and explicitly labelled.

| File | Mermaid notation | Required content |
| --- | --- | --- |
| `components.md` | `flowchart LR` | Logical components, responsibilities, external executables, and labelled dependencies or interfaces. Group related scripts rather than showing every function. |
| `sequence.md` | `sequenceDiagram` | Chronological calls from the pipeline entry point through stages and external tools; show normal, manual-mutation and wild-type branches using `alt`/`else`, and repeated processing using `loop` where appropriate. |
| `data-flow.md` | `flowchart TD` | Pipeline activities, decisions, loops where useful, inputs, outputs and intermediate artifacts. Distinguish operations from files; label relevant transformations and paths. |
| `packages.md` | `flowchart LR` with `subgraph` | Repository directories, executable scripts, configuration and shared resources, with actual cross-directory dependencies. This is a package-style diagram, not a claim that the directories are importable Python packages. |

### Repository-specific starting points

Inspect the current files rather than assuming this inventory is exhaustive or permanently correct:

- `pipeline/scripts/pipeline.sh`: orchestration, CLI flags `-k`, `-p`, `-g`, `-m`, `-w`.
- `pipeline/scripts/{repair,position_scan,build_model,preprocess,simulate,postprocess}.sh`: individual execution stages.
- `pipeline/{cof.pgn,cpu.conf,gpu.conf,amino_acid_codes.txt}`: preparation, simulation and mutation configuration.
- `common/`: original `1COF.pdb`, force-field resources, Tcl analysis scripts and Python plotting utilities.
- `eda/`: exploratory analysis scripts; do not imply they run in the main pipeline unless the code shows it.
- `wt/`: wild-type structures and configurations; distinguish this directory from the automated `-w` branch.
- `ref/`, `references/`, `aux/`: reference or auxiliary resources; show runtime dependencies only if evidenced.
- `pyproject.toml`, `poetry.lock`: Python environment and dependencies.

For data flow, trace the repaired PDB, ranked `sorted_positions.txt`, per-mutation models, preprocessed PDB/PSF files, simulation DCD trajectories, analysis data and plots. Include the `pipeline/output/` stage directories as logical artifact locations, not as source packages. Verify actual paths, branch conditions, reused inputs, and tool invocations against scripts and configuration. Do not infer successful error handling where none exists. Distinguish calls/imports, data flow and containment in the legend or edge labels.

### Diagram conventions

- Use Mermaid only; prefer ordinary flowcharts and sequence diagrams supported by GitHub. Do not introduce PlantUML, Structurizr or a diagram-specific runtime dependency.
- Use stable node identifiers, readable labels, consistent terminology and the minimum detail required to explain architecture. Use repository-relative paths in notes to link important nodes to implementation files.
- Avoid secrets, absolute machine-specific paths, individual atom/residue records and large output inventories. Represent repeated mutation outputs with `<mutation>` placeholders in prose or safely quoted labels.
- Do not invent dependencies or depict a proposed design as implemented. Mark uncertain relationships explicitly and explain why they cannot be established.
- Avoid unnecessary churn: preserve existing layout, identifiers and content when still accurate. Keep each diagram independently understandable.

## Manual diagram refresh

On the first architecture-related task, create the four documentation files and a root `Makefile` (or extend an existing one without replacing its targets). Provide these phony targets:

| Command from repository root | Scope |
| --- | --- |
| `make diagrams` | All four diagrams |
| `make diagram-component` | `components.md` only |
| `make diagram-sequence` | `sequence.md` only |
| `make diagram-data-flow` | `data-flow.md` only |
| `make diagram-package` | `packages.md` only |

Implement these targets as thin wrappers around the authenticated Codex CLI (`codex exec --sandbox workspace-write`). Example Makefile implementation (recipe indentation must use tabs):

```makefile
.PHONY: diagrams diagram-component diagram-sequence diagram-data-flow diagram-package

diagrams:
	codex exec --sandbox workspace-write 'Read AGENTS.md. Refresh all four architecture diagrams from the current working tree. Diagram-only task: edit only the four documented Markdown files. Do not run make or invoke another agent.'

diagram-component:
	codex exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/components.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'

diagram-sequence:
	codex exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/sequence.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'

diagram-data-flow:
	codex exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/data-flow.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'

diagram-package:
	codex exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/packages.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'
```

A diagram-only task may create the requested documentation directory and target file(s), but must not modify source code, configuration, other documentation, Git state or the Makefile. Inspect the current working tree, including relevant uncommitted changes. Never revert manual edits. Do not overwrite unrelated user changes. Do not start scientific workloads. If Codex CLI is unavailable or unauthenticated, report the blocker; do not silently substitute an inaccurate static diagram.

These are AI-assisted refresh commands, not deterministic source-to-diagram generators. They require a working Codex CLI, authentication and service access; review the resulting Git diff. In an existing Codex session, the equivalent request is `Refresh the component diagram according to AGENTS.md` (or sequence, data-flow, package, all four).

## Mandatory synchronization after AI code changes

1. Before editing code, inspect the existing diagrams and the relevant source. If a change would alter module boundaries, external interfaces, stage ordering, data contracts or repository layout beyond the requested scope, seek user approval before implementing that additional design change.
2. After editing code or configuration, inspect the actual diff and reassess **all four** diagram views against the resulting implementation, including relevant existing manual changes.
3. Update every affected diagram in the same changeset; leave unaffected diagrams unchanged. If any diagram is missing, create it during the initial architecture bootstrap. Do not defer required updates to a later task.
4. Perform these updates directly in the current agent session. Do not invoke the Makefile refresh targets from inside Codex, to avoid recursive agent execution.
5. Validate Mermaid syntax with an available Mermaid renderer (e.g. Mermaid CLI `mmdc` on extracted fenced blocks), when installed. Otherwise inspect syntax and explicitly report that rendering was not tested. Check node/edge semantics and file references against source regardless of renderer availability. Review the final diff for unrelated edits.
6. In the final task report, state which diagrams were updated, which were checked and unchanged, and any unresolved discrepancies or validation limitations. A code task is not complete until this review has been performed.

Do not change source code merely to make it agree with a diagram. Diagram updates describe implementation changes; they do not authorize additional architectural modifications.
