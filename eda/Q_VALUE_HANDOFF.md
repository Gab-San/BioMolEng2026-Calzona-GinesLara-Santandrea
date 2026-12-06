# Cofilin Q-value plot handoff

## Task for Codex on the checkout with the data

Update `eda/plot_mutation_positions.py` to generate both Q-gain plots from the **real overall Q values produced by the current pipeline**. Run the updated script on the actual data and save the two plots under `eda/output`. The current image-based plots were a workaround for missing mutant data. Replace those estimates with the real-data plots.

The repository and PDF references changed after the original plots were made. Start by inspecting the target checkout’s instructions, analysis scripts, data hierarchy, and current structural reference PDF. Treat the paths, constants, and file formats described below as historical context. The new checkout determines the input paths, variant naming, structural ranges, and residue-numbering convention. If several PDFs are present, identify the current source for the structural region definitions from the project documentation or code. Ask which one to use if the checkout leaves that genuinely ambiguous.

## Inputs and Q definition

- The existing script already has a `--q-weighted` mode and an overall-Q reader. Adapt those to the current data. The old layout was `pipeline/output/postprocessed/<variant>/analysis/qvalue.dat`, with tab-separated `Time (ps)` or `Time (ns)` and `Q` columns. The old `eda/plot_qvalues.py` used the final 2500 ps, including the frame at the window boundary. Verify the current pipeline’s overall-Q definition, window, time units, and aggregation against its code or documentation. If it still uses that window, take the arithmetic mean of the per-frame overall Q values over the final 2500 ps for each run.
- The historical overall Q was a fraction of retained native atomic contacts, produced by `common/atomq.tcl`. The JPEG fallback instead averaged digitized per-residue Q over positions shared by a mutant and WT. Use the actual pipeline’s overall-Q signal for this task. If the available files contain only per-residue values and there is no verified way to reconstruct overall Q, report the missing input before treating any residue average as overall Q.
- Use WT from the same experiment and analysis protocol as the mutants. Check for missing or ambiguous files and report the affected variants. A missing value is distinct from a measured gain of zero. The old checkout ignored both pipeline output directories and `eda/output`, so a Git push alone may omit the input data and JPEG. The real-data workflow should run without the JPEG.
- The requested cohort is the 15 standalone single-point mutants in the original comparison legend, plus WT as the baseline. Map these identities to the current naming convention as needed. The labels were `GA139F`, `GA139M`, `GA139P`, `GA139Y`, `KA23R`, `LA112F`, `PA94D`, `SA137L`, `SA89L`, `SA89M`, `TA117L`, `TA44L`, `TA87I`, `VA132L`, and `VA95P`. Exclude combined mutants. Count each distinct standalone substitution once, including separate substitutions at the same position.

## Calculation and plots

For each retained single-point mutant, calculate `gain = max(0, 100 * (mean_Q_mutant - mean_Q_WT) / mean_Q_WT)`. Apply the zero floor **before** averaging across substitutions. A decrease still contributes one observation, with value zero. For example, signed gains of `+1%`, `+3%`, and `−2%` at one position give a bar of `(1 + 3 + 0) / 3 = 1.33%`.

1. **Residue-position plot.** Show the mean gain across substitutions at each mutated position. Color the bars and region track using the structural regions in the current PDF, with gray for residues outside named regions.
2. **Four-category plot.** Show the mean gain across all individual substitutions in each category. Pool substitutions directly so a position with four substitutions contributes four observations. Use these categories in order.

   - **Inside edge.** The first and last 10% of each named region, using inclusive residue ranges. The existing convention rounds each edge to the nearest whole residue, with a minimum of one residue.
   - **Region interior.** Named residues beyond the inside edges.
   - **Outside edge.** Extend each edge by the same number of residues into the neighboring unassigned sequence. Stop at a named region or the protein terminus. Count a residue reached by both flanks of a gap once.
   - **Other unassigned residues.** The remaining positions outside named regions and outside edges.

The old script’s `REGIONS` came from the Figure 1b caption of the then-used `references/Yeast Cofilin.pdf`. Its `PROTEIN_LENGTH = 143`, residue ranges, axis ticks, FoldX-style chain parsing, and overlap at residue 33 reflect that checkout. Verify or replace them using the **new PDF and the current data’s residue numbering**. Check any overlap explicitly so each substitution enters exactly one of the four categories.

## Completion checks

- Confirm the script reads WT and the intended single-point Q data through the current directory structure. Verify the analysis window and one mutant’s mean Q and gain against the underlying values.
- Verify that decreases remain in the denominator, group means use per-substitution observations, and each eligible substitution is assigned to exactly one category. A category with zero eligible substitutions has an undefined mean.
- Generate and inspect both plots. Use **Average gain relative to WT (%)** on the y-axis. Retire the JPEG-based gain plots as the current result. The separate, unweighted substitution-count plots serve a different purpose.
- Report the paths of the updated script and plots, the data and PDF used, and any unresolved naming, missing-data, or numbering issues.
