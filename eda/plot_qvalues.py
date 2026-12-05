from argparse import ArgumentParser
from pathlib import Path
import re
import matplotlib.pyplot as plt
import numpy as np
parser = ArgumentParser()
parser.add_argument("mutations", nargs="*", help="Mutation folders to plot in the given order")
parser.add_argument("-l", action="store_true", help="Compare 10 ns mutants (default: 1 ns mutants)")
args = parser.parse_args()
requested = args.mutations
eda = Path(__file__).resolve().parent
postprocessed = eda.parent / "pipeline/output/postprocessed"
wt_source = postprocessed / "10_ns"
source = wt_source if args.l else postprocessed / "1_ns"
wt_run = re.compile(r"WT(?:_[1-9][0-9]*)?")
run_suffix = re.compile(r"_[1-9][0-9]*$")
wt_replicates = sorted(path for path in wt_source.iterdir()
                       if wt_run.fullmatch(path.name) and (path / "analysis/qvalue.dat").is_file())
mutant_runs = sorted((path for path in source.iterdir()
                      if not wt_run.fullmatch(path.name) and (path / "analysis/qvalue.dat").is_file()),
                     key=lambda path: (path.name.count("_"), path.name))
variants = wt_replicates + mutant_runs
if requested:
    available = {run_suffix.sub("", path.name) for path in variants}
    if missing := set(requested) - available:
        parser.error("Unknown mutation folders: " + ", ".join(sorted(missing)))
    variants = [path for path in variants if run_suffix.sub("", path.name) in requested or wt_run.fullmatch(path.name)]
labels, samples = [run_suffix.sub("", path.name) for path in variants], []
wt_window_ps, mutant_window_ps = 2500, 2500 if args.l else 250
for variant in variants:
    is_wt = wt_run.fullmatch(variant.name)
    time, q = np.loadtxt(variant / "analysis/qvalue.dat", skiprows=1, usecols=(0, 1), unpack=True)
    # Legacy pipeline tables used 10 ps per frame for trajectories saved every 0.5 ps.
    if time.size > 1 and np.allclose(np.diff(time), 10.0):
        time *= 0.5 / 10.0
    window_ps = wt_window_ps if is_wt else mutant_window_ps
    samples.append(q[time >= time.max() - window_ps])
wt_means = [
    sample.mean() for label, sample in zip(labels, samples)
    if wt_run.fullmatch(label)
]
if not wt_means:
    raise ValueError("No WT runs found for the Q-value reference.")
wt_mean = np.mean(wt_means)
wt_band = 2 * np.std(wt_means)
by_label = {}
for label, sample in zip(labels, samples):
    by_label.setdefault(label, []).append(sample.mean())
labels = requested or [label for label in by_label if label != "WT"]
fig, ax = plt.subplots(figsize=(max(8, 0.53 * len(labels)), 5.5), layout="none")
ax.plot(labels, [np.mean(by_label[label]) for label in labels], "ko")
ax.axhspan(wt_mean - wt_band, wt_mean + wt_band, color="tab:blue", alpha=0.2, label="WT mean ± 2 SD")
ax.axhline(wt_mean, color="tab:blue", linestyle="--", label="WT mean")
ax.set(xlabel="Mutation", ylabel="Mean Q value",
       title=f"Mean Q over the final {wt_window_ps} ps for WT and {mutant_window_ps} ps for mutants")
ax.tick_params(axis="x", labelrotation=90)
ax.legend()
# Measure the rotated labels before asking constrained layout to fit them.
fig.draw_without_rendering()
label_height = max((tick.get_window_extent().height for tick in ax.get_xticklabels()), default=0) / fig.dpi
fig.set_figheight(max(fig.get_figheight(), 4 + label_height))
fig.set_layout_engine("constrained")
(eda / "output").mkdir(exist_ok=True)
filename = f"qvalue_boxplots{'_10_ns' if args.l else ''}{'_selected' if requested else ''}.png"
fig.savefig(eda / "output" / filename, dpi=180)
