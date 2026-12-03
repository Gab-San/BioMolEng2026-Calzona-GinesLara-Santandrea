from argparse import ArgumentParser
from pathlib import Path
import re
import matplotlib.pyplot as plt
import numpy as np
parser = ArgumentParser()
parser.add_argument("mutations", nargs="*", help="Mutation folders to plot in the given order")
requested = parser.parse_args().mutations
eda = Path(__file__).resolve().parent
source = eda.parent / "pipeline/output/postprocessed"
wt_run = re.compile(r"WT(?:_[1-9][0-9]*)?")
run_suffix = re.compile(r"_[1-9][0-9]*$")
variants = sorted((path for path in source.iterdir() if path.is_dir()),
                  key=lambda path: (path.name != "WT", path.name.count("_"), path.name))
if requested:
    available = {run_suffix.sub("", path.name) for path in variants}
    if missing := set(requested) - available:
        parser.error("Unknown mutation folders: " + ", ".join(sorted(missing)))
    variants = [path for path in variants if run_suffix.sub("", path.name) in requested or wt_run.fullmatch(path.name)]
labels, samples = [run_suffix.sub("", path.name) for path in variants], []
window_ps = 250
for variant in variants:
    time, q = np.loadtxt(variant / "analysis/qvalue.dat", skiprows=1, usecols=(0, 1), unpack=True)
    # Legacy pipeline tables used 10 ps per frame for trajectories saved every 0.5 ps.
    if time.size > 1 and np.allclose(np.diff(time), 10.0):
        time *= 0.5 / 10.0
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
fig, ax = plt.subplots(figsize=(max(8, 0.53 * len(labels)), 5.5), layout="constrained")
ax.plot(labels, [np.mean(by_label[label]) for label in labels], "ko")
ax.axhspan(wt_mean - wt_band, wt_mean + wt_band, color="tab:blue", alpha=0.2, label="WT mean ± 2 SD")
ax.axhline(wt_mean, color="tab:blue", linestyle="--", label="WT mean")
ax.set(xlabel="Mutation", ylabel="Mean Q value", title=f"Mean Q over the final {window_ps} ps")
ax.tick_params(axis="x", labelrotation=90)
ax.legend()
(eda / "output").mkdir(exist_ok=True)
filename = "qvalue_boxplots_selected.png" if requested else "qvalue_boxplots.png"
fig.savefig(eda / "output" / filename, dpi=180)
