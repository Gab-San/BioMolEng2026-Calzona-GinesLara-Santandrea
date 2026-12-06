#!/usr/bin/env python3

import argparse
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from plot_per_residue_q_stats import mutation_name


SCRIPT_DIR = Path(__file__).resolve().parent
Q_FILE = Path("analysis/qvalue.dat")


def parse_arguments():
    parser = argparse.ArgumentParser(description="Compare final-quarter overall Q across replicate runs.")
    parser.add_argument("mutations", nargs="*", metavar="MUTATION",
                        help="Mutation names in plot order (default: all available mutants)")
    parser.add_argument("--wt-duration", type=int, choices=(1, 10), required=True,
                        help="WT simulation duration in ns")
    parser.add_argument("--mutant-duration", type=int, choices=(1, 10), required=True,
                        help="Mutant simulation duration in ns")
    parser.add_argument("--multiple-runs-only", action="store_true",
                        help="Plot only variants with at least two finite final-quarter run means")
    parser.add_argument("--postprocessed-dir", type=Path,
                        default=SCRIPT_DIR.parent / "pipeline/output/postprocessed",
                        help="Directory containing the 1_ns and 10_ns results")
    parser.add_argument("--output-dir", type=Path, default=SCRIPT_DIR / "output",
                        help="Output directory (default: eda/output)")
    args = parser.parse_intermixed_args()
    args.mutations = list(dict.fromkeys(args.mutations))
    return args


def get_runs_by_mutation(directory, *, wild_type):
    runs = defaultdict(list)
    for path in sorted(directory.iterdir(), key=lambda path: (path.name.count("_"), path.name)):
        mutation = mutation_name(path.name)
        if (mutation == "WT") == wild_type and (path / Q_FILE).is_file():
            runs[mutation].append(path / Q_FILE)
    return runs


def read_run_mean(path):
    with path.open() as file:
        header = file.readline().split("\t")
        if len(header) < 2 or header[1].strip() != "Q":
            raise ValueError(f"Expected Q in the second column of {path}")
        q_values = np.genfromtxt(
            file, delimiter="\t", usecols=(1,), missing_values=("NA", ""),
            filling_values=np.nan, loose=False, ndmin=1,
        )
    tail = q_values[3 * q_values.size // 4:]
    finite = tail[np.isfinite(tail)]
    return float(finite.mean()) if finite.size else None


def load_run_means(mutation, paths, *, required=True):
    run_means = []
    for path in paths:
        run_mean = read_run_mean(path)
        if run_mean is not None:
            run_means.append(run_mean)
    if required and not run_means:
        raise ValueError(f"No finite overall Q values in the final quarter for {mutation}")
    return np.array(run_means)


def two_sigma_band(run_means):
    return 2 * run_means.std(ddof=1) if run_means.size > 1 else None


def boxplot_stats(mutation, run_means):
    mean = run_means.mean()
    band = two_sigma_band(run_means)
    inliers = np.ones(run_means.size, dtype=bool)
    if band is not None:
        inliers = np.abs(run_means - mean) <= band
    q1, median, q3 = np.percentile(run_means, (25, 50, 75))
    return {
        "label": mutation, "mean": mean, "med": median, "q1": q1, "q3": q3,
        "whislo": run_means[inliers].min(), "whishi": run_means[inliers].max(),
        "fliers": run_means[~inliers],
    }


def plot_boxplots(run_means_by_mutation, wt_run_means, wt_duration, mutant_duration):
    stats = [boxplot_stats(mutation, means) for mutation, means in run_means_by_mutation.items()]
    fig, ax = plt.subplots(figsize=(max(8, 0.53 * len(stats)), 5.5), layout="none")
    ax.bxp(
        stats, showmeans=True, meanline=True,
        meanprops={"linestyle": ":", "color": "tab:orange"},
        medianprops={"linestyle": "-", "color": "black"},
    )
    wt_mean = wt_run_means.mean()
    wt_band = two_sigma_band(wt_run_means)
    if wt_band is not None:
        ax.axhspan(wt_mean - wt_band, wt_mean + wt_band, color="tab:blue", alpha=0.2,
                   label="WT mean ± 2 sample SD")
    ax.axhline(wt_mean, color="tab:blue", linestyle=":", linewidth=2.5, label="WT mean")
    ax.set(
        xlabel="Mutation", ylabel="Mean Q value",
        title=f"Final-quarter overall Q by run (WT {wt_duration} ns, mutants {mutant_duration} ns)",
    )
    ax.tick_params(axis="x", labelrotation=90)
    ax.legend()

    # Allow tall mutation labels below the plot while keeping room for its data.
    fig.draw_without_rendering()
    label_height = max(tick.get_window_extent().height for tick in ax.get_xticklabels()) / fig.dpi
    fig.set_figheight(max(fig.get_figheight(), 4 + label_height))
    fig.set_layout_engine("constrained")
    return fig


def main():
    args = parse_arguments()
    wt_dir = args.postprocessed_dir / f"{args.wt_duration}_ns"
    wt_runs = get_runs_by_mutation(wt_dir, wild_type=True)
    if "WT" not in wt_runs:
        raise FileNotFoundError(f"No WT {Q_FILE} files in {wt_dir}")
    wt_run_means = load_run_means("WT", wt_runs["WT"])

    mutant_dir = args.postprocessed_dir / f"{args.mutant_duration}_ns"
    mutant_runs = get_runs_by_mutation(mutant_dir, wild_type=False)
    mutations = args.mutations or list(mutant_runs)
    missing = [name for name in mutations if name != "WT" and name not in mutant_runs]
    if missing:
        raise FileNotFoundError(f"No {Q_FILE} files for {', '.join(missing)} in {mutant_dir}")
    if not mutations:
        raise FileNotFoundError(f"No mutant {Q_FILE} files in {mutant_dir}")

    run_means_by_mutation = {
        name: wt_run_means if name == "WT" else load_run_means(
            name, mutant_runs[name], required=not args.multiple_runs_only,
        )
        for name in mutations
    }
    if args.multiple_runs_only:
        run_means_by_mutation = {
            name: means for name, means in run_means_by_mutation.items() if means.size >= 2
        }
        if not run_means_by_mutation:
            raise ValueError("No selected variants have at least two usable runs at the requested durations")
    fig = plot_boxplots(run_means_by_mutation, wt_run_means, args.wt_duration, args.mutant_duration)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    selection = "_selected" if args.mutations else ""
    replication = "_multiple_runs" if args.multiple_runs_only else ""
    filename = f"qvalue_boxplots_wt_{args.wt_duration}_ns_mutants_{args.mutant_duration}_ns{selection}{replication}.png"
    plot_path = args.output_dir / filename
    try:
        fig.savefig(plot_path, dpi=180)
    finally:
        plt.close(fig)
    print(f"Saved plot: {plot_path}")


if __name__ == "__main__":
    main()
