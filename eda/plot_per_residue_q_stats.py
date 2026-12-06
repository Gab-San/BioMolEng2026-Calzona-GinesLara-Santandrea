#!/usr/bin/env python3

import argparse
import math
import re
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
RESIDUE_SUBDIR = Path("analysis/qvalue_per_residue")


def parse_arguments():
    postprocessed_root = SCRIPT_DIR.parent / "pipeline/output/postprocessed"

    parser = argparse.ArgumentParser(
        usage="%(prog)s [options] [MUTATION ...]",
        description="Plot per-residue Q boxplots or compare mean Q across mutations.",
    )
    parser.add_argument(
        "selection", nargs="*", metavar="MUTATION",
        help="Mutation names or 'all' (default). Includes all available replicate runs "
             "for each selected mutation and uses the final quarter of saved frames.",
    )
    parser.add_argument("-l", action="store_true", help="Use 10 ns results (default: 1 ns)")
    parser.add_argument(
        "--postprocessed-dir",
        type=Path,
        help="Override the duration-specific directory containing the run folders",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory (default: <mutation>/plots or eda/output for comparisons)",
    )

    args = parser.parse_intermixed_args()
    duration = "10_ns" if args.l else "1_ns"
    args.postprocessed_dir = args.postprocessed_dir or postprocessed_root / duration
    mutations = args.selection
    if any(Path(name).name != name or name in {"", ".", ".."} for name in mutations):
        parser.error("mutations must be directory names, not paths")
    if "all" in mutations and mutations != ["all"]:
        parser.error("use 'all' by itself or specify individual mutations")

    args.mutations = list(dict.fromkeys(mutations)) or ["all"]
    return args


def mutation_name(run):
    return re.sub(r"_[1-9][0-9]*$", "", run)


def get_runs_by_mutation(args):
    available = defaultdict(list)
    for path in sorted(args.postprocessed_dir.iterdir()):
        if any((path / RESIDUE_SUBDIR).glob("residue_*.dat")):
            available[mutation_name(path.name)].append(path.name)
    if not available:
        raise FileNotFoundError(f"No per-residue Q output found in {args.postprocessed_dir}")

    if args.mutations == ["all"]:
        mutations = sorted(available, key=lambda name: (name != "WT", name.count("_"), name))
    else:
        mutations = list(dict.fromkeys(mutation_name(name) for name in args.mutations))
        missing = [name for name in mutations if name not in available]
        if missing:
            raise FileNotFoundError(
                f"No per-residue Q output for {', '.join(missing)} in {args.postprocessed_dir}"
            )
    if len(mutations) > 1 and "WT" in available and "WT" not in mutations:
        mutations.append("WT")
    return {mutation: available[mutation] for mutation in mutations}


def get_residue_number(path):
    match = re.fullmatch(r"residue_(-?\d+)\.dat", path.name)
    if match is None:
        raise ValueError(f"Unexpected per-residue Q filename: {path.name}")
    return int(match.group(1))


def read_residue_file(path):
    with path.open() as file:
        header = [field.strip().lstrip("#").strip()
                  for field in file.readline().rstrip("\r\n").split("\t")]

    if len(header) < 3:
        raise ValueError(f"Invalid header in {path}")

    time_match = re.fullmatch(r"Time\s*\((ps|ns)\)", header[1], re.IGNORECASE)
    if header[0] != "Frame" or time_match is None or header[2] != "Q":
        raise ValueError(
            f"Expected tab-separated columns 'Frame', 'Time (ps|ns)', 'Q' "
            f"in {path}; found: {header}"
        )

    data = np.genfromtxt(
        path,
        delimiter="\t",
        skip_header=1,
        usecols=(1, 2),
        dtype=float,
        missing_values=("NA", ""),
        filling_values=np.nan,
        ndmin=2,
    )
    if data.size == 0:
        raise ValueError(f"No data rows in {path}")

    times = data[:, 0]
    q_values = data[:, 1]
    if not np.all(np.isfinite(times)):
        raise ValueError(f"Invalid time values in {path}")
    if np.any(np.diff(times) <= 0):
        raise ValueError(f"Time values must be strictly increasing in {path}")

    return times, q_values, time_match.group(1).lower()


def load_residue_samples(args, run, *, required=True):
    residue_dir = args.postprocessed_dir / run / RESIDUE_SUBDIR

    if not residue_dir.is_dir():
        raise FileNotFoundError(f"Per-residue Q directory not found: {residue_dir}")

    files = sorted(residue_dir.glob("residue_*.dat"), key=get_residue_number)
    if not files:
        raise FileNotFoundError(f"No residue_*.dat files found in {residue_dir}")

    residues = []
    samples = []
    reference_times = None
    data_unit = None

    for residue_file in files:
        residue = get_residue_number(residue_file)
        times, q_values, file_unit = read_residue_file(residue_file)

        if data_unit is None:
            data_unit = file_unit
        elif file_unit != data_unit:
            raise ValueError(f"Inconsistent time units in {residue_dir}")

        if reference_times is None:
            reference_times = times
        elif (
            times.shape != reference_times.shape
            or not np.allclose(times, reference_times, rtol=1e-7, atol=1e-10)
        ):
            raise ValueError(f"Inconsistent time columns in {residue_dir}")

        tail = q_values[3 * q_values.size // 4:]
        values = tail[np.isfinite(tail)]

        if np.any(values < -1e-6) or np.any(values > 1.0 + 1e-6):
            raise ValueError(f"Q values outside [0, 1] in {residue_file}")

        if values.size:
            residues.append(residue)
            samples.append(values)

    if required and not residues:
        raise ValueError(
            f"No valid Q values found in the final quarter of saved frames "
            f"for run {run}"
        )

    return residues, samples, data_unit


def mean_q_by_residue(args, runs):
    run_means = defaultdict(list)
    for run in runs:
        residues, samples, _ = load_residue_samples(args, run, required=False)
        for residue, values in zip(residues, samples, strict=True):
            run_means[residue].append(values.mean())
    return {residue: np.mean(means) for residue, means in run_means.items()}


def plot_boxplots(mutation, residues, samples, window_title):
    fig_width = max(8, 0.53 * len(residues))
    fig, ax = plt.subplots(
        figsize=(fig_width, 5.5),
        layout="constrained",
    )

    ax.boxplot(
        samples, tick_labels=residues, showmeans=True, meanline=True,
        meanprops={"linestyle": "-", "color": "black"}, medianprops={"visible": False},
    )
    ax.set(
        xlabel="Residue number",
        ylabel="Per-residue Q",
        title=f"{mutation}: per-residue Q over the final {window_title}",
        ylim=(0, 1),
    )
    ax.tick_params(axis="x", labelrotation=90)
    return fig


def plot_comparison(means_by_mutation, window_title):
    residues = sorted({residue for means in means_by_mutation.values() for residue in means})
    positions = {residue: index for index, residue in enumerate(residues)}
    series = [(name, means) for name, means in means_by_mutation.items() if name != "WT"]
    markers = ("o", "s", "^", "D", "v", "P", "X", "h")
    colors = plt.get_cmap("tab10").colors
    per_panel = len(markers)
    panel_count = max(1, math.ceil(len(series) / per_panel))
    fig, axes = plt.subplots(
        panel_count, 1, sharex=True, sharey=True, squeeze=False,
        figsize=(max(8, 0.53 * len(residues)), max(4.5, 3.0 * panel_count)),
        layout="constrained",
    )
    bottom_ax = axes[-1, 0]
    bottom_ax.set_xticks(range(len(residues)), labels=residues)
    bottom_ax.set(xlim=(-0.5, len(residues) - 0.5), ylim=(-0.025, 1.025))

    for panel_index, ax in enumerate(axes[:, 0]):
        start = panel_index * per_panel
        group = series[start:start + per_panel]
        if "WT" in means_by_mutation:
            group = [("WT", means_by_mutation["WT"]), *group]
        # Give each mutation its own position within each residue's tick interval.
        spacing = 0.8 / len(group)
        for index, (mutation, means) in enumerate(group):
            offset = (index - (len(group) - 1) / 2) * spacing
            ax.plot(
                [positions[residue] + offset for residue in means], list(means.values()),
                linestyle="none", marker="*" if mutation == "WT" else markers[(index + panel_index) % per_panel],
                color="black" if mutation == "WT" else colors[index], markersize=6 if mutation == "WT" else 3.6,
                markeredgewidth=0.35, label=mutation,
            )
        ax.grid(axis="x", alpha=0.18)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", labelbottom=True, labelrotation=90)
        for residue, tick in zip(residues, ax.get_xticklabels(), strict=True):
            if "WT" in means_by_mutation and residue not in means_by_mutation["WT"]:
                ax.annotate("×", (0.5, 0), xycoords=tick, color="red", ha="center", va="top", annotation_clip=False)
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncols=min(4, len(group)),
                  frameon=False, borderaxespad=0)

    fig.supxlabel("Residue number")
    fig.supylabel("Mean per-residue Q")
    fig.suptitle(f"Per-residue Q averaged across runs over the final {window_title}")
    return fig, residues


def main():
    args = parse_arguments()
    runs_by_mutation = get_runs_by_mutation(args)
    window_title = "quarter of saved frames"
    window_label = "quarter"

    if sum(map(len, runs_by_mutation.values())) == 1:
        run = next(iter(runs_by_mutation.values()))[0]
        residues, samples, data_unit = load_residue_samples(args, run)
        fig = plot_boxplots(run, residues, samples, window_title)
        output_dir = args.output_dir or args.postprocessed_dir / run / "plots"
        filename = f"qvalue_per_residue_mean_variance_last_{window_label}.png"
        print(f"Run: {run}")
        print(f"Window: final {window_title} (trajectory time unit: {data_unit})")
    else:
        means_by_mutation = {
            mutation: mean_q_by_residue(args, runs)
            for mutation, runs in runs_by_mutation.items()
        }
        for mutation, means in means_by_mutation.items():
            if not means:
                print(f"No finite per-residue Q values for {mutation}")
        means_by_mutation = {mutation: means for mutation, means in means_by_mutation.items() if means}
        if not means_by_mutation:
            raise ValueError(f"No valid Q values found in the final {window_title}")
        fig, residues = plot_comparison(means_by_mutation, window_title)
        output_dir = args.output_dir or SCRIPT_DIR / "output"
        suffix = "_10_ns" if args.l or args.postprocessed_dir.name == "10_ns" else ""
        selection = f"_{next(iter(runs_by_mutation))}" if len(runs_by_mutation) == 1 else ""
        filename = f"qvalue_per_residue_mean_comparison{selection}{suffix}_last_{window_label}.png"
        print(f"Mutations plotted: {len(means_by_mutation)}")
        print(f"Window: final {window_title}")

    output_dir.mkdir(parents=True, exist_ok=True)
    plot_path = output_dir / filename
    try:
        fig.savefig(plot_path, dpi=180)
    finally:
        plt.close(fig)

    print(f"Residues plotted: {len(residues)}")
    print(f"Saved plot: {plot_path}")


if __name__ == "__main__":
    main()
