#!/usr/bin/env python3

import argparse
import math
import re
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from mutation_groups import STRUCTURAL_REGIONS, mutation_family
from q_boxplot_stats import boxplot_stats


SCRIPT_DIR = Path(__file__).resolve().parent
RESIDUE_SUBDIR = Path("analysis/qvalue_per_residue")


def parse_arguments():
    postprocessed_root = SCRIPT_DIR.parent / "pipeline/output/postprocessed"

    parser = argparse.ArgumentParser(
        usage="%(prog)s [options] [MUTATION ...]",
        description="Plot grouped 1 ns per-residue means or compare 10 ns WT and DA18E boxplots.",
    )
    parser.add_argument(
        "selection", nargs="*", metavar="MUTATION",
        help="Mutation names or 'all' (default). Includes all available replicate runs "
             "for each selected mutation and uses the final quarter of saved frames.",
    )
    parser.add_argument("-l", action="store_true", help="Compare 10 ns WT and DA18E boxplots")
    parser.add_argument(
        "--group-by", choices=("class", "region"),
        help="Group 1 ns mutants by amino-acid class or structural region (required for 1 ns)",
    )
    parser.add_argument(
        "--postprocessed-dir",
        type=Path,
        help="Override the duration-specific directory containing the run folders",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory (default: eda/output)",
    )

    args = parser.parse_intermixed_args()
    duration = "10_ns" if args.l else "1_ns"
    args.postprocessed_dir = args.postprocessed_dir or postprocessed_root / duration
    mutations = args.selection
    if any(Path(name).name != name or name in {"", ".", ".."} for name in mutations):
        parser.error("mutations must be directory names, not paths")
    if "all" in mutations and mutations != ["all"]:
        parser.error("use 'all' by itself or specify individual mutations")

    if args.l:
        if args.group_by:
            parser.error("--group-by applies only to 1 ns plots")
        if mutations != ["all"] and any(mutation_name(name) not in {"WT", "DA18E"} for name in mutations):
            parser.error("-l compares only WT and DA18E")
        args.mutations = ["WT", "DA18E"]
    else:
        if args.group_by is None:
            parser.error("choose --group-by {class,region} for the 1 ns plot")
        args.mutations = list(dict.fromkeys([*mutations, "WT"])) if mutations and mutations != ["all"] else ["all"]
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


def run_means_by_residue(args, runs):
    run_means = defaultdict(list)
    for run in runs:
        residues, samples, _ = load_residue_samples(args, run, required=False)
        for residue, values in zip(residues, samples, strict=True):
            run_means[residue].append(values.mean())
    return run_means


def mean_q_by_residue(args, runs):
    return {residue: np.mean(means) for residue, means in run_means_by_residue(args, runs).items()}


def plot_boxplots(run_means_by_mutation):
    residues = sorted({residue for means in run_means_by_mutation.values() for residue in means})
    positions = {residue: index for index, residue in enumerate(residues)}
    fig, ax = plt.subplots(figsize=(max(8, 0.56 * len(residues)), 5.5), layout="constrained")
    for (mutation, run_means), color, offset in zip(
        run_means_by_mutation.items(), ("tab:blue", "tab:orange"), (-0.19, 0.19), strict=True,
    ):
        ax.bxp(
            [boxplot_stats(str(residue), np.asarray(means)) for residue, means in run_means.items()],
            positions=[positions[residue] + offset for residue in run_means],
            widths=0.32, manage_ticks=False, patch_artist=True, label=mutation,
            showmeans=True, meanline=True, boxprops={"facecolor": color, "alpha": 0.45},
            meanprops={"linestyle": ":", "color": "black"},
            medianprops={"linestyle": "-", "color": "black"},
        )
    ax.set_xticks(range(len(residues)), labels=residues)
    ax.set(
        xlabel="Residue number", ylabel="Mean per-residue Q",
        title="10 ns per-residue Q by run (final quarter)",
        xlim=(-0.5, len(residues) - 0.5), ylim=(-0.025, 1.025),
    )
    ax.tick_params(axis="x", labelrotation=90)
    ax.legend()
    return fig, residues


def plot_comparison(means_by_mutation, group_by):
    residues = sorted({residue for means in means_by_mutation.values() for residue in means})
    wt_means = means_by_mutation["WT"]
    missing_wt = set(residues).difference(wt_means)
    positions = {residue: index for index, residue in enumerate(residues)}
    facets = defaultdict(list)
    for mutation, means in means_by_mutation.items():
        if mutation != "WT":
            facets[mutation_family(mutation, group_by=group_by)].append((mutation, means))
    if not facets:
        facets["Wild type"] = []
    elif group_by == "region":
        region_order = [region for region, _, _ in STRUCTURAL_REGIONS] + ["rest", "mixed"]
        facets = {region: facets[region] for region in region_order if region in facets}

    markers = ("o", "s", "^", "D", "v", "P", "X", "h")
    colors = plt.get_cmap("tab20").colors
    fig_height = sum(max(3.2, 2.6 + 0.24 * math.ceil((len(group) + 2) / 4)) for group in facets.values())
    fig, axes = plt.subplots(
        len(facets), 1, sharex=True, sharey=True, squeeze=False,
        figsize=(max(8, 0.53 * len(residues)), max(4.5, fig_height)),
        layout="constrained",
    )
    bottom_ax = axes[-1, 0]
    bottom_ax.set_xticks(range(len(residues)), labels=residues)
    bottom_ax.set(xlim=(-0.5, len(residues) - 0.5), ylim=(-0.025, 1.025))

    missing_wt_in_legend = False
    for ax, (family, group) in zip(axes[:, 0], facets.items(), strict=True):
        panel_missing_wt = missing_wt.intersection(residue for _, means in group for residue in means)
        ax.plot([positions[residue] for residue in wt_means], list(wt_means.values()),
                linestyle="none", marker="*", color="black", markersize=9, zorder=3, label="WT")
        spacing = 0.4 / max(1, math.ceil(len(group) / 2))
        for index, (mutation, means) in enumerate(group):
            offset = (index // 2 + 1) * spacing * (-1 if index % 2 == 0 else 1)
            ax.plot(
                [positions[residue] + offset for residue in means], list(means.values()),
                linestyle="none", marker=markers[index // len(colors) % len(markers)],
                color=colors[index % len(colors)], markersize=3.6,
                markeredgewidth=0.35, label=mutation,
            )
        ax.grid(axis="x", alpha=0.18)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", labelbottom=True, labelrotation=90)
        for residue, tick in zip(residues, ax.get_xticklabels(), strict=True):
            if residue in panel_missing_wt:
                ax.annotate("×", (0.5, 0), xycoords=tick, color="red", ha="center", va="top", annotation_clip=False)
        if panel_missing_wt and not missing_wt_in_legend:
            ax.plot([], [], linestyle="none", marker="$×$", color="red", label="No finite WT Q")
            missing_wt_in_legend = True
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncols=4, title=family,
                  alignment="left", frameon=False, borderaxespad=0)

    fig.supxlabel("Residue number")
    fig.supylabel("Mean per-residue Q")
    grouping = "amino-acid class" if group_by == "class" else "structural region"
    fig.suptitle(f"1 ns mean per-residue Q by {grouping} (final quarter)")
    return fig, residues


def main():
    args = parse_arguments()
    runs_by_mutation = get_runs_by_mutation(args)
    if "WT" not in runs_by_mutation:
        raise FileNotFoundError(f"No per-residue Q output for WT in {args.postprocessed_dir}")
    samples = {
        mutation: run_means_by_residue(args, runs)
        for mutation, runs in runs_by_mutation.items()
    }
    for mutation, run_means in samples.items():
        if not run_means:
            if mutation == "WT" or args.l:
                raise ValueError(f"No finite per-residue Q values for {mutation}")
            print(f"No finite per-residue Q values for {mutation}")
    samples = {mutation: run_means for mutation, run_means in samples.items() if run_means}

    if args.l:
        fig, residues = plot_boxplots(samples)
        filename = "qvalue_per_residue_boxplots_WT_DA18E_10_ns_last_quarter.png"
    else:
        means_by_mutation = {
            mutation: {residue: np.mean(means) for residue, means in run_means.items()}
            for mutation, run_means in samples.items()
        }
        fig, residues = plot_comparison(means_by_mutation, args.group_by)
        selection = "_selected" if args.mutations != ["all"] else ""
        filename = f"qvalue_per_residue_mean_comparison_1_ns_by_{args.group_by}{selection}_last_quarter.png"

    output_dir = args.output_dir or SCRIPT_DIR / "output"
    output_dir.mkdir(parents=True, exist_ok=True)
    plot_path = output_dir / filename
    try:
        fig.savefig(plot_path, dpi=180)
    finally:
        plt.close(fig)

    print(f"Mutations plotted: {len(samples)}")
    print(f"Residues plotted: {len(residues)}")
    print(f"Saved plot: {plot_path}")


if __name__ == "__main__":
    main()
