#!/usr/bin/env python3

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from mutation_groups import STRUCTURAL_REGIONS, residue_region
from plot_per_residue_q_stats import mutation_name
from plot_qvalues import Q_FILE, read_run_mean


SINGLE_POINT = re.compile(r"[A-Z]A(\d+)[A-Z]")
TURN_LABELS = {
    "reverse turn III": "RT III",
    "open reverse turn I": "ORT I",
    "reverse turn I": "RT I",
}
PROTEIN_LENGTH = 143  # Full 1COF chain A sequence in common/1COF.pdb.
REGION_COLORS = {
    "β strand": "#e4b83a",
    "α helix": "#bf4949",
    "Named turn": "#30353a",
    "Outside named regions": "#9299a1",
}
EDGE_COLORS = {
    "Inside edge": "#35738e",
    "Region interior": "#214b68",
    "Outside edge": "#af6f2e",
    "Other unassigned residues": REGION_COLORS["Outside named regions"],
}
SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_POSTPROCESSED_DIR = SCRIPT_DIR.parent / "pipeline/output/postprocessed/1_ns"


def mutation_position(substitution):
    match = SINGLE_POINT.fullmatch(substitution)
    if match is None or not 1 <= int(match[1]) <= PROTEIN_LENGTH:
        raise ValueError(f"Invalid chain A single-point substitution: {substitution}")
    return int(match[1])


def discover_runs(postprocessed_dir):
    runs = defaultdict(list)
    for run in sorted(postprocessed_dir.iterdir()):
        variant = mutation_name(run.name)
        if run.is_dir() and (variant == "WT" or SINGLE_POINT.fullmatch(variant)):
            runs[variant].append(run)
    return runs


def overall_q_means(runs):
    if "WT" not in runs:
        raise FileNotFoundError("No WT runs found for the overall-Q baseline")
    paths = {name: [run / Q_FILE for run in variant_runs] for name, variant_runs in runs.items()}
    missing = [str(path) for run_paths in paths.values() for path in run_paths if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing overall-Q tables: {', '.join(missing)}")

    means = {}
    seen = {}
    for variant, run_paths in paths.items():
        run_means = []
        for path in run_paths:
            resolved = path.resolve()
            if resolved in seen:
                raise ValueError(f"Ambiguous replicate tables: {seen[resolved]} and {path} resolve to {resolved}")
            seen[resolved] = path
            run_mean = read_run_mean(path)
            if run_mean is None:
                print(f"No finite final-quarter Q values in {path}", file=sys.stderr)
            else:
                run_means.append(run_mean)
        if not run_means:
            raise ValueError(f"No usable overall-Q runs for {variant}")
        means[variant] = mean(run_means)
    return means


def positive_q_gains(runs, substitutions):
    means = overall_q_means(runs)
    wt_q = means["WT"]
    if wt_q <= 0:
        raise ValueError("WT mean overall Q must be positive for a relative increase")

    gains = defaultdict(list)
    for variant, position in substitutions.items():
        gain = max(0.0, 100 * (means[variant] - wt_q) / wt_q)
        gains[position].append(gain)
    return gains


def region_kind(region):
    if region.startswith("β"):
        return "β strand"
    if region.startswith("α"):
        return "α helix"
    return "Named turn" if region in TURN_LABELS else "Outside named regions"


def edge_categories():
    named = {position for _, start, end in STRUCTURAL_REGIONS for position in range(start, end + 1)}
    inside_edges = set()
    outside_edges = set()
    for _, start, end in STRUCTURAL_REGIONS:
        # Round 10% to the nearest whole residue, with a minimum of one.
        width = max(1, (end - start + 1 + 5) // 10)
        inside_edges.update(range(start, start + width))
        inside_edges.update(range(end - width + 1, end + 1))
        for boundary, direction in ((start, -1), (end, 1)):
            for distance in range(1, width + 1):
                position = boundary + direction * distance
                if position in named or not 1 <= position <= PROTEIN_LENGTH:
                    break
                outside_edges.add(position)

    # Sets count flanks that meet in a gap and the shared residue 33 only once.
    return {
        "Inside edge": inside_edges,
        "Region interior": named - inside_edges,
        "Outside edge": outside_edges,
        "Other unassigned residues": set(range(1, PROTEIN_LENGTH + 1)) - named - outside_edges,
    }


def mean_gains_by_region(gains):
    averages = {}
    for category, positions in edge_categories().items():
        values = [gain for position in positions for gain in gains.get(position, ())]
        averages[category] = mean(values) if values else None
    return averages


def plot_positions(gains_by_position, path):
    fig, (ax, region_ax) = plt.subplots(
        2, 1, figsize=(13, 5), height_ratios=(12, 1), sharex=True, layout="constrained"
    )
    positions = sorted(gains_by_position)
    kinds = [region_kind(residue_region(position)) for position in positions]
    bars = ax.bar(positions, [gains_by_position[p] for p in positions], width=1,
                  color=[REGION_COLORS[kind] for kind in kinds], edgecolor="white", linewidth=0.5)
    zeros = [(position, REGION_COLORS[kind]) for position, kind in zip(positions, kinds, strict=True)
             if gains_by_position[position] == 0]
    if zeros:
        zero_positions, zero_colors = zip(*zeros, strict=True)
        ax.scatter(zero_positions, [0] * len(zeros), c=zero_colors, s=12, clip_on=False, zorder=3)
    ax.bar_label(bars, labels=[f"{gains_by_position[p]:.2f}%" for p in positions],
                 padding=3, fontsize=8, rotation=90)
    ax.set(title="Average overall-Q gain by single-point mutation position",
           ylabel="Average gain relative to WT (%)")
    ax.set(xlim=(0.5, PROTEIN_LENGTH + 0.5), ylim=(0, (max(gains_by_position.values()) or 1) * 1.24))
    ax.yaxis.set_major_locator(MaxNLocator(min_n_ticks=1))
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(handles=[Patch(facecolor=color, label=kind) for kind, color in REGION_COLORS.items()],
              loc="upper left", ncol=4, frameon=False)

    region_ax.axhspan(0, 0.34, color=REGION_COLORS["Outside named regions"], alpha=0.3)
    for name, start, end in STRUCTURAL_REGIONS:
        assigned = [position for position in range(start, end + 1) if residue_region(position) == name]
        if assigned:
            region_ax.axvspan(assigned[0] - 0.5, assigned[-1] + 0.5, ymax=0.34,
                             color=REGION_COLORS[region_kind(name)], lw=0)
            region_ax.text((assigned[0] + assigned[-1]) / 2, 0.66, TURN_LABELS.get(name, name),
                           ha="center", va="center", fontsize=8)
    region_ax.set(ylim=(0, 1), yticks=[], xlabel="Mutation position", xticks=[1, *range(10, 141, 10)])
    for spine in region_ax.spines.values():
        spine.set_visible(False)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_edge_gains(edge_values, path):
    values = list(edge_values.values())
    fig, ax = plt.subplots(figsize=(8, 4.6), layout="constrained")
    heights = [value if value is not None else float("nan") for value in values]
    bars = ax.bar(range(len(edge_values)), heights, width=0.68,
                  color=[EDGE_COLORS[category] for category in edge_values])
    labels = [f"{value:.2f}%" if value is not None else "" for value in values]
    for index, value in enumerate(values):
        if value is None:
            ax.annotate("n/a", (index, 0), xytext=(0, 5), textcoords="offset points", ha="center")
    ax.set(title="Average overall-Q gain by mutation position w.r.t. secondary structure regions",
           ylabel="Average gain relative to WT (%)")
    ax.bar_label(bars, labels=labels, padding=5, fontsize=9)
    ax.set_ylim(0, (max((value for value in values if value is not None), default=0) or 1) * 1.2)
    ax.set_xticks(range(len(edge_values)), ["Inside edge", "Region interior", "Outside edge",
                                            "Other unassigned\nresidues"])
    ax.yaxis.set_major_locator(MaxNLocator(min_n_ticks=1))
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Plot standalone single-point mutants by position and region.")
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--position", action="store_true",
                       help="Plot overall-Q gains by residue position.")
    modes.add_argument("--edges", action="store_true",
                       help="Plot overall-Q gains by region-edge category.")
    parser.add_argument("--postprocessed-dir", type=Path, default=DEFAULT_POSTPROCESSED_DIR,
                        help="Duration-specific directory with WT and mutant runs (default: 1_ns).")
    args = parser.parse_args()
    try:
        runs = discover_runs(args.postprocessed_dir)
        substitutions = {name: mutation_position(name) for name in runs if name != "WT"}
        if not substitutions:
            raise FileNotFoundError(f"No single-point mutant runs in {args.postprocessed_dir}")
        gains = positive_q_gains(runs, substitutions)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")

    output = SCRIPT_DIR / "output"
    output.mkdir(exist_ok=True)
    if args.position:
        path = output / "mutation_position_histogram_q_gain.png"
        plot_positions({position: mean(values) for position, values in gains.items()}, path)
    else:
        path = output / "mutation_region_edges_histogram_q_gain.png"
        plot_edge_gains(mean_gains_by_region(gains), path)
    print(f"Saved {path}")


if __name__ == "__main__":
    main()
