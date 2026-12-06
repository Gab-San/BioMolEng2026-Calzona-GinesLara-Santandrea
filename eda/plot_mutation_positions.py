#!/usr/bin/env python3

import argparse
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from PIL import Image


# Mutant labels transcribed panel by panel from
# eda/output/photo_5789531201533055189_w.jpg. WT has no substitutions.
LEGEND_PANELS = (
    "GA139F GA139M GA139P GA139Y KA23R LA112F PA94D SA137L",
    "SA89L SA89M TA117L TA44L TA87I VA132L VA95P KA23R_GA139F",
    "KA23R_GA139P KA23R_LA112F KA23R_SA89M LA112F_GA139F "
    "LA112F_GA139M LA112F_GA139P LA112F_GA139Y PA94D_GA139M",
    "PA94D_GA139Y PA94D_LA112F SA89M_GA139F SA89M_GA139P "
    "SA89M_LA112F TA44L_GA139M TA44L_GA139Y TA44L_LA112F",
    "TA44L_PA94D KA23R_LA112F_GA139F KA23R_LA112F_GA139P "
    "KA23R_SA89M_GA139F KA23R_SA89M_GA139P KA23R_SA89M_LA112F "
    "PA94D_LA112F_GA139M PA94D_LA112F_GA139Y",
    "TA44L_LA112F_GA139M TA44L_LA112F_GA139Y TA44L_PA94D_GA139M "
    "TA44L_PA94D_GA139Y TA44L_PA94D_LA112F",
)

# Inclusive ranges from Figure 1b in references/Yeast Cofilin.pdf.
REGIONS = (
    ("β1", "β strand", 7, 9),
    ("α1", "α helix", 10, 21),
    ("β2", "β strand", 27, 33),
    ("RT III", "Named turn", 33, 36),
    ("β3", "β strand", 38, 45),
    ("α2", "α helix", 50, 55),
    ("ORT I", "Named turn", 58, 61),
    ("β4", "β strand", 63, 73),
    ("β5", "β strand", 78, 89),
    ("RT I", "Named turn", 90, 93),
    ("α3", "α helix", 95, 111),
    ("β6", "β strand", 117, 121),
    ("α4", "α helix", 129, 137),
)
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
Q_WINDOW_PS = 2500
LEGEND_IMAGE = SCRIPT_DIR / "output/photo_5789531201533055189_w.jpg"

# Pixel coordinates of the residue ticks and of the Q ticks (1.0 to 0.0)
# in the first two panels of the 2560 × 1672 source image.
IMAGE_RESIDUE_TICKS = np.linspace(80.2, 2532.4, 52)
IMAGE_Q_TICKS = (
    (92, 122, 152, 183, 213, 243),
    (366, 396, 427, 457, 487, 517),
)
IMAGE_PANEL_ROWS = ((90, 246), (364, 521))  # Interior rows, excluding black axes.


def mutation_position(substitution):
    match = re.fullmatch(r"[A-Z]A(\d+)[A-Z]", substitution)
    if match is None or not 1 <= int(match[1]) <= PROTEIN_LENGTH:
        raise ValueError(f"Invalid substitution in legend: {substitution}")
    return int(match[1])


def mutation_counts():
    substitutions = {
        substitution
        for panel in LEGEND_PANELS
        for variant in panel.split()
        for substitution in variant.upper().split("_")
    }
    return Counter(mutation_position(substitution) for substitution in substitutions)


def mean_overall_q(path):
    with path.open() as source:
        header = source.readline().strip().split("\t")
        if header[:2] == ["Time (ps)", "Q"]:
            window = Q_WINDOW_PS
        elif header[:2] == ["Time (ns)", "Q"]:
            window = Q_WINDOW_PS / 1000
        else:
            raise ValueError(f"Unexpected overall-Q header in {path}")
        time, q = np.loadtxt(source, usecols=(0, 1), unpack=True, ndmin=2)

    if not time.size or not np.isfinite(time).all() or not np.isfinite(q).all():
        raise ValueError(f"Missing or non-finite overall-Q data in {path}")
    if np.any(np.diff(time) <= 0) or np.any((q < 0) | (q > 1)):
        raise ValueError(f"Invalid time series or overall Q outside [0, 1] in {path}")
    # Same inclusive final time window used by eda/plot_qvalues.py.
    return float(q[time >= time.max() - window].mean())


def positive_q_gains(postprocessed_dir):
    singles = sorted({
        variant.upper()
        for panel in LEGEND_PANELS
        for variant in panel.split()
        if variant.upper() != "WT" and "_" not in variant
    })
    paths = {name: postprocessed_dir / name / "analysis/qvalue.dat" for name in ("WT", *singles)}
    missing = [name for name, path in paths.items() if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing analysis/qvalue.dat under {postprocessed_dir} for "
                                f"{', '.join(missing)}")
    wt_q = mean_overall_q(paths["WT"])
    if wt_q <= 0:
        raise ValueError("WT mean overall Q must be positive for a relative increase")

    gains = defaultdict(list)
    for variant in singles:
        delta = mean_overall_q(paths[variant]) - wt_q
        gains[mutation_position(variant)].append(100 * max(0, delta) / wt_q)
    return gains


def digitize_q_markers(panel_pixels, color, series_index, series_count, y_start, q_axis):
    # Match the marker's RGB direction away from white. This allows for
    # antialiasing and downweights JPEG color bleed from adjacent series.
    direction = 1.0 - np.asarray(color)
    direction /= np.linalg.norm(direction)
    offset = 0.8 * (series_index - (series_count - 1) / 2) / series_count
    x_centers = IMAGE_RESIDUE_TICKS + offset * np.diff(IMAGE_RESIDUE_TICKS)[0]
    q_values = np.full(len(x_centers), np.nan)
    for index, center in enumerate(x_centers):
        columns = np.arange(np.ceil(center - 1.8), np.floor(center + 1.8) + 1, dtype=int)
        contrast = 255 - panel_pixels[:, columns]
        amplitude = contrast @ direction
        residual = np.linalg.norm(contrast - amplitude[..., None] * direction, axis=-1)
        scores = (amplitude - 2.7 * residual) * np.exp(-0.2 * (columns - center) ** 2)
        if series_index == 0:
            scores[amplitude < 200] = 0
        row_scores = scores.max(axis=1)
        peak = int(row_scores.argmax())
        support = row_scores[peak - 2:peak + 3]
        if row_scores[peak] > (215 if series_index == 0 else 31) and len(support) == 5:
            weights = np.maximum(0, support - 0.25 * row_scores[peak])
            center_row = y_start + peak + np.average(np.arange(-2, 3), weights=weights)
            slope, intercept = q_axis
            q_values[index] = slope * center_row + intercept
    return q_values


def positive_image_q_gains(path):
    with Image.open(path) as source:
        if source.size != (2560, 1672):
            raise ValueError(f"Expected the original 2560 × 1672 legend image at {path}")
        pixels = np.asarray(source.convert("RGB"), dtype=float)

    colors = [(0, 0, 0), *plt.get_cmap("tab10").colors[:8]]
    gains = defaultdict(list)
    plotted_q = np.linspace(1, 0, 6)
    for panel, tick_rows, bounds in zip(LEGEND_PANELS[:2], IMAGE_Q_TICKS, IMAGE_PANEL_ROWS, strict=True):
        labels = ["WT", *panel.split()]
        y_start, y_stop = bounds
        panel_pixels = pixels[y_start:y_stop]
        q_axis = np.polyfit(tick_rows, plotted_q, 1)
        wt = digitize_q_markers(panel_pixels, colors[0], 0, len(labels), y_start, q_axis)
        for index, variant in enumerate(labels[1:], start=1):
            if "_" in variant:
                continue
            mutant = digitize_q_markers(panel_pixels, colors[index], index, len(labels), y_start, q_axis)
            # Compare unweighted means over the same visible residue positions.
            shared = np.isfinite(wt) & np.isfinite(mutant)
            if shared.sum() < 40:
                raise ValueError(f"Too few shared WT and {variant} markers found in {path}")
            wt_mean = wt[shared].mean()
            mutant_mean = mutant[shared].mean()
            gain = 100 * (mutant_mean - wt_mean) / wt_mean
            gains[mutation_position(variant)].append(max(0, gain))
            print(f"{variant:7s}  n={shared.sum():2d}  WT={wt_mean:.4f}  "
                  f"mutant={mutant_mean:.4f}  gain={gain:+.2f}%")
    return gains


def edge_categories():
    named = {position for _, _, start, end in REGIONS for position in range(start, end + 1)}
    inside_edges = set()
    outside_edges = set()
    for _, _, start, end in REGIONS:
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
        averages[category] = mean(values) if values else 0
    return averages


def plot_positions(counts, path, *, q_metric=None):
    fig, (ax, region_ax) = plt.subplots(
        2, 1, figsize=(13, 5), height_ratios=(12, 1), sharex=True, layout="constrained"
    )
    positions = sorted(counts)
    kinds = [
        next((kind for _, kind, start, end in REGIONS if start <= position <= end),
             "Outside named regions")
        for position in positions
    ]
    bars = ax.bar(positions, [counts[p] for p in positions], width=1,
                  color=[REGION_COLORS[kind] for kind in kinds], edgecolor="white", linewidth=0.5)
    if q_metric:
        ax.bar_label(bars, labels=[f"{counts[p]:.2f}%" if counts[p] else "" for p in positions],
                     padding=3, fontsize=9)
        ax.set(title=f"Average positive {q_metric} gain by residue position",
               ylabel="Average gain relative to WT (%)")
    else:
        ax.bar_label(bars, padding=3, fontsize=9)
        ax.set(title="Distinct substitutions by residue position", ylabel="Distinct substitutions")
    ax.set(xlim=(0.5, PROTEIN_LENGTH + 0.5), ylim=(0, (max(counts.values()) or 1) * 1.24))
    ax.yaxis.set_major_locator(MaxNLocator(integer=not q_metric, min_n_ticks=1))
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(handles=[Patch(facecolor=color, label=kind) for kind, color in REGION_COLORS.items()],
              loc="upper left", ncol=4, frameon=False)

    region_ax.axhspan(0, 0.34, color=REGION_COLORS["Outside named regions"], alpha=0.3)
    for name, kind, start, end in REGIONS:
        region_ax.axvspan(start - 0.5, end + 0.5, ymax=0.34, color=REGION_COLORS[kind], lw=0)
        region_ax.text((start + end) / 2, 0.66, name, ha="center", va="center", fontsize=8)
    region_ax.set(ylim=(0, 1), yticks=[], xlabel="Residue position", xticks=[1, *range(10, 141, 10)])
    for spine in region_ax.spines.values():
        spine.set_visible(False)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_edge_counts(edge_values, path, *, q_metric=None):
    values = list(edge_values.values())
    fig, ax = plt.subplots(figsize=(8, 4.6), layout="constrained")
    bars = ax.bar(range(len(edge_values)), values, width=0.68,
                  color=[EDGE_COLORS[category] for category in edge_values])
    if q_metric:
        labels = [f"{value:.2f}%" for value in values]
        ax.set(title=f"Average positive {q_metric} gain relative to named regions",
               ylabel="Average gain relative to WT (%)")
    else:
        total = sum(values)
        labels = [f"{value} ({value / total:.1%})" if total else str(value) for value in values]
        ax.set(title="Distinct substitutions relative to named regions", ylabel="Distinct substitutions")
    ax.bar_label(bars, labels=labels, padding=5, fontsize=9)
    ax.set_ylim(0, (max(values) or 1) * 1.2)
    ax.set_xticks(range(len(edge_values)), ["Inside edge", "Region interior", "Outside edge",
                                            "Other unassigned\nresidues"])
    ax.yaxis.set_major_locator(MaxNLocator(integer=not q_metric, min_n_ticks=1))
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Plot the legend's mutations by position and region.")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--q-weighted", action="store_true",
                       help="Plot positive overall-Q gains for single-point mutants.")
    modes.add_argument("--image-q-weighted", action="store_true",
                       help="Estimate positive per-residue Q gains from the original JPG.")
    parser.add_argument("--postprocessed-dir", type=Path,
                        default=SCRIPT_DIR.parent / "pipeline/output/postprocessed",
                        help="Directory with each variant's analysis/qvalue.dat.")
    args = parser.parse_args()
    q_metric = None
    if args.q_weighted:
        try:
            gains = positive_q_gains(args.postprocessed_dir)
        except (OSError, ValueError) as error:
            parser.exit(1, f"{error}\n")
        suffix = "_q_gain"
        q_metric = "overall-Q"
    elif args.image_q_weighted:
        gains = positive_image_q_gains(LEGEND_IMAGE)
        suffix = "_image_q_gain"
        q_metric = "mean per-residue Q"
    else:
        suffix = ""

    if q_metric:
        position_values = {position: mean(values) for position, values in gains.items()}
        edge_values = mean_gains_by_region(gains)
    else:
        position_values = mutation_counts()
        edge_values = {
            category: sum(position_values[position] for position in positions)
            for category, positions in edge_categories().items()
        }

    output = SCRIPT_DIR / "output"
    output.mkdir(exist_ok=True)
    plot_positions(position_values, output / f"mutation_position_histogram{suffix}.png", q_metric=q_metric)
    plot_edge_counts(edge_values, output / f"mutation_region_edges_histogram{suffix}.png", q_metric=q_metric)


if __name__ == "__main__":
    main()
