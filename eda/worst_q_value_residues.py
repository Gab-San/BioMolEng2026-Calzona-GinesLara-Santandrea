from argparse import ArgumentParser
from collections import defaultdict
from statistics import mean

from plot_per_residue_q_stats import SCRIPT_DIR, get_runs_by_mutation, mean_q_by_residue


AMINO_ACID_CLASSES = {
    "hydrophobic": "AFGILMPVW",
    "hydrophilic (polar uncharged)": "CNQSTY",
    "acidic": "DE",
    "basic": "HKR",
}
CLASS_BY_AMINO_ACID = {
    amino_acid: family
    for family, amino_acids in AMINO_ACID_CLASSES.items()
    for amino_acid in amino_acids
}


STRUCTURAL_REGIONS = (  # Figure 1B, inclusive. β2 takes precedence at residue 33.
    ("α1", 10, 21), ("α2", 50, 55), ("α3", 95, 111), ("α4", 129, 137),
    ("β1", 7, 9), ("β2", 27, 33), ("β3", 38, 45),
    ("β4", 63, 73), ("β5", 78, 89), ("β6", 117, 121),
    ("reverse turn III", 33, 36), ("open reverse turn I", 58, 61), ("reverse turn I", 90, 93),
)
BETA_NEIGHBOURS = {("β5", "β6"), ("β4", "β5"), ("β2", "β4"), ("β2", "β3"), ("β1", "β3")}


def residue_region(position):
    return next((region for region, start, end in STRUCTURAL_REGIONS if start <= position <= end), "rest")


def mutation_family(mutation, *, group_by="class"):
    substitutions = mutation.split("_")
    if group_by == "region":
        positions = [int(substitution[2:-1]) for substitution in substitutions]
        classes = {residue_region(position) for position in positions}
    else:
        classes = {CLASS_BY_AMINO_ACID[substitution[-1]] for substitution in substitutions}
    return next(iter(classes)) if len(classes) == 1 else "mixed"


def print_winning_families(args, runs_by_mutation, q_bar_i_wt_1, residues):
    delta_by_residue = {i: defaultdict(list) for i in residues}
    for mutation, runs in runs_by_mutation.items():
        if mutation == "WT":
            continue
        family = mutation_family(mutation, group_by=args.group_by)
        q_bar_i_m_1 = mean_q_by_residue(args, runs)
        for i in delta_by_residue.keys() & q_bar_i_m_1.keys():
            delta_by_residue[i][family].append(q_bar_i_m_1[i] - q_bar_i_wt_1[i])

    group_label, column_label, group_width = (
        ("amino-acid families", "Family", 29) if args.group_by == "class"
        else ("structural regions", "Region", 19)
    )
    region_mode = args.group_by == "region"
    neighbour_format = "  {:<12}" if region_mode else ""
    row_format = f"{{:>7}}  {{:<{group_width}}}{neighbour_format}  {{:>12}}  {{:>7}}"
    neighbour_heading = ("Neighbouring",) if region_mode else ()
    print(f"Winning {group_label} (1 ns)")
    print(row_format.format("Residue", column_label, *neighbour_heading, "Mean delta Q", "Mutants"))
    for i, deltas_by_family in delta_by_residue.items():
        if not deltas_by_family:
            print(row_format.format(i, "none", *(("No",) if region_mode else ()), "NA", 0))
            continue
        means_by_family = {family: mean(deltas) for family, deltas in deltas_by_family.items()}
        best_mean = max(means_by_family.values())
        for family, family_mean in means_by_family.items():
            if family_mean == best_mean:
                neighbouring = ()
                if region_mode:
                    region = residue_region(i)
                    same_or_adjacent = region == family or tuple(sorted((region, family))) in BETA_NEIGHBOURS
                    neighbouring = ("Yes" if same_or_adjacent else "No",)
                print(row_format.format(i, family, *neighbouring, f"{family_mean:+.6f}", len(deltas_by_family[family])))


def main():
    parser = ArgumentParser(description="Rank WT residues and compare 1 ns mutant groups.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--WT", "--wt", dest="wt", action="store_true",
                      help="Print only the ten lowest-Q WT residues at 1 ns and 10 ns")
    mode.add_argument("--group-by", choices=("class", "region"), default="class",
                      help="Print only the 1 ns winners by amino-acid class or structural region (default: class)")
    args = parser.parse_args()
    for l in (1, 10) if args.wt else (1,):
        args.postprocessed_dir = SCRIPT_DIR.parent / "pipeline/output/postprocessed" / f"{l}_ns"
        args.mutations = ["WT" if args.wt else "all"]
        runs_by_mutation = get_runs_by_mutation(args)
        if "WT" not in runs_by_mutation:
            raise FileNotFoundError(f"No per-residue Q output for WT in {args.postprocessed_dir}")
        q_bar_i_wt_l = mean_q_by_residue(args, runs_by_mutation["WT"])
        worst_residues = sorted(q_bar_i_wt_l, key=lambda i: (q_bar_i_wt_l[i], i))[:10]
        worst_residues.sort()
        if args.wt:
            print(f"WT ({l} ns)\n{'Residue':>7}  {'Mean Q':>9}")
            for i in worst_residues:
                print(f"{i:>7}  {q_bar_i_wt_l[i]:>9.6f}")
            if l == 1:
                print()
        else:
            print_winning_families(args, runs_by_mutation, q_bar_i_wt_l, worst_residues)


if __name__ == "__main__":
    main()
