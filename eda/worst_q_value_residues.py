from types import SimpleNamespace

from plot_per_residue_q_stats import SCRIPT_DIR, get_runs_by_mutation, mean_q_by_residue


def main():
    for l in (1, 10):
        postprocessed_dir = SCRIPT_DIR.parent / "pipeline/output/postprocessed" / f"{l}_ns"
        args = SimpleNamespace(postprocessed_dir=postprocessed_dir, mutations=["WT"])
        q_bar_i_wt_l = mean_q_by_residue(args, get_runs_by_mutation(args)["WT"])
        print(f"\nWT ({l} ns)\nResidue\tMean Q")
        worst_residues = sorted(q_bar_i_wt_l, key=lambda i: (q_bar_i_wt_l[i], i))[:10]
        for i in sorted(worst_residues):
            print(f"{i}\t{q_bar_i_wt_l[i]:.6f}")


if __name__ == "__main__":
    main()
