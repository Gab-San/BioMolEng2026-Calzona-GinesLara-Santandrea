"""Rank untested one-step descendants of scanned parents by mean Q and FoldX ΔΔG."""
import numpy as np
import pandas as pd
from scan import HERE, OUTPUT, PIPE, SCAN, residues, result_path, substitutions


def mutations(name):
    return {m[1:-1]: m for m in name.split("_") if m != "WT"}


def rank(parents):
    wt = {s[1:]: s for s in residues(PIPE / "1COF_Repair.pdb")}
    known, scores = [], []
    for path in sorted((OUTPUT / "postprocessed").glob("*/analysis/qvalue.dat")):
        known.append(mutations(path.parents[1].name))
        time, q = np.loadtxt(path, skiprows=1, usecols=(0, 1), unpack=True)
        scores.append(q[time >= time.max() - 2500].mean())
    scores = np.asarray(scores)
    tested = {frozenset(row.values()) for row in known}
    alleles = {site: np.array([row.get(site, "") for row in known]) for site in wt}
    records = []
    for parent in parents:
        changes = mutations(parent)
        distances = sum(alleles[s] != changes.get(s, "") for s in wt)
        for site, original in wt.items():
            current = changes[site][-1] if site in changes else original[0]
            background = current + site
            table = substitutions(result_path(parent, background), background)
            other = changes.copy()
            other.pop(site, None)
            other_dist = distances - (alleles[site] != changes.get(site, ""))
            for target, ddg in table.items():
                allele = original + target if target != original[0] else ""
                variant = frozenset([*other.values(), allele]) - {""}
                if variant in tested or not 1 <= len(variant) <= 10:
                    continue
                d = other_dist + (alleles[site] != allele)
                # Average over all equally near choices for the third neighbor.
                cutoff = np.partition(d, 2)[2]
                closer = d < cutoff
                q = (scores[closer].sum() + (3 - closer.sum()) * scores[d == cutoff].mean()) / 3
                name = "_".join(sorted(variant, key=lambda m: (m[1], int(m[2:-1]))))
                records.append((name, q, ddg, parent, background + target))
    df = pd.DataFrame(records, columns=["variant", "knn_q", "ddg", "parent", "edit"])
    df = df.sort_values(["ddg", "parent"]).drop_duplicates("variant").copy()
    df["score"] = (df.knn_q.rank(pct=True) + df.ddg.rank(pct=True, ascending=False)) / 2
    return df.sort_values(["score", "ddg", "variant"], ascending=[False, True, True])


if __name__ == "__main__":
    parents = ["WT", *sorted(p.name for p in (SCAN / "parents").iterdir() if p.is_dir())]
    ranked = rank(parents)
    ranked.to_csv(HERE / "sorted_positions.txt", sep="\t", index=False)
    print(ranked.iloc[0].to_string())
