from pathlib import Path
import numpy as np

source = Path(__file__).resolve().parents[1] / "pipeline/output/postprocessed"
variants, scores = [], []
for path in sorted(source.glob("*/analysis/qvalue.dat")):
    name = path.parents[1].name
    variants.append({m[:-1]: m for m in name.split("_") if m != "WT"})
    time, q = np.loadtxt(path, skiprows=1, usecols=(0, 1), unpack=True)
    scores.append(q[time >= time.max() - 2500].mean())
sites = sorted(set().union(*variants), key=lambda site: (site[1], int(site[2:])))
rows = np.array([[v.get(s, "") for s in sites] for v in variants])
known = set(map(tuple, rows))
candidates = {row[:i] + (a,) + row[i+1:] for row in known
              for i, column in enumerate(rows.T) for a in set(column)} - known
def rank(row):
    distances = np.count_nonzero(rows != row, axis=1)
    nearest = np.argsort(distances, kind="stable")[:3]
    return (-np.mean(np.take(scores, nearest)), distances[nearest].sum(), row)
score, _, best = min(rank(row) for row in candidates if 1 <= sum(map(bool, row)) <= 10)
print("_".join(filter(None, best)), f"{-score:.8f}")
