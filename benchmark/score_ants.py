"""Calls in the ant orthogroups: python score_ants.py RUN_DIR OUT_DIR   (after run_ants.py)"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from analyse import OURS, RANK, adjusted  # noqa: E402

from babappasnake.twins.infer import bh, inflation, pooled_p  # noqa: E402

run, out = Path(sys.argv[1]), Path(sys.argv[2])
rows, called, genes, factor, agree = [], {}, {}, [], []
files = sorted(run.glob("*.npz"))
POOL = "BABAPPASnake, pooled twins, false discovery rate 10%"
z = [np.load(f) for f in files]
p = pooled_p([x["wlrt"].astype(float) for x in z], [x["twin_wlrt"].astype(float) for x in z], 5)
pooled = dict(zip(files, np.split(bh(np.concatenate(p)), np.cumsum([x.size for x in p])[:-1])))
for f in files:
    z = np.load(f)
    g = {k: z[k].astype(float) for k in ("lrt", "wlrt", "twin_lrt", "twin_wlrt", "prank_codon")}
    g.update(pathways=[str(p).split(":")[0] for p in z["pathways"]], true_lrt=np.zeros(z["lrt"].shape[1]))
    adj = {k: p for k, p in adjusted(g).items() if "true" not in k}
    factor.append(inflation(g["twin_wlrt"], g["wlrt"].shape[0]))
    adj[POOL] = pooled[f]
    for r, p in adj.items():
        c = p <= (0.1 if r == POOL else 0.05)
        called[r] = called.get(r, 0) + int(c.sum())
        genes[r] = genes.get(r, 0) + int(c.any())
    singles = np.array([adj[r] <= 0.05 for r in ("MAFFT", "MUSCLE", "PRANK", "Clustal Omega", "Kalign")]).sum(0)
    agree += list(singles)
    rows += [[f.stem, int(z["taxa"]), str(b), f"{factor[-1]:.4f}", *(f"{adj[r][k]:.4g}" for r in adj)] for k, b in enumerate(z["branches"])]
with open(out / "ants_branches.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["reference_gene", "taxa", "branch", "inflation_factor", *adj])
    w.writerows(rows)
with open(out / "ants_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["rule", "genes", "branches", "branches_called", "genes_with_a_call"])
    w.writerows([r, len(files), len(rows), called[r], genes[r]] for r in called)
agree, factor = np.array(agree), np.array(factor)
print(f"{len(files)} genes, {len(rows)} branches; factor > 1 in {(factor > 1).sum()} genes, median {np.median(factor):.2f}, largest {factor.max():.2f}")
print("branches called by k of five single aligners:", {k: int((agree == k).sum()) for k in range(6)})
for r in called:
    print(f"  {r:42s} {called[r]:4d} branches in {genes[r]} genes")
print(json.dumps({"ours": [r[0] + " " + r[2] for r in rows if float(r[4 + list(adj).index(OURS)]) <= 0.05],
                  "pooled": [r[0] + " " + r[2] for r in rows if float(r[4 + list(adj).index(POOL)]) <= 0.1],
                  "rank": [r[0] + " " + r[2] for r in rows if float(r[4 + list(adj).index(RANK)]) <= 0.05]}, indent=1))
