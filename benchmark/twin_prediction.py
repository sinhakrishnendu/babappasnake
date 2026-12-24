"""Do the twins predict how often each aligner misleads the ordinary test?  python twin_prediction.py OUT.csv

Null genes only.  Observed: share of the branches of a gene with p < 0.05 in the ordinary test (no correction for several
branches).  Predicted: the same share in the neutral twins of the gene, which do not know the truth.  The genes of the
independent simulator (confirmatory and hard, 320 genes) are divided into five equal classes by the prediction.

OUT_prank_codon.csv: the same genes divided by the mean prediction over the five aligners, or by the disagreement of the aligners, and the
genes in which the ordinary test on a PRANK codon alignment (not among the five) and the rank test make a false call (5% per gene).
"""
import csv
import sys

import numpy as np
from analyse import NAMES, RES, load
from scipy.stats import spearmanr

from babappasnake.twins.infer import holm, mixture_p, twin_pvalues

NULL = ("null_main", "null_hard", "null_low", "null_mid", "null_high", "relaxed_mid")

with open(sys.argv[1], "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genes", "aligner", "class", "number_of_genes", "branches", "predicted_by_twins", "observed", "spearman_over_genes"])
    sets = {n: [g for g in load(RES / f"{n}.npz") if g["set"] in NULL] for n in ("confirmatory", "hard", "development")}
    sets["confirmatory and hard"] = sets["confirmatory"] + sets["hard"]
    for name, genes in sets.items():
        size = np.array([g["is_fg"].size for g in genes])
        for k, a in enumerate(genes[0]["pathways"]):
            o = np.array([(mixture_p(g["lrt"][k]) < 0.05).mean() for g in genes])
            t = np.array([(mixture_p(g["twin_lrt"][:, k]) < 0.05).mean() for g in genes])
            rho = f"{spearmanr(t, o)[0]:.3f}"
            groups = [("all", np.ones(o.size, bool))]
            if " and " in name:
                cut = np.quantile(t, [0.2, 0.4, 0.6, 0.8])
                groups += [(c + 1, np.searchsorted(cut, t, "right") == c) for c in range(5)]
            for c, i in groups:
                w.writerow([name, NAMES[a], c, i.sum(), size[i].sum(), f"{np.average(t[i], weights=size[i]):.4f}",
                            f"{np.average(o[i], weights=size[i]):.4f}", rho])

genes = sets["confirmatory and hard"]
order = {
    "mean rate predicted by the twins": np.array([(mixture_p(g["twin_lrt"]) < 0.05).mean() for g in genes]),
    # needs no twins: range of the ordinary statistic over the five aligners, averaged over the branches
    "disagreement of the aligners": np.array([np.ptp(g["lrt"], axis=0).mean() for g in genes]),
}
false = {"PRANK codon": np.array([holm(mixture_p(g["prank_codon"])).min() <= 0.05 for g in genes]),
         "rank test": np.array([twin_pvalues(g["wlrt"], g["twin_wlrt"], 5)[1].min() <= 0.05 for g in genes])}
with open(sys.argv[1].replace(".csv", "_prank_codon.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["genes_ordered_by", "class", "genes", "from", "to", "genes_with_false_call_prank_codon", "genes_with_false_call_rank_test"])
    for name, t in order.items():
        c = np.searchsorted(np.quantile(t, [0.2, 0.4, 0.6, 0.8]), t, "right")
        for k in range(5):
            w.writerow([name, k + 1, (c == k).sum(), f"{t[c == k].min():.4f}", f"{t[c == k].max():.4f}", *(f[c == k].sum() for f in false.values())])
