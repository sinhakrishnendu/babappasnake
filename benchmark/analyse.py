"""Score decision rules on the archived statistics.

python analyse.py OUT_DIR                                    # rescore the archives in results/
python analyse.py OUT_DIR --pack development RUN_DIR [CODON_CSV]   # first pack the output of run_benchmark.py
python analyse.py OUT_DIR --pack confirmatory RUN_DIR [COMPARATORS_DIR]    # ... of run_confirmatory.py, first round
python analyse.py OUT_DIR --pack hard RUN_DIR                 # ... of run_confirmatory.py, hard genes
"""
import csv
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent)]
from babappasnake.twins.infer import bh, chi2_p, holm, inflation, majority, mixture_p, order_stat, pooled_p, twin_pvalues, twin_scaled_p  # noqa: E402

RES = HERE / "results"
OURS, RANK = "BABAPPASnake, corrected test", "BABAPPASnake, rank test"
NAMES = {"mafft": "MAFFT", "muscle": "MUSCLE", "prank": "PRANK", "clustalo": "Clustal Omega", "kalign": "Kalign"}
PER_ALIGNER = ("lrt", "wlrt", "masked")  # (aligners, branches)
PER_TWIN = ("twin_lrt", "twin_wlrt")  # (twins, aligners, branches)
PER_BRANCH = ("true_lrt", "prank_codon", "macse", "is_fg", "is_tip")  # (branches,)


# ---------------------------------------------------------------- storage
def from_development(f):
    x = pickle.loads(f.read_bytes())  # our own files
    fg = np.array(x["branches"]) == x["fg"]
    return dict(set=x["set"], seed=x["seed"], seconds=x["seconds"], lrt=x["lrt"], wlrt=x["wlrt"], twin_lrt=x["twin_lrt"],
                twin_wlrt=x["twin_wlrt"], true_lrt=np.array(x["true_lrt"]), is_fg=fg, is_tip=np.ones(fg.size, bool),
                pathways=[p.split(":")[0] for p in x["pathways"]], meta=dict(indel_rate=x["args"]["indel_rate"], taxa=8, codons=200))


def from_confirmatory(f):
    z = np.load(f)
    out = {k: z[k] for k in (*PER_ALIGNER, *PER_TWIN, *PER_BRANCH) if k in z}
    return dict(out, set=str(z["set"]), seed=int(z["seed"]), seconds=float(z["seconds"]),
                pathways=[str(p).split(":")[0] for p in z["pathways"]], meta=json.loads(str(z["meta"])))


def pack(genes, path):
    """All statistics in one plain .npz file (no pickles): branches of all genes side by side, `first` marks each gene."""
    size = [g["lrt"].shape[1] for g in genes]
    K = max(g["twin_lrt"].shape[0] for g in genes)
    out = {}
    for k in (*PER_ALIGNER, *PER_BRANCH):
        if k in genes[0]:
            out[k] = np.concatenate([np.asarray(g[k]) for g in genes], axis=-1)
            if out[k].dtype.kind == "f":
                out[k] = out[k].round(5)
    for k in PER_TWIN:
        full = [np.concatenate([g[k], np.full((K - g[k].shape[0], *g[k].shape[1:]), np.nan)]) for g in genes]
        out[k] = np.concatenate(full, axis=-1).astype(np.float32).round(4)
    np.savez_compressed(path, **out, first=np.cumsum([0, *size]), set=[g["set"] for g in genes], seed=[g["seed"] for g in genes],
                        seconds=np.array([g["seconds"] for g in genes], np.float32), pathways=genes[0]["pathways"],
                        meta=[json.dumps(g["meta"]) for g in genes])


def load(path):
    z = np.load(path)
    d, first = {k: z[k] for k in z.files}, z["first"]
    genes = []
    for i, (a, b) in enumerate(zip(first[:-1], first[1:])):
        g = {k: d[k][..., a:b].astype(d[k].dtype if d[k].dtype == bool else float) for k in (*PER_ALIGNER, *PER_TWIN, *PER_BRANCH) if k in d}
        for k in PER_TWIN:
            g[k] = g[k][~np.isnan(g[k]).any((1, 2))]
        name = str(d["set"][i])
        name = "null_main" if name == "null" else name  # pandas reads a bare "null" as a missing value
        genes.append(dict(g, set=name, seed=int(d["seed"][i]), seconds=float(d["seconds"][i]),
                          pathways=[str(p) for p in d["pathways"]], meta=json.loads(str(d["meta"][i]))))
    return genes


# ---------------------------------------------------------------- rules
def statistics(g):
    """The statistic of every branch under each single-statistic rule."""
    lrt, m = g["lrt"], g["lrt"].shape[0]
    out = {NAMES[p]: lrt[k] for k, p in enumerate(g["pathways"])}
    for key, name in (("prank_codon", "PRANK codon"), ("macse", "MACSE codon")):
        if key in g and not np.isnan(g[key]).any():
            out[name] = g[key]
    out["majority of aligners"] = order_stat(lrt, majority(m))
    out["all aligners agree"] = order_stat(lrt, m)
    if "masked" in g:
        out["all aligners agree, doubtful codons masked"] = order_stat(g["masked"], m)
    out["weights only"] = order_stat(g["wlrt"], m)
    out["true alignment"] = g["true_lrt"]
    return out


def raw_p(g):
    """Raw p-values.  Every rule uses the 50:50 mixture of 0 and chi-squared(1), the asymptotic null distribution of the test.

    Rules ending in "(chi-squared)" use the conservative reference that the PAML manual advises, for comparison.
    """
    x, m = statistics(g), g["lrt"].shape[0]
    out = {k: mixture_p(v) for k, v in x.items()}
    out["twins only"] = twin_scaled_p(g["lrt"], g["twin_lrt"], m)[0]
    out[OURS] = twin_scaled_p(g["wlrt"], g["twin_wlrt"], m)[0]
    out.update({k + " (chi-squared)": chi2_p(x[k]) for k in ("MAFFT", "PRANK codon", "all aligners agree", "weights only", "true alignment") if k in x})
    out[OURS + " (chi-squared)"] = chi2_p(order_stat(g["wlrt"], m) / inflation(g["twin_wlrt"], m))
    return out


def adjusted(g):
    out = {k: holm(p) for k, p in raw_p(g).items()}  # over the branches of the gene
    out[RANK] = twin_pvalues(g["wlrt"], g["twin_wlrt"], g["wlrt"].shape[0])[1]  # already family-wise
    out["rank test without weights"] = twin_pvalues(g["lrt"], g["twin_lrt"], g["lrt"].shape[0])[1]
    return out


def interval(k, n):
    ci = binomtest(int(k), int(n)).proportion_ci(method="wilson")
    return ci.low, ci.high


def tally(genes, alpha=0.05):
    """For each rule: null genes with a false call, selected branches found, selected genes with a false call elsewhere."""
    rows = {}
    for g in genes:
        sel = g["is_fg"] & g["set"].startswith("sel")
        for rule, p in g["adj"].items():
            r = rows.setdefault((rule, g["set"]), dict(genes=0, false=0, found=0))
            r["genes"] += 1
            r["false"] += int((p[~sel] <= alpha).any())
            r["found"] += int((p[sel] <= alpha).any())
    return rows


def matched_power(genes, rule, error=0.05):
    """Selected branches found when the threshold is set so that at most `error` of the null genes have a false call."""
    null = np.sort([g["adj"][rule].min() for g in genes if g["set"].startswith("null") or g["set"].startswith("relaxed")])
    k = int(np.floor(error * null.size))
    sel = np.array([g["adj"][rule][g["is_fg"]].min() for g in genes if g["set"].startswith("sel")])
    return int((sel < null[k]).sum()), float(null[k])


def power(genes, path, draws=4000):
    """Power at 5% error with bootstrap intervals (genes resampled), and its difference from the two BABAPPASnake tests."""
    null = [g for g in genes if not g["set"].startswith("sel")]
    sel = [g for g in genes if g["set"].startswith("sel")]
    names = [r for r in genes[0]["adj"] if "chi-squared" not in r and all(r in g["adj"] for g in genes)]
    N = {r: np.array([g["adj"][r].min() for g in null]) for r in names}
    S = {r: np.array([g["adj"][r][g["is_fg"]].min() for g in sel]) for r in names}
    rng, k, B = np.random.default_rng(1), int(0.05 * len(null)), {r: np.empty(draws) for r in names}
    for d in range(draws):
        i, j = rng.integers(len(null), size=len(null)), rng.integers(len(sel), size=len(sel))
        for r in names:
            B[r][d] = (S[r][j] < np.partition(N[r][i], k)[k]).sum()
    q = lambda x: [f"{v:.0f}" for v in np.quantile(x, [0.025, 0.975])]
    write(path, ["rule", "selected_genes", "found_at_5pct_error", "lo", "hi", "corrected_minus_rule_lo", "corrected_minus_rule_hi",
                 "rank_minus_rule_lo", "rank_minus_rule_hi"],
          [[r, len(sel), int((S[r] < np.sort(N[r])[k]).sum()), *q(B[r]), *q(B[OURS] - B[r]), *q(B[RANK] - B[r])] for r in names])


def pooled(genes, path, fdr=0.1, draws=200):
    """Benjamini-Hochberg over all branches of all genes, on all genes and with few selected genes among the null genes."""
    m = genes[0]["wlrt"].shape[0]
    p = {"pooled twins": pooled_p([g["wlrt"] for g in genes], [g["twin_wlrt"] for g in genes], m)}
    raw = [raw_p(g) for g in genes]
    for r in ("MAFFT", "PRANK codon", "all aligners agree", OURS, "weights only (chi-squared)", "true alignment"):
        p[r] = [x[r] for x in raw]
    hit = [g["is_fg"] & g["set"].startswith("sel") for g in genes]
    null, sel = [i for i, g in enumerate(genes) if not g["set"].startswith("sel")], [i for i, g in enumerate(genes) if g["set"].startswith("sel")]
    rng = np.random.default_rng(1)

    def calls(v, idx):
        c, h = bh(np.concatenate([v[i] for i in idx])) <= fdr, np.concatenate([hit[i] for i in idx])
        return int((c & h).sum()), int((c & ~h).sum())

    rows = [[r, len(null), len(sel), 1, *calls(v, null + sel)] for r, v in p.items()]
    rows = [[*x, f"{x[5] / max(1, x[4] + x[5]):.3f}"] for x in rows]
    for few in (10, 20):
        pick = [list(rng.choice(sel, few, replace=False)) for _ in range(draws)]
        for r, v in p.items():
            c = np.array([calls(v, null + x) for x in pick], float)
            rows.append([r, len(null), few, draws, *(f"{x:.2f}" for x in c.mean(0)), f"{(c[:, 1] / np.maximum(1, c.sum(1))).mean():.3f}"])
    for r, v in p.items():
        x = np.concatenate([v[i] for i in null])
        rows.append([r + ": share of null branches with p <= 0.05, 0.01, 0.001, divided by that level", len(null), 0, "",
                     *(f"{(x <= a).mean() / a:.2f}" for a in (0.05, 0.01, 0.001))])
    write(path, ["p_values", "null_genes", "selected_genes", "draws", "true_calls", "false_calls", "false_proportion"], rows)


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def score(name, genes, out):
    for g in genes:
        g["adj"] = adjusted(g)
        g["factor"] = inflation(g["twin_wlrt"], g["wlrt"].shape[0])
    t = tally(genes)
    main_sets = ("null_main", "selected")  # matched power and pooled analyses leave out the sets with broken assumptions
    core = [g for g in genes if g["set"] in main_sets] or genes
    rows = []
    for (rule, s), r in t.items():
        lo, hi = interval(r["false"], r["genes"])
        row = [rule, s, r["genes"], r["false"], f"{lo:.4f}", f"{hi:.4f}"]
        if s.startswith("sel"):
            lo, hi = interval(r["found"], r["genes"])
            row += [r["found"], f"{lo:.4f}", f"{hi:.4f}", matched_power(core, rule)[0]]
        rows.append(row + [""] * (10 - len(row)))
    write(out / f"{name}_rules.csv", ["rule", "set", "genes", "genes_with_false_call", "false_lo", "false_hi", "selected_branch_found",
                                      "found_lo", "found_hi", "found_at_matched_5pct_error_all_sets"], rows)
    write(out / f"{name}_genes.csv", ["set", "seed", "taxa", "codons", "indel_rate", "inflation_factor", "rule", "min_p_unselected", "p_selected"],
          [[g["set"], g["seed"], g["meta"]["taxa"], g["meta"]["codons"], f"{g['meta']['indel_rate']:.4f}", f"{g['factor']:.4f}", rule,
            f"{p[~(g['is_fg'] & g['set'].startswith('sel'))].min():.5g}", f"{p[g['is_fg']].min():.5g}" if g["set"].startswith("sel") else ""]
           for g in genes for rule, p in g["adj"].items()])
    power(core, out / f"{name}_matched_power.csv")
    pooled(core, out / f"{name}_many_genes.csv")
    sets = list(dict.fromkeys(g["set"] for g in genes))
    print(f"\n{name}: {len(genes)} genes")
    for rule in dict.fromkeys(k[0] for k in t):
        cells = [f"{s} {t[rule, s]['false']}/{t[rule, s]['genes']}" + (f" found {t[rule, s]['found']}" if s.startswith("sel") else "") for s in sets if (rule, s) in t]
        print(f"  {rule:42s}", " | ".join(cells), "| matched", matched_power(core, rule)[0])


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    if "--pack" in sys.argv:
        name, run, *extra = sys.argv[sys.argv.index("--pack") + 1:]
        codon = pd.read_csv(extra[0]).groupby(["set", "seed"]) if name == "development" and extra else None
        read, pat = (from_development, "*.pkl") if name == "development" else (from_confirmatory, "*_*[0-9].npz")
        genes = sorted((read(f) for f in Path(run).glob(pat) if ".tmp" not in f.name), key=lambda g: (g["set"], g["seed"]))
        for g in genes if codon else ():
            q = codon.get_group((g["set"], g["seed"]))
            assert np.allclose(q.true_lrt, g["true_lrt"], atol=0.5), g["seed"]  # the same simulated gene
            g["prank_codon"] = q.prank_codon_lrt.values
        for g in genes if name == "confirmatory" and extra else ():
            f = Path(extra[0]) / f"{g['set']}_{g['seed']}.json"
            g["macse"] = np.array(json.loads(f.read_text())["macse_lrt"] if f.exists() else [np.nan] * g["is_fg"].size)
        pack(genes, out / f"{name}.npz")
        files = {name: out / f"{name}.npz"}
    else:
        files = {k: RES / f"{k}.npz" for k in ("development", "confirmatory", "hard") if (RES / f"{k}.npz").exists()}
    for name, f in files.items():
        score(name, load(f), out)


if __name__ == "__main__":
    main()
