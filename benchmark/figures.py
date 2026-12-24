"""Redraw the paper's figures: python figures.py OUT_DIR   (needs matplotlib, pandas, scipy and Pillow)

Figures 2-5 are drawn from the archived results; Figure 1 is a schematic. All are 180 mm wide with text of 8 points
or more and lines of 2 points or more, as Frontiers journals ask, and are saved as RGB JPEG files at 600 dpi.
"""
import io
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from PIL import Image

RES = Path(__file__).resolve().parent / "results"
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "figures")
W, LW = 180 / 25.4, 2.0
STYLE = {
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "mathtext.fontset": "custom",
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "axes.linewidth": LW, "xtick.major.width": LW, "ytick.major.width": LW, "xtick.major.size": 4, "ytick.major.size": 4,
    "axes.labelpad": 3, "axes.titlepad": 5, "legend.handlelength": 1.8, "legend.labelspacing": 0.3, "legend.borderaxespad": 0.1,
}
FOCAL, TWIN, GREY, INK = "#1F5FA8", "#C46210", "#6B6B6B", "#222222"


def save(fig, name):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=600)
    plt.close(fig)
    Image.open(buf).convert("RGB").save(OUT / f"{name}.jpg", quality=95, subsampling=0, dpi=(600, 600))


def letter(ax, s, dx):
    ax.annotate(s, (0, 1), (dx, 5), xycoords="axes fraction", textcoords="offset points", fontsize=11, fontweight="bold",
                ha="left", va="bottom")


def wilson(k, n, z=1.96):
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def figure1():
    fig = plt.figure(figsize=(W, 2.95))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 72), ylim=(0, 30))
    ax.axis("off")
    yt, yb = 20.2, 5.6

    def box(x, y, w, h, ec):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.7", ec=ec, fc="white", lw=LW))

    def arrow(a, b, c):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=11, lw=LW, color=c, shrinkA=0, shrinkB=0))

    def raw(x, y, w, col, seed):
        r = np.random.default_rng(seed)
        for k in range(5):
            ax.add_patch(Rectangle((x, y - k * 1.15), w * r.uniform(0.72, 1.0), 0.7, fc=col, ec="none"))

    def aligned(x, y, w, col, seed, weights=None):
        """Five rows of codons; `weights` fades the columns on which the aligners disagree."""
        r, n = np.random.default_rng(seed), 12
        gap = [r.choice(np.arange(3, 9), 2, replace=False) if k in (1, 3) else [] for k in range(5)]
        for k in range(5):
            for c in range(n):
                if c not in gap[k]:
                    ax.add_patch(Rectangle((x + c * w / n, y - k * 1.15), w / n * 0.86, 0.7, fc=col, ec="none",
                                           alpha=1 if weights is None else weights[c]))

    def tree(x, y, col, hot=None):
        tips = [(x + 5, y + d) for d in (2.7, 0.9, -0.9, -2.7)]
        a, b = (x + 2.5, y + 1.8), (x + 2.5, y - 1.8)
        for p, q in (((x, y), a), ((x, y), b), (a, tips[0]), (a, tips[1]), (b, tips[2]), (b, tips[3])):
            ax.plot([p[0], p[0], q[0]], [p[1], q[1], q[1]], color=col, lw=LW, solid_capstyle="round")
        if hot is not None:
            ax.plot([a[0] + 0.2, tips[hot][0]], [tips[hot][1]] * 2, color=col, lw=5, solid_capstyle="butt")

    for x, w, t in ((18.3, 12.2, "Align with\nfive aligners"), (33.2, 19.6, "Weight codons by agreement,\ntest every branch")):
        ax.add_patch(Rectangle((x, 0.6), w, 25.2, fc="#F0F0F0", ec="none", zorder=0))
        ax.text(x + w / 2, 28, t, ha="center", va="center")
    ax.text(31.9, 12.9, "identical steps", ha="center", va="center", fontsize=8, color=GREY, style="italic", rotation=90)
    ax.text(7.4, 28, "Your gene", ha="center", va="center", color=FOCAL)
    ax.text(62.8, 28, "Compare the gene\nwith its twins", ha="center", va="center")
    box(0.6, yt - 4, 13.6, 8, FOCAL)
    raw(1.7, yt + 2, 11.4, FOCAL, 1)
    ax.text(7.4, 11.6, "Neutral twins", ha="center", va="center", color=TWIN)
    for d in (1.6, 0.8, 0):
        box(0.6 + d, yb - 4.6 + d, 12, 7.6, TWIN)
        for y, col in ((yt, FOCAL), (yb, TWIN)):
            box(19.4 + d, y - 4.6 + d, 8.6, 7.6, col)
    raw(1.7, yb + 1.3, 9.8, TWIN, 7)
    aligned(20.2, yt + 1.3, 7.1, FOCAL, 3)
    aligned(20.2, yb + 1.3, 7.1, TWIN, 9)
    arrow((2.4, yt - 4.5), (2.4, 10.9), TWIN)
    ax.text(3.5, 14, "same tree, constraint,\ncodon usage and indels,\nno positive selection", ha="left", va="center",
            fontsize=8, color=INK, linespacing=1.02)
    wt = np.array([1, 1, 1, 0.55, 0.2, 0.12, 0.2, 0.5, 1, 1, 1, 1])
    aligned(34.4, yt + 2, 9, FOCAL, 3, wt)
    aligned(34.4, yb + 2, 9, TWIN, 9, wt[::-1])
    tree(45.8, yt, FOCAL, 1)
    tree(45.8, yb, TWIN)
    for y, col in ((yt, FOCAL), (yb, TWIN)):
        arrow((14.9, y), (18.9, y), col)
        arrow((30.3, y), (34, y), col)
    # right-hand panel: the largest statistic of every twin, and the branch of the gene
    x0, base = 55.2, 6.2
    h = np.array([2.6, 6.2, 7.6, 5.4, 3.6, 2.2, 1.3, 0.8, 0.5, 0.0, 0.35])
    for k, v in enumerate(h):
        ax.add_patch(Rectangle((x0 + k * 1.3, base), 1.15, v, fc="#D08A4B", ec="none"))
    ax.plot([x0 - 0.4, 71.4], [base, base], color=INK, lw=LW)
    ax.text(x0 + 7.8, 3.6, "largest statistic of each twin", ha="center", va="center", fontsize=8, color="#8F4508")
    x1 = x0 + 11.4
    ax.plot([x1, x1], [base, 17.4], color=FOCAL, lw=3)
    ax.text(x0 + 7.6, yt, "statistic of a branch\nof your gene", ha="center", va="center", color=FOCAL, linespacing=1.1)
    ax.text(x1 - 0.8, 15.2, "p-value: share of\ntwins that reach it", ha="right", va="center", fontsize=8, color=INK, linespacing=1.05)
    arrow((53.2, yt), (55.6, yt), FOCAL)
    arrow((53.2, yb + 2), (54.8, yb + 2), TWIN)
    save(fig, "Figure_1")


RULES = {  # rule: (label, colour, marker, line)
    "MAFFT": ("MAFFT", "#C46210", "s", "-"), "PRANK codon": ("PRANK, codon alignment", "#3C8D7A", "^", "-"),
    "all aligners agree": ("all aligners agree", "#A8436B", "P", "-"),
    "BABAPPASnake, corrected test": ("BABAPPASnake, corrected test", "#6FA8DC", "D", "-"),
    "BABAPPASnake, rank test": ("BABAPPASnake, rank test", FOCAL, "o", "-"),
    "true alignment": ("true alignment", "#222222", "v", ":")}
OURS = "BABAPPASnake, rank test"  # drawn thicker: the test that the program reports first


def figure2():
    c, h = pd.read_csv(RES / "codeml.csv"), pd.read_csv(RES / "codeml_hard.csv")
    s = pd.read_csv(RES / "trimming_summary.csv")
    s = s[s.set.str.startswith("sel")].groupby(["aligner", "trimming"])[["genes", "found"]].sum()
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.75), gridspec_kw=dict(width_ratios=[1, 1.4], wspace=0.28))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.89, bottom=0.165)
    lim = 1.06 * max(c.scan_lrt.max(), c.codeml_lrt.max(), h.scan_lrt.max(), h.codeml_lrt.max())
    a.plot([0, lim], [0, lim], color=GREY, lw=LW, ls="--")
    a.plot(c.codeml_lrt, c.scan_lrt, "o", ms=5.5, color=FOCAL, mec="white", mew=0.5, label="true alignments")
    a.plot(h.codeml_lrt, h.scan_lrt, "s", ms=5, mfc="white", mec=TWIN, mew=1.5, label="MAFFT alignments")
    a.set(xlim=(-0.03 * lim, lim), ylim=(-0.03 * lim, lim), xlabel="LRT from codeml", ylabel="LRT from the all-branch scan",
          title="Scan and codeml")
    a.legend(loc="upper left")
    modes = ["raw", "smart-gap", "kpic-smart-gap"]
    for j, (al, lab, col, mk) in enumerate((("true", "true alignment", "#222222", "v"), ("prank", "PRANK", "#3C8D7A", "^"),
                                            ("mafft", "MAFFT", "#C46210", "s"))):
        d = s.loc[al].loc[modes]
        x = np.arange(3) + (j - 1) * 0.13
        for xx, k, n in zip(x, d.found, d.genes):
            b.vlines(xx, *wilson(k, n), color=col, lw=LW, alpha=0.5)
        b.plot(x, d.found / d.genes, ls="none", marker=mk, color=col, ms=7, mec="white", mew=0.5, label=lab)
    b.set_xticks(range(3), ["no trimming", "smart-gap", "kpic-smart-gap"])
    b.set(xlim=(-0.5, 2.5), ylim=(-0.04, 1.04), xlabel="ClipKIT mode", ylabel="Selected branches found",
          title="Keeping only informative sites removes the signal")
    b.legend(loc="lower left")
    letter(a, "A", -35)
    letter(b, "B", -35)
    save(fig, "Figure_2")


def rule_key(fig, entries, ncol):
    """One legend for all panels, below them."""
    keys = [Line2D([], [], color=c, marker=m, ls="none", ms=7, mec="white", mew=0.5, label=lab.replace("BABAPPASnake, ", "")) for lab, c, m, _ in entries]
    fig.legend(handles=keys, loc="lower center", ncol=ncol, columnspacing=1.4, handletextpad=0.1, bbox_to_anchor=(0.52, 0.0))


def figure3():
    g = pd.concat([pd.read_csv(RES / f"{n}_genes.csv") for n in ("confirmatory", "hard")], ignore_index=True)
    g["false"], g["found"] = g.min_p_unselected <= 0.05, g.p_selected <= 0.05
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.95))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.945, bottom=0.14, wspace=0.27, hspace=0.46)
    a, b, c, d = axs.ravel()
    # confirmatory genes in three classes of indel rate, hard genes in two
    where = [("confirmatory", 0.003, 0.01), ("confirmatory", 0.01, 0.03), ("confirmatory", 0.03, 0.1), ("hard", 0.05, 0.085), ("hard", 0.085, 0.15)]
    names = ["0.003–\n0.01", "0.01–\n0.03", "0.03–\n0.1", "0.05–\n0.085", "0.085–\n0.15"]
    kinds = {"confirmatory": ("null_main", "selected"), "hard": ("null_hard", "selected_hard")}

    def by_rate(ax, col):
        for j, (r, (lab, colour, mk, ls)) in enumerate(RULES.items()):
            f, dx = r == OURS, (j - (len(RULES) - 1) / 2) * 0.09
            k = []
            for kind, lo, hi in where:
                q = g[(g["set"] == kinds[kind][col == "found"]) & (g.rule == r) & (g.indel_rate >= lo) & (g.indel_rate < hi)]
                k.append((q[col].sum(), len(q)))
            for x, (kk, n) in enumerate(k):
                ax.vlines(x + dx, *wilson(kk, n), color=colour, lw=LW, alpha=0.45)
            for part in (slice(0, 3), slice(3, 5)):
                x = np.arange(5)[part]
                ax.plot(x + dx, [kk / n for kk, n in k[part]], ls, color=colour, marker=mk, ms=8 if f else 6, lw=3.2 if f else LW,
                        mec="white", mew=0.5, label=lab if part.start == 0 else None, zorder=5 if f else 3)
        ax.axvline(2.5, color="#C9C9C9", lw=LW, zorder=0)
        for x, t in ((1, "confirmatory genes"), (3.5, "hard genes")):
            ax.text(x, 1.0, t, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8, color=GREY)
        ax.set_xticks(range(5), names)
        ax.set(xlim=(-0.45, 4.45), xlabel="Indel rate (events per codon per unit branch length)")

    by_rate(a, "false")
    a.axhline(0.05, color=GREY, lw=LW, ls="--", zorder=1)
    a.set(ylim=(-0.03, 1.12), ylabel="Null genes with a false call")
    a.set_yticks([0, 0.25, 0.5, 0.75, 1])
    by_rate(b, "found")
    b.set(ylim=(0, 0.85), ylabel="Selected branches found")

    def trade(ax, kind, top):
        """Every threshold of every rule."""
        nul, sel = (g[g["set"] == x] for x in kinds[kind])
        n0, n1 = nul.seed.nunique(), sel.seed.nunique()
        for r, (lab, colour, mk, ls) in RULES.items():
            u, v = np.sort(nul[nul.rule == r].min_p_unselected.values), sel[sel.rule == r].p_selected.values
            t, f = np.r_[0, u[: int(0.25 * n0) + 1]], r == OURS
            ax.step([(u < x).sum() / n0 for x in t], [(v < x).sum() / n1 if x else 0 for x in t], where="post", ls=ls, color=colour,
                    lw=3.2 if f else LW, zorder=5 if f else 3, label=lab)
        ax.axvline(0.05, color=GREY, lw=LW, ls="--", zorder=1)
        ax.set(xlim=(-0.005, 0.2), ylim=(0, top), xlabel="Null genes with a false call", ylabel="Selected branches found",
               title=f"{kind.capitalize()} genes, all thresholds")

    trade(c, "confirmatory", 0.66)
    trade(d, "hard", 0.8)
    rule_key(fig, RULES.values(), 6)
    for ax, x in zip((a, b, c, d), "ABCD"):
        letter(ax, x, -37)
    save(fig, "Figure_3")


def figure4():
    g = pd.read_csv(RES / "confirmatory_genes.csv")
    g["false"] = g.min_p_unselected <= 0.05
    fig, axs = plt.subplots(2, 2, figsize=(W, 5.0), gridspec_kw=dict(width_ratios=[1, 1.25]))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.945, bottom=0.17, wspace=0.24, hspace=0.42)
    a, b, c, d = axs.ravel()
    # A: what the twins predict against what happened, 320 null genes of the independent simulator in five classes
    t = pd.read_csv(RES / "twin_prediction.csv")
    t = t[(t.genes == "confirmatory and hard") & (t["class"] != "all")]
    a.plot([0, 0.72], [0, 0.72], color=GREY, lw=LW, ls="--", zorder=1)
    for name, fc, mk in (("MAFFT", "#222222", "s"), ("MUSCLE", "white", "o"), ("PRANK", "#222222", "^"), ("Clustal Omega", "#9A9A9A", "D"),
                         ("Kalign", "white", "v")):
        q = t[t.aligner == name]
        a.plot(q.predicted_by_twins, q.observed, ls="none", marker=mk, color=fc, ms=6, mec="#222222", mew=1.2, label=name)
    a.set(xlim=(0, 0.72), ylim=(0, 0.72), xlabel="Predicted by the twins", ylabel="Observed in null genes", title="Share of branches with p < 0.05")
    a.legend(loc="upper left", bbox_to_anchor=(0, 1.0))
    # B: broken assumptions
    sets = {"null_main": "none", "null_mnm": "adjacent\nmutations", "null_srv": "synonymous\nrates vary", "null_wrong_tree": "wrong\ntree"}
    for j, (r, (lab, colour, mk, _)) in enumerate(RULES.items()):
        q = g[g.rule == r].groupby("set")["false"].agg(["sum", "count"]).loc[list(sets)]
        x = np.arange(4) + (j - 2.5) * 0.13
        for xx, kk, n in zip(x, q["sum"], q["count"]):
            b.vlines(xx, *wilson(kk, n), color=colour, lw=LW, alpha=0.5)
        b.plot(x, q["sum"] / q["count"], ls="none", marker=mk, color=colour, ms=8 if r == OURS else 6.5, mec="white", mew=0.5)
    b.axhline(0.05, color=GREY, lw=LW, ls="--", zorder=1)
    b.set_xticks(range(4), sets.values())
    b.set(xlim=(-0.5, 3.5), ylim=(-0.03, 0.72), ylabel="Null genes with a false call", title="Assumption that is broken")
    # C, D: false share of the calls when every rule is corrected over all branches of all genes
    pooled, bare = ("BABAPPASnake, pooled test", "#5B3E99", "h", "-"), ("weights only, χ²", "#8C8C8C", "X", "-")
    many = {"MAFFT": RULES["MAFFT"], "PRANK codon": RULES["PRANK codon"], "all aligners agree": RULES["all aligners agree"],
            "BABAPPASnake, corrected test": RULES["BABAPPASnake, corrected test"], "weights only (chi-squared)": bare, "pooled twins": pooled,
            "true alignment": RULES["true alignment"]}
    for ax, name in ((c, "confirmatory"), (d, "hard")):
        t = pd.read_csv(RES / f"{name}_many_genes.csv")
        t = t[t.selected_genes > 0]
        few = sorted(t.selected_genes.unique())
        for r, (lab, colour, mk, ls) in many.items():
            q = t[t.p_values == r].set_index("selected_genes").loc[few]
            f = r == "pooled twins"
            y = q.false_proportion.where(q.true_calls + q.false_calls > 0)  # no calls: no share to show
            ax.plot(range(len(few)), y, ls, color=colour, marker=mk, ms=8 if f else 6, lw=3.2 if f else LW, mec="white", mew=0.5, zorder=5 if f else 3)
        ax.axhline(0.1, color=GREY, lw=LW, ls="--", zorder=1)
        ax.set_xticks(range(len(few)), few)
        ax.set(xlim=(-0.2, len(few) - 0.8), ylim=(-0.03, 1.02), xlabel=f"Selected genes among {t.null_genes.iloc[0]} null genes",
               ylabel="False share of calls", title=f"Many genes: {name} genes")
    d.text(1, 0.18, "pooled test: no calls", color=pooled[1], fontsize=8, ha="center", va="center")
    rule_key(fig, (*RULES.values(), pooled, bare), 4)
    for ax, x in zip((a, b, c, d), "ABCD"):
        letter(ax, x, -37)
    save(fig, "Figure_4")


def figure5():
    fig = plt.figure(figsize=(W, 3.35))
    a, b = fig.add_axes([0.185, 0.13, 0.225, 0.78]), fig.add_axes([0.605, 0.13, 0.265, 0.78])
    # A: ant orthogroups
    t = pd.read_csv(RES / "ants" / "ants_summary.csv").set_index("rule")
    order = [("Clustal Omega", "Clustal Omega", GREY), ("MUSCLE", "MUSCLE", GREY), ("MAFFT", "MAFFT", "#C46210"), ("Kalign", "Kalign", GREY),
             ("PRANK", "PRANK", GREY), ("PRANK codon", "PRANK, codons", "#3C8D7A"), ("all aligners agree", "all aligners agree", "#A8436B"),
             ("BABAPPASnake, corrected test", "BABAPPASnake,\ncorrected test", "#6FA8DC"), (OURS, "BABAPPASnake,\nrank test", FOCAL)]
    for y, (r, lab, col) in enumerate(order):
        n = t.branches_called[r]
        a.barh(y, n, color=col, height=0.72)
        a.text(n + 0.015 * t.branches_called.max(), y, str(n), va="center", fontsize=8)
    a.set_yticks(range(len(order)), [o[1] for o in order])
    a.set(ylim=(len(order) - 0.4, -0.6), xlim=(0, 1.16 * t.branches_called.max()), xlabel="Branches called",
          title=f"{t.genes.iloc[0]} ant genes")
    # B: Mx
    t = pd.read_csv(RES / "mx" / "whole_published_tree" / "branches.tsv", sep="\t").set_index("branch")
    names = {"Duck": "Duck", "clade(Mouse,Rat)": "Mouse + rat", "clade(Cow,Sheep)": "Cow + sheep", "Chicken": "Chicken", "Rat": "Rat",
             "clade(Cow,Pig,Sheep)": "Cow + sheep + pig", "Mouse": "Mouse"}
    names.update({k: "Mammals / birds" for k in t.index if k.count(",") >= 9})
    rows = [k for k in t.sort_values("p_corrected_before_holm").index if k in names]
    mk = {"wLRT_mafft:raw": ("MAFFT", "s"), "wLRT_muscle:raw": ("MUSCLE", "P"), "wLRT_prank:raw": ("PRANK", "^"),
          "wLRT_clustalo:raw": ("Clustal Omega", "X"), "wLRT_kalign:raw": ("Kalign", "D")}
    tr = b.get_yaxis_transform()
    for y, k in enumerate(rows):
        col = FOCAL if t.selected[k] == "yes" else "#7A7A7A"
        w = t.loc[k, list(mk)].astype(float)
        b.plot([w.min(), w.max()], [y, y], color=col, lw=LW, alpha=0.45, zorder=1)
        for c, (_, m) in mk.items():
            b.plot(w[c], y, ls="none", marker=m, color=col, ms=6.5, mec="white", mew=0.5, zorder=3)
        for x, v in ((1.13, t.p_rank[k]), (1.34, t.p_corrected[k])):
            b.text(x, y, f"{v:.3f}" if v < 0.0995 else f"{v:.2f}", transform=tr, va="center", ha="center", fontsize=8, color=col if col == FOCAL else GREY)
    for x, s in ((1.13, "p\nrank"), (1.34, "p\ncorrected")):
        b.text(x, -0.62, s, transform=tr, fontsize=8, va="bottom", ha="center", linespacing=1.0)
    b.set_yticks(range(len(rows)), [names[k] for k in rows])
    b.set(ylim=(len(rows) - 0.4, -0.6), xlim=(-0.8, 1.07 * t[list(mk)].loc[rows].max().max()), xlabel="Weighted statistic")
    b.set_title("Mx", style="italic")
    b.legend(handles=[Line2D([], [], ls="none", marker=m, color="#555555", ms=6.5, label=lab) for lab, m in mk.values()], loc="lower right",
             handletextpad=0.1)
    letter(a, "A", -90)
    letter(b, "B", -95)
    save(fig, "Figure_5")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE):
        for draw in (figure1, figure2, figure3, figure4, figure5):
            draw()
    print("wrote", ", ".join(sorted(f.name for f in OUT.glob("Figure_*.jpg"))))
