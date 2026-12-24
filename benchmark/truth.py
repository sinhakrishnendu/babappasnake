"""Ground-truth simulator for the benchmark.

Deliberately NOT the twin model: omega varies over eight classes drawn from a
beta distribution, indel lengths follow a power law, and indels concentrate in
a hot segment.  The twins assume two omega classes and geometric indels, so
calibration is tested under misspecification.
"""
import numpy as np
from scipy.stats import beta

from babappasnake.twins.codon import N, RateModel, Tree
from babappasnake.twins.simulate import IndelModel, SiteClasses, evolve

TREE8 = "(((A:0.25,B:0.25):0.12,(C:0.2,D:0.3):0.1):0.1,(E:0.35,F:0.3):0.1,(G:0.3,H:0.4):0.12);"


def simulate(seed, depth=1.0, indel_rate=0.05, n_codons=200, p2=0.0, omega2=6.0, relaxed=0.0, fg=None, newick=TREE8):
    rng = np.random.default_rng(seed)
    tree = Tree.from_newick(newick)
    names = [tree.names[i] for i in tree.leaves]
    fg = names[int(rng.integers(len(names)))] if fg is None else fg
    v = tree.names.index(fg)
    pi = rng.dirichlet(np.ones(N) * 6)
    pi = np.maximum(pi, 1e-4) / np.maximum(pi, 1e-4).sum()
    rm = RateModel(float(rng.uniform(1.5, 4.0)), pi, 0.25)
    K = 8
    w = beta.ppf((np.arange(K) + 0.5) / K, 0.4, 1.6)  # mean about 0.2, some sites near 1
    share = np.ones(K) / K
    # each class has a normal, a relaxed and a selected copy on the foreground
    prob = np.r_[share * (1 - p2 - relaxed), share * relaxed, share * p2]
    bg = np.r_[w, w, w]
    fgw = np.r_[w, np.ones(K), np.full(K, omega2)]
    ind = IndelModel(rate=indel_rate, zipf=1.7, max_length=30, hot_fraction=0.25, hot_factor=5.0)
    # keep the mean event rate equal to indel_rate despite the hot segment
    ind.rate = indel_rate / (0.25 * 5.0 + 0.75)
    tips, aln, cls = evolve(tree, tree.lengths * depth, rm, SiteClasses(prob, bg, fgw), n_codons, ind, rng,
                            foreground=v, with_truth=True)
    return {"tree": tree, "fg": fg, "cds": tips, "true_aln": aln, "selected": cls >= 2 * K}
