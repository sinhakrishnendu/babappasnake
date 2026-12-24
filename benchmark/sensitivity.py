"""How much do the weight exponent and the masking threshold matter?  python sensitivity.py OUT_DIR JOBS SET:N,SET:N

Repeats the five alignments of the confirmatory genes and stores, for every branch and aligner, the likelihood-ratio
statistic with weights support**q for q = 1, 2, 4, 8, 16 and with codons masked below several support values.  No twins.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # one thread per process, set before NumPy is loaded
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from independent import simulate_gene  # noqa: E402
from run_confirmatory import SETS  # noqa: E402

from babappasnake.twins.codon import Tree  # noqa: E402
from babappasnake.twins.gene import DEFAULT_PATHWAYS  # noqa: E402
from babappasnake.twins.homology import branch_weights  # noqa: E402
from babappasnake.twins.pathways import run_pathways  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402

POWERS = (1, 2, 4, 8, 16)
MASKS = (0.5, 0.7, 0.9, 0.99)


def one(job):
    name, seed, out = job
    path = Path(out) / f"{name}_{seed}.npz"
    if path.exists():
        return seed
    d = simulate_gene(seed, **SETS[name][2])
    tree = Tree.from_newick(d["newick"].strip())
    lrt, power, mask = [], [], []
    for pw in run_pathways(d["cds"], DEFAULT_PATHWAYS):
        order = np.array(list(pw.aln))
        side = {v: np.isin(order, tree.tips_below(v)) for v in range(1, tree.n)}
        s = {v: branch_weights(pw.agree, pw.pairs, side[v], 1.0) for v in side}
        first = scan(pw.aln, tree, tips_only=False)
        lrt.append([b.lrt for b in first.branches])
        power.append([[b.wlrt for b in scan(pw.aln, tree, tips_only=False, start=first.m0, weights={v: s[v] ** q for v in s}).branches]
                      for q in POWERS])
        mask.append([[b.wlrt for b in scan(pw.aln, tree, tips_only=False, start=first.m0,
                                           weights={v: (s[v] >= c).astype(float) for v in s}).branches] for c in MASKS])
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, lrt=lrt, power=power, mask=mask, set=name, seed=seed)
    tmp.rename(path)
    return seed


if __name__ == "__main__":
    out, jobs = sys.argv[1], int(sys.argv[2])
    Path(out).mkdir(parents=True, exist_ok=True)
    work = []
    for spec in sys.argv[3].split(","):
        s, n = spec.split(":")
        work += [(i / int(n), s, SETS[s][0] + i) for i in range(int(n))]
    work = [(s, seed, out) for _, s, seed in sorted(work)]
    with ProcessPoolExecutor(jobs) as ex:
        for c, seed in enumerate(ex.map(one, work), 1):
            print(f"{c}/{len(work)} seed {seed}", flush=True)
    print("DONE", flush=True)
