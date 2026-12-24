"""Confirmatory benchmark: new genes from the independent simulator, analysed with the frozen rule.

python run_confirmatory.py OUT_DIR JOBS SHARD/OF [SET,SET,...]

The decision rule was fixed on the development genes of run_benchmark.py before any of these genes was simulated.
All branches of every gene are tested, terminal and internal.  Every statistic is stored, so any rule can be scored.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # one thread per process, set before NumPy is loaded
import json
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from independent import shake, simulate_gene  # noqa: E402

from babappasnake.twins.codon import Tree  # noqa: E402
from babappasnake.twins.gene import analyse  # noqa: E402
from babappasnake.twins.pathways import _read_fasta  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402

K = 40
FIX = dict(taxa=10, codons=250, depth=0.15, indel_rate=0.03)
SETS = {  # name: (first seed, genes, simulate_gene() arguments, wrong tree?)
    "null": (100000, 200, {}, False),
    "selected": (200000, 120, dict(selected=True), False),
    "null_mnm": (300000, 50, dict(FIX, mnm=0.03), False),
    "null_srv": (310000, 50, dict(FIX, srv=0.5), False),
    "null_wrong_tree": (320000, 50, dict(FIX), True),
}
# second round, planned after the first had been scored (see PLAN_hard_genes.md); run it by naming the sets
HARD = dict(indel_range=(0.05, 0.15))
SETS2 = {"null_hard": (500000, 120, dict(HARD), False), "selected_hard": (600000, 80, dict(HARD, selected=True), False)}
MASK = 0.9  # comparator: drop codons whose cross-aligner support is below this value, then use the ordinary test


def prank_codon(cds):
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "a.fa"
        f.write_text("".join(f">{n}\n{s}\n" for n, s in cds.items()))
        subprocess.run(["prank", f"-d={f}", f"-o={tmp}/o", "-codon", "-F", "-once", "-seed=1", "-quiet"], capture_output=True,
                       cwd=tmp, stdin=subprocess.DEVNULL)
        return _read_fasta(next(Path(tmp).glob("o*.fas")))


def one(job):
    name, seed, out = job
    path = Path(out) / f"{name}_{seed}.npz"
    if path.exists():
        return seed
    _, _, kw, wrong = {**SETS, **SETS2}[name]
    d = simulate_gene(seed, **kw)
    tree = Tree.from_newick(shake(d["newick"], np.random.default_rng(seed)) if wrong else d["newick"].strip())
    t0 = time.time()
    r = analyse(d["cds"], tree, n_twins=K, tips_only=False, seed=seed)
    secs = time.time() - t0
    n = len(tree.leaves)
    sides = [frozenset(tree.tips_below(v)) for v in range(1, tree.n)]
    everyone = frozenset(d["cds"])
    fg = frozenset(d["fg_side"])
    is_fg = np.array([s == fg or everyone - s == fg for s in sides])
    tip = np.array([len(s) == 1 or len(s) == n - 1 for s in sides])
    masked = []
    for pw, fit in zip(r.alignments, r.fits):
        w = {}
        order = np.array(list(pw.aln))
        for v in range(1, tree.n):
            b = np.isin(order, tree.tips_below(v))
            a, c = pw.agree[b][:, ~b].sum((0, 1)), pw.pairs[b][:, ~b].sum((0, 1))
            w[v] = (np.where(c > 0, a / np.maximum(c, 1), 0.0) >= MASK).astype(float)
        masked.append([b.wlrt for b in scan(pw.aln, tree, tips_only=False, start=fit.m0, weights=w).branches])
    true = [b.lrt for b in scan(d["true_aln"], tree, tips_only=False).branches]
    codon = [b.lrt for b in scan(prank_codon(d["cds"]), tree, tips_only=False).branches]
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, lrt=r.lrt, wlrt=r.wlrt, twin_lrt=r.twin_lrt.astype(np.float32), twin_wlrt=r.twin_wlrt.astype(np.float32),
                        masked=np.array(masked), true_lrt=true, prank_codon=codon, is_fg=is_fg, is_tip=tip, seconds=secs,
                        failed=r.failed_twins, set=name, seed=seed, pathways=np.array(r.pathways),
                        meta=json.dumps(dict(d["meta"], fg_side=d["fg_side"], est_indel=[float(m.indel_rate) for m in r.models])))
    tmp.rename(path)
    return seed


if __name__ == "__main__":
    out, jobs, shard = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    names = sys.argv[4].split(",") if len(sys.argv) > 4 else list(SETS)
    k, of = map(int, shard.split("/"))
    Path(out).mkdir(parents=True, exist_ok=True)
    # interleave the sets so that an interrupted run is still balanced; seeds ascend within each set
    sets = {**SETS, **SETS2}
    work = sorted(((i / sets[s][1], s, sets[s][0] + i) for s in names for i in range(sets[s][1])))
    work = [(s, seed, out) for j, (_, s, seed) in enumerate(work) if j % of == k]
    with ProcessPoolExecutor(jobs) as ex:
        for c, seed in enumerate(ex.map(one, work), 1):
            print(f"{c}/{len(work)} seed {seed}", flush=True)
    print("DONE", flush=True)
