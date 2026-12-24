"""Hard cases for the scan: python validate_scan.py OUT.csv JOBS NGENES

New genes from independent.py, aligned with MAFFT (errors included), terminal and internal branches.  Two branches per
gene are compared with codeml: the selected one, and the other branch with the largest scan statistic, where alignment
error or the scan's approximations should hurt most.  codeml is started from four values of omega.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # one thread per process, set before NumPy is loaded
import csv
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from independent import simulate_gene  # noqa: E402

from babappasnake.twins.codeml_ref import run_codeml  # noqa: E402
from babappasnake.twins.codon import Tree  # noqa: E402
from babappasnake.twins.pathways import align_codons  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402


def one(seed):
    d = simulate_gene(seed, selected=True, taxa=6 + seed % 9, codons=200, depth=0.08 + 0.03 * (seed % 6), indel_rate=0.05)
    tree = Tree.from_newick(d["newick"])
    aln = align_codons(d["cds"], "mafft")
    r = scan(aln, tree, tips_only=False)
    everyone, fg = set(d["cds"]), set(d["fg_side"])
    lrt = {v: b.lrt for v, b in zip(range(1, tree.n), r.branches)}
    sel = next(v for v in lrt if set(tree.tips_below(v)) in (fg, everyone - fg))
    other = max((v for v in lrt if v != sel), key=lrt.get)
    rows = []
    for v in (sel, other):
        with tempfile.TemporaryDirectory() as tmp:
            rows.append([seed, len(everyone), int(v == sel), int(not tree.children[v]), f"{lrt[v]:.4f}",
                         f"{run_codeml(aln, tree, r.m0.lengths, v, tmp):.4f}"])
    return rows


if __name__ == "__main__":
    out, jobs, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    with ProcessPoolExecutor(jobs) as ex, open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["seed", "taxa", "selected_branch", "terminal", "scan_lrt", "codeml_lrt"])
        for rows in ex.map(one, range(400000, 400000 + n)):
            w.writerows(rows)
            fh.flush()
