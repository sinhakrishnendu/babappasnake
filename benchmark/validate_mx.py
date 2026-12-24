"""Scan against codeml on Mx: python validate_mx.py ALIGNMENT.fasta OUT.csv JOBS   (alignment written by babappasnake-twins)"""
import csv
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from babappasnake.twins.codeml_ref import run_codeml  # noqa: E402
from babappasnake.twins.codon import Tree  # noqa: E402
from babappasnake.twins.pathways import _read_fasta  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402

BRANCHES = ("Duck", "clade(Mouse,Rat)", "clade(Cow,Sheep)", "Chicken")


def one(job):
    aln, tree, lengths, v = job
    with tempfile.TemporaryDirectory() as tmp:
        return run_codeml(aln, tree, lengths, v, tmp)


if __name__ == "__main__":
    aln = _read_fasta(Path(sys.argv[1]))
    tree = Tree.from_newick((HERE / "data" / "mx_topology.nwk").read_text().strip())
    r = scan(aln, tree, tips_only=False)
    v = [next(k for k, b in zip(range(1, tree.n), r.branches) if b.name == n) for n in BRANCHES]
    with ProcessPoolExecutor(int(sys.argv[3])) as ex, open(sys.argv[2], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["branch", "scan_lrt", "codeml_lrt"])
        for n, k, c in zip(BRANCHES, v, ex.map(one, [(aln, tree, r.m0.lengths, k) for k in v])):
            w.writerow([n, f"{r.branches[k - 1].lrt:.4f}", f"{c:.4f}"])
            fh.flush()
