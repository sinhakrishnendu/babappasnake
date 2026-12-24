"""Add codon alignments by PRANK to the development genes: python development_codon.py OUT.csv JOBS"""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from run_benchmark import SETS  # noqa: E402
from run_confirmatory import prank_codon  # noqa: E402
from truth import simulate  # noqa: E402

from babappasnake.twins.scan import scan  # noqa: E402


def one(job):
    name, seed = job
    d = simulate(seed, **SETS[name][3])
    pc, true = scan(prank_codon(d["cds"]), d["tree"]).branches, scan(d["true_aln"], d["tree"]).branches
    return [[name, seed, k, f"{a.lrt:.5f}", f"{b.lrt:.5f}"] for k, (a, b) in enumerate(zip(pc, true))]


if __name__ == "__main__":
    work = [(s, v[0] + i) for s, v in SETS.items() if not s.startswith("pilot") for i in range(v[1])]
    with ProcessPoolExecutor(int(sys.argv[2])) as ex, open(sys.argv[1], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["set", "seed", "tip", "prank_codon_lrt", "true_lrt"])
        for rows in ex.map(one, work):
            w.writerows(rows)
            fh.flush()
    print("DONE")
