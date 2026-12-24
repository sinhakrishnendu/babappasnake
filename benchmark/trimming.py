"""What trimming does to the branch-site test: python trimming.py OUT.csv JOBS"""
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from run_benchmark import SETS  # noqa: E402
from truth import simulate  # noqa: E402

from babappasnake.twins.pathways import align_codons, trim  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402


def one(job):
    name, seed = job
    d = simulate(seed, **SETS[name][3])
    rows = []
    for a in ("mafft", "prank", "true"):
        raw = d["true_aln"] if a == "true" else align_codons(d["cds"], a)
        for mode in ("raw", "smart-gap", "kpic-smart-gap"):
            aln = trim(raw, mode)
            for b in scan(aln, d["tree"]).branches:
                rows.append([name, seed, a, mode, len(next(iter(aln.values()))) // 3, b.name, int(b.name == d["fg"]), f"{b.lrt:.4f}"])
    return rows


if __name__ == "__main__":
    jobs = [(s, SETS[s][0] + i) for s in ("null_mid", "null_high", "sel_mid", "sel_high") for i in range(50)]
    with ProcessPoolExecutor(int(sys.argv[2])) as ex, open(sys.argv[1], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["set", "seed", "aligner", "trimming", "codons", "branch", "is_foreground", "lrt"])
        for rows in ex.map(one, jobs):
            w.writerows(rows)
            fh.flush()
