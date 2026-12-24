"""Scan against codeml on identical alignments: python validate_codeml.py OUT.csv JOBS NGENES"""
import csv
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import numpy as np  # noqa: E402
from truth import simulate  # noqa: E402

from babappasnake.twins.codeml_ref import run_codeml  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402


def one(seed):
    sel = seed % 2 == 0
    d = simulate(seed, indel_rate=0.03, p2=0.12 if sel else 0.0)
    aln, tree = d["true_aln"], d["tree"]
    t0 = time.time()
    r = scan(aln, tree)
    t_scan = time.time() - t0
    other = np.random.default_rng(seed).choice([tree.names[v] for v in tree.leaves if tree.names[v] != d["fg"]])
    rows = []
    for name in (d["fg"], str(other)):
        with tempfile.TemporaryDirectory() as tmp:
            t0 = time.time()
            c = run_codeml(aln, tree, r.m0.lengths, tree.names.index(name), tmp)
            rows.append([seed, name, int(sel and name == d["fg"]), r.lrt()[name], c, t_scan, time.time() - t0])
    return rows


if __name__ == "__main__":
    out, jobs, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    with ProcessPoolExecutor(jobs) as ex, open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["seed", "branch", "selected", "scan_lrt", "codeml_lrt", "scan_seconds_all_tips", "codeml_seconds_one_branch"])
        for rows in ex.map(one, range(30000, 30000 + n)):
            w.writerows(rows)
            fh.flush()
