"""Nested simulation benchmark: python run_benchmark.py OUTDIR JOBS SHARD/NSHARDS SET

Every gene is simulated by truth.py (not the twin model), analysed as a user
would analyse it, and saved in full: LRTs of every pathway, of the true
alignment, and of all twins, so that any decision rule can be scored later.
"""
import os

os.environ["OMP_NUM_THREADS"] = "1"
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]

from truth import simulate  # noqa: E402

from babappasnake.twins.gene import analyse  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402

SETS = {
    # name: (first seed, genes, twins, simulate() arguments)
    "pilot_null": (4000, 16, 39, dict(indel_rate=0.08)),
    "pilot_sel": (4100, 16, 39, dict(indel_rate=0.08, p2=0.12)),
    "null_low": (10000, 80, 39, dict(indel_rate=0.02)),
    "null_mid": (11000, 80, 39, dict(indel_rate=0.05)),
    "null_high": (12000, 80, 39, dict(indel_rate=0.08)),
    "relaxed_mid": (13000, 60, 39, dict(indel_rate=0.05, relaxed=0.4)),
    "sel_low": (20000, 50, 39, dict(indel_rate=0.02, p2=0.12)),
    "sel_mid": (21000, 50, 39, dict(indel_rate=0.05, p2=0.12)),
    "sel_high": (22000, 50, 39, dict(indel_rate=0.08, p2=0.12)),
}


def one(job):
    name, seed, out = job
    path = Path(out) / f"{name}_{seed}.pkl"
    if path.exists():
        return seed
    _, _, K, kw = SETS[name]
    d = simulate(seed, **kw)
    t0 = time.time()
    r = analyse(d["cds"], d["tree"], n_twins=K, seed=seed)
    secs = time.time() - t0
    true = scan(d["true_aln"], d["tree"])
    rec = dict(set=name, seed=seed, args=kw, fg=d["fg"], branches=r.branches, pathways=r.pathways, lrt=r.lrt,
               wlrt=r.wlrt, twin_lrt=r.twin_lrt, twin_wlrt=r.twin_wlrt, true_lrt=[b.lrt for b in true.branches],
               adj_p=r.adj_p, raw_p=r.raw_p, supporting=r.supporting, seconds=secs, failed=r.failed_twins,
               models=[(m.aligner, float(m.indel_rate), float(m.indel_mean)) for m in r.models],
               aln_len=[len(next(iter(a.aln.values()))) // 3 for a in r.alignments])
    tmp = path.with_suffix(".tmp")
    tmp.write_bytes(pickle.dumps(rec))
    tmp.rename(path)
    return seed


if __name__ == "__main__":
    out, jobs, shard, names = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4].split(",")
    k, n = map(int, shard.split("/"))
    Path(out).mkdir(parents=True, exist_ok=True)
    # interleave the sets so that a partial run is still balanced
    work = sorted(((i / SETS[s][1], s, SETS[s][0] + i) for s in names for i in range(SETS[s][1])))
    work = [(s, seed, out) for j, (_, s, seed) in enumerate(work) if j % n == k]
    with ProcessPoolExecutor(jobs) as ex:
        for c, seed in enumerate(ex.map(one, work), 1):
            print(f"{c}/{len(work)} seed {seed}", flush=True)
    print("DONE", flush=True)
