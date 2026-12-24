"""aBSREL and BUSTED-E on development genes (Table 2): python run_hyphy.py OUT_DIR JOBS SET:FIRST:N,SET:FIRST:N

Defaults: the 60 genes of the paper.  Holm-corrected aBSREL p-values of the terminal branches on MAFFT and PRANK protein
alignments, and the gene-wide p-value of BUSTED-E on MAFFT alignments.  score_hyphy.py scores the output.
"""
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]

from run_benchmark import SETS  # noqa: E402
from truth import simulate  # noqa: E402

from babappasnake.twins.pathways import align_codons  # noqa: E402

GENES = "null_mid:11065:15,null_high:12065:15,sel_mid:21035:15,sel_high:22035:15"


def hyphy(method, aln, tree, extra, tmp):
    f, t, o = (Path(tmp) / x for x in ("a.fa", "a.nwk", "a.json"))
    f.write_text("".join(f">{n}\n{s}\n" for n, s in aln.items()))
    t.write_text(tree.newick() + "\n")
    o.unlink(missing_ok=True)
    subprocess.run(["hyphy", "CPU=1", method, "--alignment", str(f), "--tree", str(t), "--output", str(o), *extra],
                   capture_output=True, stdin=subprocess.DEVNULL, check=False)
    return json.loads(o.read_text())


def one(job):
    name, seed, out = job
    path = Path(out) / f"{name}_{seed}.json"
    if path.exists():
        return seed
    d = simulate(seed, **SETS[name][3])
    rec = {"set": name, "seed": seed, "fg": d["fg"]}
    with tempfile.TemporaryDirectory() as tmp:
        for aligner in ("mafft", "prank"):
            aln = align_codons(d["cds"], aligner)
            j = hyphy("absrel", aln, d["tree"], ["--branches", BRANCHES], tmp)["branch attributes"]["0"]
            rec[f"absrel_{aligner}"] = {n: j[n].get("Corrected P-value") for n in d["cds"]}
            if aligner == "mafft":
                j = hyphy("busted", aln, d["tree"], ["--error-sink", "Yes", "--branches", BRANCHES], tmp)
                rec["bustede_mafft"] = j["test results"]["p-value"]
    path.write_text(json.dumps(rec))
    return seed


BRANCHES = "Leaves"  # as in the other rules on these genes, only terminal branches are tested

if __name__ == "__main__":
    out, jobs = sys.argv[1], int(sys.argv[2])
    Path(out).mkdir(parents=True, exist_ok=True)
    work = [(s, int(a) + i, out) for s, a, n in (x.split(":") for x in (sys.argv[3] if len(sys.argv) > 3 else GENES).split(",")) for i in range(int(n))]
    with ProcessPoolExecutor(jobs) as ex:
        for c, seed in enumerate(ex.map(one, work), 1):
            print(f"{c}/{len(work)} seed {seed}", flush=True)
