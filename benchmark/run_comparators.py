"""Published tools on the confirmatory genes: python run_comparators.py OUT_DIR JOBS SET:N,SET:N [absrel] [macse]

absrel  aBSREL (HyPhy) on the MAFFT and codon-PRANK alignments, all branches, default settings, Holm-corrected p-values
macse   the ordinary branch-site test (all-branch scan) on the MACSE v2 codon alignment

The genes are the first N of each set of run_confirmatory.py, so every comparison is paired.
"""
import json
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
from independent import shake, simulate_gene  # noqa: E402
from run_confirmatory import SETS, prank_codon  # noqa: E402

from babappasnake.twins.codon import Tree  # noqa: E402
from babappasnake.twins.pathways import _read_fasta, align_codons  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402


def labelled(tree):
    """Newick with an explicit label N<v> on every internal node, so that HyPhy's branches can be matched to ours."""
    def rec(v):
        kids = tree.children[v]
        return tree.names[v] if not kids else "(" + ",".join(rec(c) for c in kids) + ")" + (f"N{v}" if v else "")
    return rec(0) + ";"


def absrel(aln, tree, tmp):
    f, t, o = (Path(tmp) / x for x in ("a.fa", "a.nwk", "a.json"))
    f.write_text("".join(f">{n}\n{s}\n" for n, s in aln.items()))
    t.write_text(labelled(tree))
    subprocess.run(["hyphy", "CPU=1", "absrel", "--alignment", str(f), "--tree", str(t), "--output", str(o)],
                   capture_output=True, stdin=subprocess.DEVNULL, check=False)
    p = {k: v.get("Corrected P-value") for k, v in json.loads(o.read_text())["branch attributes"]["0"].items()}
    o.unlink()
    return [p.get(tree.names[v] if not tree.children[v] else f"N{v}") for v in range(1, tree.n)]


def macse(cds, tmp):
    f, o = Path(tmp) / "m.fa", Path(tmp) / "m_nt.fa"
    f.write_text("".join(f">{n}\n{s}\n" for n, s in cds.items()))
    subprocess.run(["macse", "-prog", "alignSequences", "-seq", str(f), "-out_NT", str(o), "-out_AA", f"{tmp}/m_aa.fa"],
                   capture_output=True, stdin=subprocess.DEVNULL, check=True)
    aln = _read_fasta(o)
    clean = {n: "".join(s[i:i + 3] if set(s[i:i + 3]) <= set("ACGT") else "---" for i in range(0, len(s), 3)) for n, s in aln.items()}
    return {n: clean[n] for n in cds}


def one(job):
    name, seed, out, what = job
    path = Path(out) / f"{name}_{seed}.json"
    rec = json.loads(path.read_text()) if path.exists() else {"set": name, "seed": seed}
    _, _, kw, wrong = SETS[name]
    d = simulate_gene(seed, **kw)
    tree = Tree.from_newick(shake(d["newick"], np.random.default_rng(seed)) if wrong else d["newick"].strip())
    with tempfile.TemporaryDirectory() as tmp:
        if "macse" in what and "macse_lrt" not in rec:
            rec["macse_lrt"] = [round(b.lrt, 5) for b in scan(macse(d["cds"], tmp), tree, tips_only=False).branches]
        if "absrel" in what and "absrel_prank_codon" not in rec:
            t0 = time.time()
            rec["absrel_mafft"] = absrel(align_codons(d["cds"], "mafft"), tree, tmp)
            rec["absrel_prank_codon"] = absrel(prank_codon(d["cds"]), tree, tmp)
            rec["absrel_seconds"] = round((time.time() - t0) / 2, 1)
    path.write_text(json.dumps(rec))
    return seed


if __name__ == "__main__":
    out, jobs, what = sys.argv[1], int(sys.argv[2]), sys.argv[4:] or ["absrel", "macse"]
    Path(out).mkdir(parents=True, exist_ok=True)
    work = []
    for spec in sys.argv[3].split(","):
        s, n = spec.split(":")
        work += [(i / int(n), s, SETS[s][0] + i) for i in range(int(n))]
    work = [(s, seed, out, what) for _, s, seed in sorted(work)]
    with ProcessPoolExecutor(jobs) as ex:
        for c, seed in enumerate(ex.map(one, work), 1):
            print(f"{c}/{len(work)} seed {seed}", flush=True)
    print("DONE", flush=True)
