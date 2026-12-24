"""Real genes: orthologs of seven ant species.  python run_ants.py POSIGENE_TEST_DATA OUT_DIR JOBS

POSIGENE_TEST_DATA is the folder test_data of https://github.com/gengit/PosiGene (Sahm et al., 2017), coding sequences of
automatically annotated ant genomes.  Orthologs are reciprocal best hits with Harpegnathos saltator.  Nothing is curated.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # one thread per process, set before NumPy is loaded
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from run_confirmatory import prank_codon  # noqa: E402

from babappasnake.twins.codon import Tree  # noqa: E402
from babappasnake.twins.gene import analyse  # noqa: E402
from babappasnake.twins.pathways import _read_fasta, clean_cds, translate  # noqa: E402
from babappasnake.twins.scan import scan  # noqa: E402

# Harpegnathos is the outgroup; relationships of the subfamilies follow Moreau et al. (2006)
TREE = ("Harpegnathos_saltator", ("Linepithema_humile", ("Camponotus_floridanus", ("Pogonomyrmex_barbatus", ("Solenopsis_invicta",
        ("Atta_cephalotes", "Acromyrmex_echinatior"))))))
REF = "Harpegnathos_saltator"


def prune(t, keep):
    if isinstance(t, str):
        return t if t in keep else None
    kids = [k for k in (prune(c, keep) for c in t) if k]
    return kids[0] if len(kids) == 1 else (tuple(kids) or None)


def newick(t):
    return t if isinstance(t, str) else "(" + ",".join(map(newick, t)) + ")"


def orthogroups(folder):
    from Bio import Align
    from Bio.Align import substitution_matrices

    al = Align.PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"), open_gap_score=-11, extend_gap_score=-1)
    cds, dropped = {}, 0
    for f in sorted(Path(folder).glob("*_sample.fasta")):
        sp, cds_sp = f.name.replace("_sample.fasta", ""), {}
        for n, s in _read_fasta(f).items():
            try:
                s = clean_cds({n: s})[n]
                if set(s) <= set("ACGT") and len(s) >= 150:
                    cds_sp[n] = s
                else:
                    dropped += 1
            except ValueError:  # not in frame, or a stop codon inside
                dropped += 1
        cds[sp] = cds_sp
    prot = {sp: {n: translate(s) for n, s in d.items()} for sp, d in cds.items()}
    groups = {n: {REF: s} for n, s in cds[REF].items()}
    for sp in cds:
        if sp == REF:
            continue
        score = {(a, b): al.score(p, q) for a, p in prot[REF].items() for b, q in prot[sp].items()}
        for a in prot[REF]:
            b = max(prot[sp], key=lambda x: score[a, x])
            if max(prot[REF], key=lambda x: score[x, b]) == a and score[a, b] >= 100:
                groups[a][sp] = cds[sp][b]
    return groups, dropped


def one(job):
    name, cds, out = job
    path = Path(out) / f"{name}.npz"
    if path.exists():
        return name
    tree = Tree.from_newick(newick(prune(TREE, set(cds))) + ";")
    r = analyse(cds, tree, n_twins=40, tips_only=False, seed=1)
    codon = [b.lrt for b in scan(prank_codon(cds), tree, tips_only=False).branches]
    np.savez_compressed(path, lrt=r.lrt, wlrt=r.wlrt, twin_lrt=r.twin_lrt.astype(np.float32), twin_wlrt=r.twin_wlrt.astype(np.float32),
                        prank_codon=codon, branches=r.branches, pathways=r.pathways, taxa=len(cds),
                        lengths=[len(s) // 3 for s in cds.values()], species=list(cds))
    return name


if __name__ == "__main__":
    data, out, jobs = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    if data.endswith(".json"):  # orthogroups found on another computer
        groups, dropped = json.loads(Path(data).read_text()), "?"
    else:
        groups, dropped = orthogroups(data)
    use = {n.split("--")[0]: g for n, g in groups.items() if len(g) >= 5}
    print(f"{len(groups)} reference genes, {dropped} sequences not in frame or with stops, {len(use)} orthogroups with 5 to 7 species", flush=True)
    (out / "orthogroups.json").write_text(json.dumps({n: sorted(g) for n, g in use.items()}, indent=1))
    (out / "groups.json").write_text(json.dumps(use))  # with sequences, for ants_gene_models.py
    with ProcessPoolExecutor(jobs) as ex:
        for c, n in enumerate(ex.map(one, [(n, g, out) for n, g in use.items()]), 1):
            print(f"{c}/{len(use)} {n}", flush=True)
    print("DONE", flush=True)
