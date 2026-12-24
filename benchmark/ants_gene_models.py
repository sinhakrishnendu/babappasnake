"""Do wrong gene models explain calls in the ant genes?  python ants_gene_models.py GROUPS.json RUN_DIR OUT.csv

In three called genes the called species ends in, or contains, a stretch unrelated to the other species, as an intron read
through or a wrong exon boundary would leave.  The stretch is removed from that species and the gene is analysed again, with
the twins of the first analysis.  In a fourth gene the called species differs at one codon by three adjacent nucleotides, and this
codon is masked.  GROUPS.json holds the orthogroups of run_ants.py, RUN_DIR its output.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # one thread per process, set before NumPy is loaded
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from run_ants import TREE, newick, prune  # noqa: E402

from babappasnake.twins.codon import Tree  # noqa: E402
from babappasnake.twins.gene import DEFAULT_PATHWAYS, analyse_alignments  # noqa: E402
from babappasnake.twins.infer import holm, inflation, mixture_p, order_stat, twin_pvalues  # noqa: E402
from babappasnake.twins.pathways import translate  # noqa: E402


def keep(s, start=None, end=None, without=None, mask=None):
    """Drop what precedes the peptide `start`, what follows the peptide `end`, and the peptide `without`; mask the first codon of `mask`."""
    p = translate(s)
    if mask:
        i = 3 * p.index(mask)
        return s[:i] + "NNN" + s[i + 3:]
    if end:
        s = s[: 3 * (p.index(end) + len(end))]
    if without:
        i = p.index(without)
        s = s[: 3 * i] + s[3 * (i + len(without)):]
    return s[3 * translate(s).index(start):] if start else s


CASES = {
    "Hsal_09199": ("Atta_cephalotes", dict(end="LVILDLLLQRLE")),
    "Hsal_10297": ("Atta_cephalotes", dict(start="CDQKFVS", without="KILTFLNYYAV")),
    "Hsal_15105": ("Camponotus_floridanus", dict(end="DRLFVALGFEKV")),
    "Hsal_03732": ("Solenopsis_invicta", dict(mask="LNCRRP")),
}

if __name__ == "__main__":
    groups = {k.split("--")[0]: v for k, v in json.loads(Path(sys.argv[1]).read_text()).items()}
    with open(sys.argv[3], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["reference_gene", "species", "gene_model", "codons_removed", "weighted_lrt", "p_corrected", "p_rank"])
        for gene, (sp, how) in CASES.items():
            z, g = np.load(Path(sys.argv[2]) / f"{gene}.npz"), groups[gene]
            twins = z["twin_wlrt"].astype(float)
            tree = Tree.from_newick(newick(prune(TREE, set(g))) + ";")
            for label, seqs in (("as annotated", g), ("one codon masked" if "mask" in how else "suspect stretch removed", {**g, sp: keep(g[sp], **how)})):
                names, stats, _, _ = analyse_alignments(seqs, tree, DEFAULT_PATHWAYS, False)
                k, x = names.index(sp), order_stat(stats[1], 5)
                row = [gene, sp, label, (len(g[sp]) - len(seqs[sp])) // 3, f"{x[k]:.3f}",
                       f"{holm(mixture_p(x / inflation(twins, 5)))[k]:.4g}", f"{twin_pvalues(stats[1], twins, 5)[1][k]:.4g}"]
                w.writerow(row)
                fh.flush()
                print(*row, flush=True)
