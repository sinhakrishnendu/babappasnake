"""Run codeml's branch-site test once; used only to validate the scan."""
from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np

from babappasnake.scripts.run_branchsite_batch import ALT_CTL, NULL_CTL, parse_lnL

from .codon import Tree


def run_codeml(aln: dict[str, str], tree: Tree, lengths: np.ndarray, branch: int, workdir: str, codonfreq: int = 2) -> float:
    d = Path(workdir)
    n = len(next(iter(aln.values())))
    (d / "a.phy").write_text(f" {len(aln)} {n}\n" + "".join(f"{k}  {s}\n" for k, s in aln.items()))
    (d / "t.nwk").write_text(tree.newick(lengths, label=branch) + "\n")

    def fit(tag, text):
        (d / tag).mkdir(exist_ok=True)
        (d / tag / "codeml.ctl").write_text(text)
        subprocess.run(["codeml", "codeml.ctl"], cwd=d / tag, stdin=subprocess.DEVNULL, capture_output=True, check=False)
        return parse_lnL(d / tag / "mlc")

    kw = dict(seqfile="../a.phy", treefile="../t.nwk", outfile="mlc", codonfreq=codonfreq)
    null = fit("null", NULL_CTL.format(**kw))
    alt = fit("alt", ALT_CTL.format(**kw))
    # codeml can stop at the null optimum or below it, so every start is used
    for k, w in enumerate(("0.4", "4", "15")):
        alt = max(alt, fit(f"alt{k}", ALT_CTL.format(**kw).replace("omega = 1.5", f"omega = {w}")))
    return 2 * (alt - null)
