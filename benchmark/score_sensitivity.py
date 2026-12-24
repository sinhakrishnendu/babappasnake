"""Weight exponents and masking thresholds on the confirmatory genes: python score_sensitivity.py RUN_DIR OUT.csv

Uses results/confirmatory.npz to know which branch was selected.  No twins: this isolates the choice of weights.
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from analyse import RES, load  # noqa: E402
from sensitivity import MASKS, POWERS  # noqa: E402

from babappasnake.twins.infer import holm, mixture_p  # noqa: E402

genes = {(g["set"].replace("null_main", "null"), g["seed"]): g for g in load(RES / "confirmatory.npz")}
rows = {}
diff = []
for f in sorted(Path(sys.argv[1]).glob("*.npz")):
    z = np.load(f)
    g = genes[str(z["set"]), int(z["seed"])]
    diff.append(np.abs(z["power"][:, POWERS.index(4)] - g["wlrt"]).max())
    sel = g["is_fg"] & (g["set"] == "selected")
    variants = {("exponent", 0): z["lrt"], **{("exponent", q): z["power"][:, i] for i, q in enumerate(POWERS)},
                **{("codons below this support removed", c): z["mask"][:, i] for i, c in enumerate(MASKS)}}
    for k, x in variants.items():
        p = holm(mixture_p(x.min(0)))
        r = rows.setdefault(k, dict(null=[], sel=[], other=0))
        if g["set"] == "selected":
            r["sel"].append(p[sel].min())
            r["other"] += int((p[~sel] <= 0.05).any())
        else:
            r["null"].append(p.min())
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["weights", "value", "null_genes", "null_genes_with_false_call", "selected_genes", "selected_branch_found",
                "false_call_elsewhere", "found_at_matched_5pct_error"])
    for (kind, v), r in rows.items():
        null, sel = np.sort(r["null"]), np.array(r["sel"])
        w.writerow([kind, v, null.size, int((null <= 0.05).sum()), sel.size, int((sel <= 0.05).sum()), r["other"],
                    int((sel < null[int(0.05 * null.size)]).sum())])
print(f"{len(diff)} genes; repeated analysis differs from the archived one by more than 0.01 in {sum(x > 0.01 for x in diff)}")
print(Path(sys.argv[2]).read_text())
