"""aBSREL beside the other rules on the same confirmatory genes: python score_absrel.py COMP_DIR OUT.csv GENES_PER_SET   (after run_comparators.py)

OUT.csv: counts per rule.  OUT_genes.csv: smallest aBSREL p-value (Holm-corrected by HyPhy) of the other branches and of the selected branch.
"""
import csv
import json
import sys
from pathlib import Path

from analyse import OURS, RANK, RES, adjusted, load

comp, out, n = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
genes = {(g["set"], g["seed"]): g for g in load(RES / "confirmatory.npz")}
rules = ("aBSREL, MAFFT", "aBSREL, PRANK codon", "MAFFT", "PRANK codon", OURS, RANK, "true alignment")
tally, rows = {r: [0, 0, 0, 0] for r in rules}, []
for name, first in (("null", 100000), ("selected", 200000)):
    for seed in range(first, first + n):
        r, g = json.loads((comp / f"{name}_{seed}.json").read_text()), genes[("null_main" if name == "null" else name, seed)]
        fg = g["is_fg"] & (name == "selected")
        p = dict(adjusted(g))
        for key, rule in (("absrel_mafft", rules[0]), ("absrel_prank_codon", rules[1])):
            p[rule] = [1.0 if x is None else x for x in r[key]]
            assert len(p[rule]) == fg.size
        for rule in rules:
            other = min(x for x, f in zip(p[rule], fg) if not f)
            hit = min((x for x, f in zip(p[rule], fg) if f), default=1.0)
            t = tally[rule]
            t[0] += name == "null" and other <= 0.05
            t[1] += name == "selected" and hit <= 0.05
            t[2] += name == "selected" and other <= 0.05
            if rule in rules[:2]:
                rows.append([name, seed, rule, f"{other:.4g}", f"{hit:.4g}" if name == "selected" else ""])
for path, head, body in ((out, ["rule", "genes_per_set", "null_genes_with_false_call", "selected_branch_found", "selected_genes_with_call_elsewhere"],
                          [[r, n, *t[:3]] for r, t in tally.items()]),
                         (out.with_name(out.stem + "_genes.csv"), ["set", "seed", "rule", "min_p_unselected", "p_selected"], rows)):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        w.writerows(body)
for r, t in tally.items():
    print(f"{r:32s}", *t[:3])
