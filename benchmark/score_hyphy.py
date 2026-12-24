"""Score aBSREL and BUSTED-E beside the other rules on the same genes: python score_hyphy.py results/hyphy results/development.npz OUT.csv"""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from analyse import OURS, RANK, adjusted, load  # noqa: E402

hy, stats, out = sys.argv[1:]
genes = {(g["set"], g["seed"]): g for g in load(stats)}
TIPS = "ABCDEFGH"
rows, tally = [], {}
for f in sorted(Path(hy).glob("*.json")):
    r = json.loads(f.read_text())
    g = genes[(r["set"], r["seed"])]
    fg, sel = r["fg"], r["set"].startswith("sel")
    ours = adjusted(g)
    p = {"aBSREL, MAFFT": r["absrel_mafft"], "aBSREL, PRANK": r["absrel_prank"]}
    for name in ("MAFFT", "PRANK", "PRANK codon", "all aligners agree", OURS, RANK, "true alignment"):
        p[name] = dict(zip(TIPS, ours[name]))
    line = {"set": r["set"], "seed": r["seed"]}
    for name, q in p.items():
        false = any(v <= 0.05 for b, v in q.items() if not (sel and b == fg))
        hit = sel and q.get(fg, 1) <= 0.05
        any_ = any(v <= 0.05 for v in q.values())
        line[name] = f"{int(any_)};{int(false)};{int(hit)}"
        t = tally.setdefault((name, r["set"]), [0, 0, 0, 0])
        for k, v in enumerate((1, any_, false, hit)):
            t[k] += int(v)
    b = r["bustede_mafft"] <= 0.05  # gene-wide test: no branch is named
    line["BUSTED-E, MAFFT"] = f"{int(b)};;"
    t = tally.setdefault(("BUSTED-E, MAFFT", r["set"]), [0, 0, 0, 0])
    t[0] += 1
    t[1] += int(b)
    rows.append(line)
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["rule", "set", "genes", "genes_with_any_call", "genes_with_false_call", "selected_branch_found"])
    for (n, s), t in tally.items():
        gw = n.startswith("BUSTED")
        w.writerow([n, s, t[0], t[1], "" if gw else t[2], "" if gw or not s.startswith("sel") else t[3]])
for n in dict.fromkeys(k[0] for k in tally):
    print(f"{n:30s}", {s: tuple(tally[n, s]) for s in ("null_mid", "null_high", "sel_mid", "sel_high") if (n, s) in tally})
