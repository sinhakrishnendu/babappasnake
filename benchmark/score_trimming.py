"""Summary of the trimming experiment: python score_trimming.py TRIMMING.csv OUT.csv   (ordinary test, Holm, 5% per gene)"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent)]
from babappasnake.twins.infer import chi2_p, holm  # noqa: E402

t = pd.read_csv(sys.argv[1])
key = ["set", "aligner", "trimming"]
t["called"] = t.groupby([*key, "seed"])["lrt"].transform(lambda x: holm(chi2_p(x.values)) <= 0.05).astype(bool)
sel = t.set.str.startswith("sel") if not callable(t.set) else t["set"].str.startswith("sel")
t["true_call"], t["false_call"] = t.called & sel & (t.is_foreground == 1), t.called & ~(sel & (t.is_foreground == 1))
g = t.groupby([*key, "seed"]).agg(false=("false_call", "any"), found=("true_call", "any"), codons=("codons", "first")).reset_index()
out = g.groupby(key).agg(genes=("seed", "size"), false=("false", "sum"), found=("found", "sum"), codons=("codons", "mean")).reset_index()
out.to_csv(sys.argv[2], index=False)
print(out.to_string())
