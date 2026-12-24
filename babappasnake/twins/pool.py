"""Many genes: p-values and false discovery rates from the neutral twins of all genes together."""
from __future__ import annotations

import argparse
import csv
import sys
import zipfile
from pathlib import Path

import numpy as np

from .infer import bh, inflation, pooled_p, twin_pvalues


FEW = 100  # genes; below this the pooled null distribution is dominated by single genes


def gene_names(folders: list[Path]) -> list[str]:
    """Folder names, with as many parent folders as are needed to tell the genes apart."""
    depth = 1
    while len({f.parts[-depth:] for f in folders}) < len(folders):
        depth += 1
    return ["/".join(f.parts[-depth:]) for f in folders]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="babappasnake-twins-pool",
        description="Combine the output folders of babappasnake-twins from many genes. The twins of all genes give the "
                    "distribution of the statistic without positive selection, and the false discovery rate is controlled "
                    "over all branches of all genes.",
    )
    ap.add_argument("runs", nargs="+", type=Path, help="output folders of babappasnake-twins, including genes without a call")
    ap.add_argument("--out", type=Path, default=Path("pooled.tsv"), help="table to write (default: pooled.tsv)")
    ap.add_argument("--fdr", type=float, default=0.1, help="false discovery rate for the column 'selected' (default: 0.1)")
    a = ap.parse_args(argv)
    if not 0 < a.fdr < 1:
        ap.error("--fdr must lie between 0 and 1")
    missing = [str(r) for r in a.runs if not (r / "twins.npz").is_file()]
    if missing:
        print(f"[ERROR] no twins.npz in: {', '.join(missing[:5])}{' ...' if len(missing) > 5 else ''}", file=sys.stderr)
        return 1
    folders = [r.resolve() for r in a.runs]
    if len(set(folders)) < len(folders):
        print("[ERROR] a folder is listed twice", file=sys.stderr)
        return 1
    names = gene_names(folders)
    data, settings = [], set()
    for name, r in zip(names, folders):
        try:
            z = np.load(r / "twins.npz")
            m = int(z["support"]) if "support" in z else len(z["pathways"])
            settings.add((tuple(str(x) for x in z["pathways"]), m))
            data.append((name, z["branches"], z["wlrt"].astype(float), z["twin_wlrt"].astype(float)))
        except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile) as e:
            print(f"[ERROR] {r / 'twins.npz'} could not be read ({e}); repeat this gene", file=sys.stderr)
            return 1
    if len(settings) != 1:
        print("[ERROR] the genes were analysed with different aligners or different --support", file=sys.stderr)
        return 1
    pooled = pooled_p([d[2] for d in data], [d[3] for d in data], m)
    q = np.split(bh(np.concatenate(pooled)), np.cumsum([p.size for p in pooled])[:-1])
    n = sum(d[3].shape[0] * d[3].shape[2] for d in data)
    calls = 0
    try:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        fh = open(a.out, "w", newline="")
    except OSError as e:
        print(f"[ERROR] {a.out} cannot be written ({e.strerror})", file=sys.stderr)
        return 1
    with fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "branch", "selected", "p_pooled", "q_pooled", "p_rank", "inflation_factor"])
        for (gene, branches, x, t), p, qq in zip(data, pooled, q):
            rank = twin_pvalues(x, t, m)[1]
            for k, b in enumerate(branches):
                calls += qq[k] <= a.fdr
                w.writerow([gene, b, "yes" if qq[k] <= a.fdr else "no", f"{p[k]:.4g}", f"{qq[k]:.4g}", f"{rank[k]:.4g}", f"{inflation(t, m):.4g}"])
    print(f"{len(data)} genes, {sum(p.size for p in pooled)} branches, {n} twin statistics; {calls} branches at a false discovery rate of {a.fdr:g}")
    if len(data) < FEW:
        print(f"[WARN] only {len(data)} genes. This test was evaluated on sets of 200 or more; for a few genes use the rank test of "
              "babappasnake-twins", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
