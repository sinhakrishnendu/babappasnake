"""Command line: babappasnake-twins --cds genes.fasta --tree tree.nwk --out run/"""
from __future__ import annotations

import argparse
import csv
import json
import math
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from babappasnake import __version__

from .codon import AMINO, CODON_INDEX, Tree
from .gene import DEFAULT_PATHWAYS, SUPPORT_POWER, GeneResult, analyse
from .homology import branch_weights, residue_index
from .infer import chi2_p, holm, mixture_p, order_stat
from .pathways import ALIGNERS, _read_fasta, align_codons, clean_cds, parse_pathway, register_aligner


def installed(pathways: list[str]) -> list[str]:
    return [p for p in pathways if shutil.which(shlex.split(ALIGNERS[parse_pathway(p)[0]])[0])]


def infer_tree(cds: dict[str, str], aligner: str, iqtree: str | None, seed: int = 1) -> tuple[Tree, str]:
    """Maximum-likelihood topology from one alignment; reused for the twins."""
    exe = iqtree or next((x for x in ("iqtree3", "iqtree2", "iqtree") if shutil.which(x)), None)
    if exe is None:
        raise SystemExit("No --tree given and IQ-TREE was not found.")
    aln = align_codons(cds, aligner)
    names = list(aln)
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "a.fasta"
        f.write_text("".join(f">s{i}\n{aln[n]}\n" for i, n in enumerate(names)))
        r = subprocess.run([exe, "-s", str(f), "-m", "GTR+F+G4", "-T", "1", "-seed", str(seed), "--prefix", str(Path(tmp) / "t"), "-redo"],
                           capture_output=True, text=True)
        out = Path(tmp) / "t.treefile"
        if not out.exists():
            raise SystemExit(f"IQ-TREE failed:\n{r.stdout[-800:]}{r.stderr[-800:]}")
        tree = Tree.from_newick(out.read_text())
    for v in tree.leaves:
        tree.names[v] = names[int(tree.names[v][1:])]
    for v in range(1, tree.n):
        if tree.children[v]:
            tree.names[v] = "clade(" + ",".join(sorted(tree.tips_below(v))) + ")"
    return tree, exe


def match_names(tree: Tree, wanted: list[str]) -> Tree:
    """Reconcile tip labels with FASTA names when only punctuation differs."""
    tips = [tree.names[v] for v in tree.leaves]
    twice = sorted({t for t in tips if tips.count(t) > 1})
    if twice:
        raise SystemExit(f"The tree has more than one tip called {', '.join(twice)}.")
    if set(tips) == set(wanted):
        return tree

    def canon(x):
        return re.sub(r"[^A-Za-z0-9]+", "_", x).strip("_")

    lookup = {}
    for w in wanted:
        if canon(w) in lookup:
            raise SystemExit(f"Sequence names {w!r} and {lookup[canon(w)]!r} differ only in punctuation.")
        lookup[canon(w)] = w
    missing = [t for t in tips if canon(t) not in lookup]
    if missing or len(tips) != len(wanted):
        raise SystemExit(f"Tree tips and sequences do not match. Unmatched tips: {missing or 'none'}; "
                         f"{len(tips)} tips against {len(wanted)} sequences.")
    for v in tree.leaves:
        tree.names[v] = lookup[canon(tree.names[v])]
    for v in range(1, tree.n):
        if tree.children[v]:
            tree.names[v] = "clade(" + ",".join(sorted(tree.tips_below(v))) + ")"
    return tree


def read_tree(path: Path) -> Tree:
    text = path.read_text(encoding="utf-8-sig").strip()
    if text.upper().startswith("#NEXUS") or text.count(";") > 1 or not text.startswith("("):
        raise ValueError(f"{path} must hold exactly one tree in Newick format.")
    try:
        return Tree.from_newick(text)
    except Exception as e:  # Biopython raises errors of several kinds for a damaged tree
        raise ValueError(f"{path} could not be read as a Newick tree ({e})") from None


def tool_versions(pathways: list[str]) -> dict[str, str]:
    flags = {"mafft": "--version", "muscle": "--version", "clustalo": "--version", "kalign": "--version"}
    out = {"python": platform.python_version(), "numpy": np.__version__}
    for a in dict.fromkeys(parse_pathway(p)[0] for p in pathways):
        exe = shlex.split(ALIGNERS[a])[0]
        ver = "not reported"
        if exe in flags:
            r = subprocess.run([exe, flags[exe]], capture_output=True, text=True, stdin=subprocess.DEVNULL)
            ver = (r.stdout + r.stderr).strip().splitlines()[0] if (r.stdout + r.stderr).strip() else ver
        elif exe == "prank":
            r = subprocess.run([exe, "-help"], capture_output=True, text=True, stdin=subprocess.DEVNULL)
            ver = next((x.strip() for x in (r.stdout + r.stderr).splitlines() if "prank v" in x.lower()), ver)
        out[exe] = ver
    return out


def iqtree_version(exe: str) -> str:
    r = subprocess.run([exe, "--version"], capture_output=True, text=True, stdin=subprocess.DEVNULL)
    return next((x.strip() for x in r.stdout.splitlines() if "version" in x.lower()), "not reported")


def site_table(cds, tree: Tree, res: GeneResult) -> list[dict]:
    """Candidate codons of each branch called by either test, named by the residue they encode.

    The posterior is averaged over pathways after homology weighting, and a
    residue is listed when it exceeds 0.5 in at least half of them.  Site lists
    are descriptive: the calibrated error rate applies to branches, not sites.
    """
    by_name = {tree.names[v]: v for v in range(1, tree.n)}
    rows = []
    for b, name in enumerate(res.branches):
        if min(res.adj_p[b], res.rank_p[b]) > res.alpha:
            continue
        tips = tree.tips_below(by_name[name])
        acc: dict[tuple[str, int], list[float]] = {}
        for pw, fit in zip(res.alignments, res.fits):
            order = list(pw.aln)
            br = next(x for x in fit.branches if x.name == name)
            w = branch_weights(pw.agree, pw.pairs, np.isin(order, tips), SUPPORT_POWER)
            idx = residue_index(pw.aln)
            for t in tips:
                row = idx[order.index(t)]
                for k in np.flatnonzero(row >= 0):
                    acc.setdefault((t, int(row[k])), []).append(float(br.site_posterior[k] * w[k]))
        for (t, i), v in sorted(acc.items()):
            v = v + [0.0] * (len(res.pathways) - len(v))
            if sum(x > 0.5 for x in v) * 2 >= len(res.pathways):
                cod = cds[t][3 * i : 3 * i + 3]
                rows.append(dict(branch=name, sequence=t, residue=i + 1, codon=cod,
                                 amino_acid=AMINO[CODON_INDEX[cod]] if cod in CODON_INDEX else "X",
                                 mean_posterior=f"{np.mean(v):.3f}", pathways_above_0_5=sum(x > 0.5 for x in v)))
    return rows


def write_outputs(out: Path, cds, tree: Tree, res: GeneResult, meta: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    m = len(res.pathways)
    pc = holm(chi2_p(order_stat(res.wlrt, res.r)))  # weighted consensus without twins, conservative chi-squared(1) reference
    with open(out / "branches.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["branch", "selected", "p_rank", "selected_corrected_test", "p_corrected", "p_corrected_before_holm", "p_without_twins",
                    "aligners_supporting", "n_pathways",
                    *[f"wLRT_{p}" for p in res.pathways], *[f"LRT_{p}" for p in res.pathways]])
        for b, name in enumerate(res.branches):
            w.writerow([name, "yes" if res.rank_p[b] <= res.alpha else "no", f"{res.rank_p[b]:.4g}",
                        "yes" if res.adj_p[b] <= res.alpha else "no", f"{res.adj_p[b]:.4g}", f"{res.raw_p[b]:.4g}", f"{pc[b]:.4g}",
                        int(res.supporting[b]), m, *[f"{x:.3f}" for x in res.wlrt[:, b]],
                        *[f"{x:.3f}" for x in res.lrt[:, b]]])
    rows = site_table(cds, tree, res)
    with open(out / "sites.tsv", "w", newline="", encoding="utf-8") as fh:
        cols = ["branch", "sequence", "residue", "codon", "amino_acid", "mean_posterior", "pathways_above_0_5"]
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(out / "pathways.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pathway", "codon_columns", "mean_homology_support", "twin_mean_LRT", "twin_branches_p_below_0.05"])
        for k, pw in enumerate(res.alignments):
            s = pw.support[pw.pairs.sum(1) > 0]
            w.writerow([pw.label, len(next(iter(pw.aln.values()))) // 3, f"{s.mean() if s.size else 0:.3f}",
                        f"{res.twin_mean_lrt[k]:.3f}", f"{(mixture_p(res.twin_lrt[:, k]) < 0.05).mean():.3f}"])
    np.savez_compressed(out / "twins.npz", support=res.r, lrt=res.lrt, wlrt=res.wlrt, twin_lrt=res.twin_lrt, twin_wlrt=res.twin_wlrt,
                        branches=np.array(res.branches), pathways=np.array(res.pathways))
    adir = out / "alignments"
    adir.mkdir(exist_ok=True)
    for pw in res.alignments:
        (adir / f"{pw.label.replace(':', '_')}.fasta").write_text("".join(f">{n}\n{s}\n" for n, s in pw.aln.items()))
    (out / "tree.nwk").write_text(tree.newick(res.fits[0].m0.lengths) + "\n")
    (out / "provenance.json").write_text(json.dumps(meta, indent=2))


def main(argv: list[str] | None = None) -> None:
    """Command line: ordinary input mistakes end with a message, not a traceback."""
    try:
        run(argv)
    except (ValueError, OSError, RuntimeError) as e:
        raise SystemExit(f"[ERROR] {e}") from None


def run(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(
        prog="babappasnake-twins",
        description="Branch-site tests of positive selection that allow for alignment error: codons weighted by the agreement of several aligners, "
                    "a statistic that needs the support of every aligner, and comparison with neutral twins of the gene.",
    )
    p.add_argument("--cds", required=True, help="Unaligned in-frame CDS FASTA of one orthogroup")
    p.add_argument("--tree", help="Newick topology; inferred with IQ-TREE when omitted")
    p.add_argument("--out", required=True, help="Output directory")
    p.add_argument("--pathways", default="auto",
                   help="Comma list of aligner:trimming, e.g. mafft:raw,prank:smart-gap [default: every installed aligner of "
                        + ",".join(DEFAULT_PATHWAYS) + "]")
    p.add_argument("--aligner-command", action="append", default=[], metavar="NAME=COMMAND",
                   help="Register another protein aligner; COMMAND uses {inp} and optionally {out}")
    p.add_argument("--twins", type=int, default=40, help="Neutral twins, at least 20; the rank test cannot give a p-value below 1/(twins + 1) [default: 40]")
    p.add_argument("--branches", choices=["tips", "all"], default="tips", help="Branches to test [default: tips]")
    p.add_argument("--support", type=int, default=None,
                   help="Number of pathways that must support a call [default: all of them]")
    p.add_argument("--alpha", type=float, default=0.05, help="Family-wise error rate per gene [default: 0.05]")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--jobs", type=int, default=1, help="Parallel processes")
    p.add_argument("--iqtree", default=None)
    a = p.parse_args(argv)

    extra: list[str] = []
    for spec in a.aligner_command:
        name, _, cmd = spec.partition("=")
        if not name or "{inp}" not in cmd:
            raise SystemExit("--aligner-command needs the form NAME=COMMAND, with {inp} in the command")
        register_aligner(name, cmd)
        extra.append(f"{name}:raw")
    skipped: list[str] = []
    if a.pathways == "auto":
        pathways = installed(DEFAULT_PATHWAYS)
        skipped = [x for x in DEFAULT_PATHWAYS if x not in pathways]
    else:
        pathways = [x.strip() for x in a.pathways.split(",") if x.strip()]
    pathways += [x for x in extra if parse_pathway(x)[0] not in {parse_pathway(y)[0] for y in pathways}]
    pathways = [":".join(parse_pathway(x)) for x in pathways]
    if len(set(pathways)) < len(pathways):
        raise SystemExit("A pathway is listed twice in --pathways.")
    absent = [x for x in pathways if x not in installed(pathways)]
    if absent:
        raise SystemExit(f"Aligner not found on this computer: {', '.join(absent)}")
    if len({parse_pathway(x)[0] for x in pathways}) < 2:
        raise SystemExit("At least two different aligners are needed to judge homology support.")
    if a.support is not None and not 1 <= a.support <= len(pathways):
        raise SystemExit("--support must lie between 1 and the number of pathways")
    if skipped:
        print(f"[WARN] Not installed, skipped: {', '.join(skipped)}. The published error rates are for all five default aligners.", file=sys.stderr)
    if not 0 < a.alpha < 1:
        raise SystemExit("--alpha must lie between 0 and 1, for example 0.05.")
    need = max(20, math.ceil(1 / a.alpha - 1 - 1e-9))
    if a.twins < need:
        raise SystemExit(f"Use at least {need} twins. The smallest p-value of the rank test is 1/(twins + 1).")

    Path(a.out).mkdir(parents=True, exist_ok=True)  # an unusable folder must stop the run before the computation
    cds = clean_cds(_read_fasta(Path(a.cds)))
    print(f"[INFO] {len(cds)} sequences read from {a.cds}", file=sys.stderr)
    if min(map(len, cds.values())) < 150:
        print("[WARN] The shortest sequence has fewer than 50 codons; the test has little power and may be unreliable.", file=sys.stderr)
    if len(cds) < 4:
        raise SystemExit("At least four sequences are needed.")
    if a.tree:
        tree, source = read_tree(Path(a.tree)), "user"
    else:
        tree, source = infer_tree(cds, parse_pathway(pathways[0])[0], a.iqtree, a.seed)
    tree = match_names(tree, list(cds))
    t0 = time.time()

    def progress(k):
        if k % max(1, a.twins // 10) == 0 or k == a.twins:
            print(f"[INFO] {k}/{a.twins} twins analysed after {time.time() - t0:.0f} s", file=sys.stderr, flush=True)

    res = analyse(cds, tree, pathways, a.twins, a.branches == "tips", a.seed, a.jobs, a.support, a.alpha, progress)
    meta = dict(
        software="babappasnake", version=__version__, finished=datetime.now(timezone.utc).isoformat(),
        command=shlex.join(sys.argv), pathways=pathways, default_pathways_not_installed=skipped, twins=a.twins, twins_failed=res.failed_twins, seed=a.seed,
        alpha=a.alpha, support_required=res.r, support_power=SUPPORT_POWER, inflation_factor=round(res.factor, 4), genetic_code="standard (NCBI 1)", tree_source=source,
        seconds=round(time.time() - t0, 1), tools=tool_versions(pathways) | ({} if a.tree else {"iqtree": iqtree_version(source)}),
        aligner_commands={x: ALIGNERS[x] for x in dict.fromkeys(parse_pathway(y)[0] for y in pathways)},
        twin_models=[dict(aligner=m.aligner, kappa=round(m.rm.kappa, 4), omega0=round(m.omega0, 4),
                          tree_length=round(float(m.lengths.sum()), 4), indel_rate=round(float(m.indel_rate), 5),
                          indel_mean_codons=round(float(m.indel_mean), 3)) for m in res.models],
    )
    write_outputs(Path(a.out), cds, tree, res, meta)
    def called(p):
        return "; ".join(f"{n} (adjusted p = {q:.2g})" for n, q in zip(res.branches, p) if q <= a.alpha) or "none"

    print(f"{len(res.branches)} branches tested; alignment error inflates this gene's statistic {res.factor:.2f}-fold "
          f"({len(res.twin_lrt)} neutral twins)")
    rates = (mixture_p(res.twin_lrt) < 0.05).mean((0, 2))
    print("Without positive selection, the ordinary test would give p < 0.05 on this share of the branches (measured on the twins): "
          + ", ".join(f"{x.label.removesuffix(':raw')} {r:.0%}" for x, r in zip(res.alignments, rates)) + f"; mean {rates.mean():.0%}")
    print("Selected (rank test against the twins): " + called(res.rank_p))
    print("Selected by the corrected test (for comparison): " + called(res.adj_p))


if __name__ == "__main__":
    main()
