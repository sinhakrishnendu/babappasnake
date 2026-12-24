"""Analyse one gene: observed pathways, neutral twins, calibrated calls."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field

import numpy as np

from .codon import Tree
from .homology import branch_weights
from .infer import supporting_aligners, twin_pvalues, twin_scaled_p
from .pathways import PathwayAlignment, run_pathways
from .scan import ScanResult, scan
from .twin import TwinModel, build_model, calibrate_indels, draw_twin

DEFAULT_PATHWAYS = ["mafft:raw", "muscle:raw", "prank:raw", "clustalo:raw", "kalign:raw"]
SUPPORT_POWER = 4.0  # fixed on pilot simulations, see benchmark/README.md


@dataclass
class GeneResult:
    branches: list[str]
    pathways: list[str]
    lrt: np.ndarray  # (pathways, branches) ordinary LRT
    wlrt: np.ndarray  # (pathways, branches) homology-weighted LRT
    twin_lrt: np.ndarray  # (K, pathways, branches)
    twin_wlrt: np.ndarray
    fits: list[ScanResult]
    alignments: list[PathwayAlignment]
    models: list[TwinModel]
    failed_twins: int = 0
    r: int = 0
    alpha: float = 0.05
    raw_p: np.ndarray = field(default_factory=lambda: np.empty(0))
    adj_p: np.ndarray = field(default_factory=lambda: np.empty(0))
    supporting: np.ndarray = field(default_factory=lambda: np.empty(0))
    factor: float = 1.0  # inflation factor of the gene
    rank_p: np.ndarray = field(default_factory=lambda: np.empty(0))  # rank test against the twins, corrected for all branches

    def call(self, r: int | None = None, alpha: float = 0.05) -> "GeneResult":
        """Both tests; by default every pathway must support the branch (r = m)."""
        self.r, self.alpha = r or len(self.pathways), alpha
        self.raw_p, self.adj_p, self.factor = twin_scaled_p(self.wlrt, self.twin_wlrt, self.r)
        self.rank_p = twin_pvalues(self.wlrt, self.twin_wlrt, self.r)[1]
        self.supporting = supporting_aligners(self.wlrt, self.twin_wlrt, alpha)
        return self

    @property
    def twin_mean_lrt(self) -> np.ndarray:
        """Mean ordinary LRT of the twins per pathway; 0.5 is the textbook null.

        This is the gene's own alignment-error burden: what each aligner does to
        a copy of this gene that has no positive selection.
        """
        return self.twin_lrt.mean((0, 2))


def analyse_alignments(cds, tree: Tree, pathways, tips_only, starts=None, posterior=False):
    alns = run_pathways(cds, pathways)
    todo = tree.leaves if tips_only else range(1, tree.n)
    fits = []
    for k, pw in enumerate(alns):
        order = np.array(list(pw.aln))
        w = {v: branch_weights(pw.agree, pw.pairs, np.isin(order, tree.tips_below(v)), SUPPORT_POWER) for v in todo}
        fits.append(scan(pw.aln, tree, tips_only=tips_only, posterior=posterior,
                         start=starts[k] if starts else None, weights=w))
    stat = np.array([[[b.lrt for b in f.branches] for f in fits], [[b.wlrt for b in f.branches] for f in fits]])
    return [b.name for b in fits[0].branches], stat, fits, alns


def _twin_job(args):
    model, tree, pathways, tips_only, seed, starts = args
    rng = np.random.default_rng(seed)
    try:
        return analyse_alignments(draw_twin(model, rng), tree, pathways, tips_only, starts)[1]
    except (RuntimeError, ValueError, FloatingPointError):
        return None


def _collect(results, progress):
    out = []
    for x in results:
        out.append(x)
        if progress:
            progress(len(out))
    return out


def analyse(
    cds: dict[str, str],
    tree: Tree,
    pathways: list[str] | None = None,
    n_twins: int = 40,
    tips_only: bool = True,
    seed: int = 1,
    jobs: int = 1,
    r: int | None = None,
    alpha: float = 0.05,
    progress=None,
) -> GeneResult:
    pathways = list(pathways or DEFAULT_PATHWAYS)
    if set(cds) != {tree.names[v] for v in tree.leaves}:
        raise ValueError("sequence names and tree tip names differ")
    names, stat, fits, alns = analyse_alignments(cds, tree, pathways, tips_only, posterior=True)
    cal_seed, *twin_seeds = np.random.SeedSequence(seed).spawn(n_twins + 1)
    rng = np.random.default_rng(cal_seed)
    # One twin model per aligner, used in rotation, so that no single alignment
    # defines the null and parameter uncertainty reaches the twins.  Trimmed
    # alignments are not used here because they no longer show the real gaps.
    models, seen = [], set()
    for pw, fit in zip(alns, fits):
        if pw.aligner in seen or (not pw.label.endswith("raw") and any(q.aligner == pw.aligner and q.label.endswith("raw") for q in alns)):
            continue
        seen.add(pw.aligner)
        models.append(calibrate_indels(build_model(pw.aligner, pw.aln, tree, fit), pw.aln, rng))
    starts = [f.m0 for f in fits]
    work = [(models[k % len(models)], tree, pathways, tips_only, s, starts) for k, s in enumerate(twin_seeds)]
    if jobs > 1:
        with ProcessPoolExecutor(jobs) as ex:
            got = _collect(ex.map(_twin_job, work, chunksize=1), progress)
    else:
        got = _collect(map(_twin_job, work), progress)
    ok = [g for g in got if g is not None]
    if len(ok) < max(1, 0.9 * n_twins):
        raise RuntimeError(f"{n_twins - len(ok)} of {n_twins} neutral twins failed; calibration would be unreliable")
    tw = np.array(ok)
    return GeneResult(names, pathways, stat[0], stat[1], tw[:, 0], tw[:, 1], fits, alns, models, n_twins - len(ok)).call(r, alpha)
