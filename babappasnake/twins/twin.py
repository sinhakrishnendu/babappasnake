"""Neutral twins: synthetic copies of a gene that carry no positive selection.

A twin keeps the gene's tree, branch lengths, codon usage, transition bias,
site-by-site constraint, branch-specific relaxation, ancestral sequence and
indel process.  The only thing removed is omega > 1.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .codon import CODONS, N, RateModel, Tree, compress, partials
from .pathways import align_codons
from .scan import ScanResult
from .simulate import gap_events


@dataclass
class TwinModel:
    """Everything needed to draw twins, estimated from one pathway."""

    aligner: str
    tree: Tree
    lengths: np.ndarray
    rm: RateModel
    omega0: float
    root_codon: np.ndarray  # (N, sites) posterior of the ancestral codon
    p_conserved: np.ndarray  # per site
    hot: np.ndarray  # per site relative indel propensity, mean 1
    relaxed: dict[int, float]  # branch -> share of conserved sites relaxed on it
    indel_rate: float
    indel_mean: float


def build_model(aligner: str, aln: dict[str, str], tree: Tree, fit: ScanResult) -> TwinModel:
    pat = compress(aln)
    rm = RateModel(fit.m0.kappa, fit.m0.pi, fit.m0.omega)
    L = fit.m0.lengths * fit.background.scale
    w0, p0 = fit.background.omega0, fit.background.p0
    d0, _, ls0, s0 = partials(tree, pat, rm, L, w0, up=False)
    d1, _, ls1, s1 = partials(tree, pat, rm, L, 1.0, up=False)
    m = np.maximum(s0, s1)
    a, b = p0 * np.exp(s0 - m), (1 - p0) * np.exp(s1 - m)
    post0 = a / (a + b)
    r0 = rm.pi[:, None] * d0[0]
    r1 = rm.pi[:, None] * d1[0]
    root = post0 * r0 / r0.sum(0) + (1 - post0) * r1 / r1.sum(0)

    names = list(aln)
    ncol = len(aln[names[0]]) // 3
    gap = np.array([[aln[n][3 * k : 3 * k + 3] == "---" for k in range(ncol)] for n in names])
    keep = np.flatnonzero(gap.mean(0) < 0.5)
    # indel propensity: smoothed density of distinct gap boundaries
    edges = np.zeros(ncol)
    seen = set()
    for row in gap:
        x = np.flatnonzero(np.diff(np.r_[False, row, False].astype(int)))
        for s, e in zip(x[::2], x[1::2]):
            if (s, e) not in seen:
                seen.add((s, e))
                edges[min(s, ncol - 1)] += 0.5
                edges[min(e - 1, ncol - 1)] += 0.5
    width = 7
    ker = np.exp(-0.5 * (np.arange(-3 * width, 3 * width + 1) / width) ** 2)
    dens = np.convolve(edges, ker / ker.sum(), mode="same")
    hot = 0.5 * dens / dens.mean() + 0.5 if dens.sum() > 0 else np.ones(ncol)

    ev, mean_len = gap_events(aln)
    T = L.sum()
    idx = pat.site_to_pattern
    return TwinModel(
        aligner, tree, L, rm, w0, root[:, idx][:, keep], post0[idx][keep], hot[keep] / hot[keep].mean(),
        dict(fit.relaxed), ev / max(T * keep.size, 1e-9), max(mean_len, 1.0),
    )


def draw_twin(model: TwinModel, rng: np.random.Generator, step: float = 0.15) -> dict[str, str]:
    tree, rm = model.tree, model.rm
    n = model.p_conserved.size
    c = np.cumsum(model.root_codon, axis=0)
    cod = np.minimum((c / c[-1] < rng.random(n)).sum(0), N - 1)
    cons = rng.random(n) < model.p_conserved
    pcons, hot = model.p_conserved.copy(), model.hot.copy()
    cache: dict[tuple[float, float], np.ndarray] = {}
    tips: dict[str, str] = {}

    def cum(t, w):
        if (t, w) not in cache:
            p = rm.p(t, w)
            cache[t, w] = np.cumsum(p / p.sum(1, keepdims=True), axis=1)
        return cache[t, w]

    def branch(state, v):
        cod, cons, pcons, hot = state
        t = float(model.lengths[v])
        ns = max(1, int(np.ceil(t / step)))
        relax = rng.random(cod.size) < model.relaxed.get(v, 0.0)
        for _ in range(ns):
            u = rng.random(cod.size)
            slow = cons & ~relax
            new = cod.copy()
            for mask, w in ((slow, model.omega0), (~slow, 1.0)):
                new[mask] = np.minimum((cum(t / ns, w)[cod[mask]] < u[mask, None]).sum(1), N - 1)
            cod = new
            for _ in range(rng.poisson(model.indel_rate * t / ns * hot.sum())):
                ln = int(min(rng.geometric(1.0 / model.indel_mean), 80))
                pos = int(rng.choice(cod.size, p=hot / hot.sum()))
                if rng.random() < 0.5:
                    if cod.size - ln < 15:
                        continue
                    sel = np.ones(cod.size, bool)
                    sel[pos : pos + ln] = False
                    cod, cons, pcons, hot, relax = cod[sel], cons[sel], pcons[sel], hot[sel], relax[sel]
                else:
                    at = pos + 1
                    pc = np.full(ln, pcons[pos])
                    cod = np.insert(cod, at, rng.choice(N, ln, p=rm.pi))
                    cons = np.insert(cons, at, rng.random(ln) < pc)
                    pcons = np.insert(pcons, at, pc)
                    hot = np.insert(hot, at, np.full(ln, hot[pos]))
                    relax = np.insert(relax, at, rng.random(ln) < model.relaxed.get(v, 0.0))
        return cod, cons, pcons, hot

    def walk(v, state):
        if v:
            state = branch(state, v)
        if not tree.children[v]:
            tips[tree.names[v]] = "".join(CODONS[i] for i in state[0])
        for ch in tree.children[v]:
            walk(ch, state)

    walk(0, (cod, cons, pcons, hot))
    return tips


def calibrate_indels(model: TwinModel, observed: dict[str, str], rng, rounds: int = 2, n: int = 4) -> TwinModel:
    """Match the gap pattern *after realignment* (indirect inference).

    Counting gaps in an alignment misjudges the true indel rate because the
    aligner merges and splits events.  Re-aligning pilot twins with the same
    aligner exposes that bias, and the rate and length are rescaled for it.
    """
    ev, mean_len = gap_events(observed)
    if ev == 0:
        model.indel_rate = 0.0
        return model
    for _ in range(rounds):
        es, ls = [], []
        for _ in range(n):
            e, l = gap_events(align_codons(draw_twin(model, rng), model.aligner))
            es.append(e)
            ls.append(l)
        model.indel_rate *= float(np.clip((ev + 0.5) / (np.mean(es) + 0.5), 0.25, 4.0))
        if np.mean(ls) > 0:
            model.indel_mean = float(np.clip(model.indel_mean * mean_len / np.mean(ls), 1.0, 60.0))
    return model
