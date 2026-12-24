"""Simulate coding sequences with substitutions and indels along a tree.

This is the generator of neutral twins.  It evolves codons under a fitted
no-positive-selection model and applies an indel process; the output is
*unaligned*, because the whole point is that the twins must be re-aligned.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .codon import CODONS, N, RateModel, Tree


@dataclass
class IndelModel:
    rate: float = 0.0  # events per codon per unit branch length (ins + del)
    mean_length: float = 3.0  # geometric mean length in codons
    max_length: int = 60
    zipf: float | None = None  # if set, truncated power law instead of geometric
    hot_fraction: float = 0.0  # benchmark only: share of sequence that is indel-prone
    hot_factor: float = 1.0

    def draw(self, rng: np.random.Generator, n: int) -> np.ndarray:
        if self.zipf:
            k = np.arange(1, self.max_length + 1)
            p = k ** -float(self.zipf)
            return rng.choice(k, size=n, p=p / p.sum())
        return np.minimum(rng.geometric(1.0 / max(self.mean_length, 1.0), size=n), self.max_length)


@dataclass
class SiteClasses:
    """Background omega per class, and foreground omega for the marked branch."""

    prob: np.ndarray
    background: np.ndarray
    foreground: np.ndarray


def evolve(
    tree: Tree,
    lengths: np.ndarray,
    rm: RateModel,
    classes: SiteClasses,
    n_codons: int,
    indel: IndelModel,
    rng: np.random.Generator,
    foreground: int | None = None,
    step: float = 0.15,
    with_truth: bool = False,
):
    """Return {tip: CDS}; with_truth also returns the true codon alignment."""
    K = classes.prob.size
    keycount = [0]

    def fresh(n):
        cod = rng.choice(N, size=n, p=rm.pi / rm.pi.sum())
        cls = rng.choice(K, size=n, p=classes.prob)
        ids = np.arange(keycount[0], keycount[0] + n)
        keycount[0] += n
        return cod, cls, ids

    order: list[int] = []  # global column order for the true alignment
    cod, cls, ids = fresh(n_codons)
    # contiguous indel-prone segment (benchmark misspecification only)
    hot = np.zeros(n_codons, bool)
    if indel.hot_fraction > 0:
        w = max(1, int(indel.hot_fraction * n_codons))
        s = int(rng.integers(0, n_codons - w + 1))
        hot[s : s + w] = True
    order = list(ids)
    tips: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    cache: dict[tuple[float, float], np.ndarray] = {}

    def cum(t, w):
        key = (round(t, 9), w)
        if key not in cache:
            p = rm.p(t, w)
            cache[key] = np.cumsum(p / p.sum(1, keepdims=True), axis=1)
        return cache[key]

    def branch(cod, cls, ids, hot, v):
        nonlocal order
        t = float(lengths[v])
        ns = max(1, int(np.ceil(t / step))) if indel.rate > 0 else 1
        om = classes.foreground if v == foreground else classes.background
        for _ in range(ns):
            dt = t / ns
            if cod.size:
                u = rng.random(cod.size)
                new = cod.copy()
                for k in np.unique(cls):
                    m = cls == k
                    c = cum(dt, float(om[k]))
                    new[m] = np.minimum((c[cod[m]] < u[m, None]).sum(1), N - 1)
                cod = new
            if indel.rate <= 0:
                continue
            rates = np.where(hot, indel.hot_factor, 1.0) * indel.rate * dt
            nev = rng.poisson(rates.sum()) if cod.size else 0
            for ln in indel.draw(rng, nev):
                if cod.size < 10:
                    break
                r = np.where(hot, indel.hot_factor, 1.0)
                pos = int(rng.choice(cod.size, p=r / r.sum()))
                if rng.random() < 0.5:  # deletion
                    if cod.size - ln < 10:
                        continue
                    keep = np.ones(cod.size, bool)
                    keep[pos : pos + ln] = False
                    cod, cls, ids, hot = cod[keep], cls[keep], ids[keep], hot[keep]
                else:
                    c2, k2, i2 = fresh(int(ln))
                    if with_truth:
                        at = order.index(int(ids[pos])) + 1
                        order[at:at] = [int(x) for x in i2]
                    cod = np.insert(cod, pos + 1, c2)
                    cls = np.insert(cls, pos + 1, k2)
                    ids = np.insert(ids, pos + 1, i2)
                    hot = np.insert(hot, pos + 1, np.full(int(ln), hot[pos]))
        return cod, cls, ids, hot

    truth: dict[str, dict[int, int]] = {}
    site_class: dict[int, int] = {}

    def walk(v, state):
        if v:
            state = branch(*state, v)
        if not tree.children[v]:
            tips[tree.names[v]] = "".join(CODONS[i] for i in state[0])
            if with_truth:
                truth[tree.names[v]] = dict(zip(state[2].tolist(), state[0].tolist()))
                site_class.update(zip(state[2].tolist(), state[1].tolist()))
            return
        for c in tree.children[v]:
            walk(c, state)

    walk(0, (cod, cls, ids, hot))
    if not with_truth:
        return tips
    cols = [k for k in order if any(k in truth[n] for n in truth)]
    aln = {n: "".join(CODONS[truth[n][k]] if k in truth[n] else "---" for k in cols) for n in truth}
    return tips, aln, np.array([site_class[k] for k in cols])


def gap_events(aln: dict[str, str]) -> tuple[int, float]:
    """Number of distinct gap intervals and their mean length in codons.

    Identical intervals shared by several sequences count once (one event).
    """
    seen: set[tuple[int, int]] = set()
    for s in aln.values():
        start = None
        L = len(s) // 3
        for k in range(L + 1):
            g = k < L and s[3 * k : 3 * k + 3] == "---"
            if g and start is None:
                start = k
            elif not g and start is not None:
                seen.add((start, k))
                start = None
    if not seen:
        return 0, 0.0
    return len(seen), float(np.mean([b - a for a, b in seen]))
