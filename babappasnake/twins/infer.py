"""Consensus statistics over aligners and their calibration against neutral twins.

For branch b let T_(r) be the r-th largest homology-weighted likelihood-ratio
statistic over the m pathways; with r = m it is the smallest.  Twins of the gene
show how much alignment error inflates T_(r); the test divides it out.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import chi2


def majority(m: int) -> int:
    return m // 2 + 1


def order_stat(lrt: np.ndarray, r: int) -> np.ndarray:
    """r-th largest over pathways; lrt has pathways on axis -2, branches on -1."""
    return -np.sort(-lrt, axis=-2)[..., r - 1, :]


def twin_pvalues(obs: np.ndarray, twins: np.ndarray, r: int) -> tuple[np.ndarray, np.ndarray]:
    """Unadjusted and family-wise adjusted p-values for every branch.

    obs: (pathways, branches); twins: (K, pathways, branches).  This is a
    parametric bootstrap, the test that the program reports first; its smallest
    value is 1/(K + 1).  The adjusted value compares a branch with the
    largest statistic over all branches of each twin (single-step max-T).
    """
    K = twins.shape[0]
    s, t = order_stat(obs, r), order_stat(twins, r)
    eps = 1e-9
    raw = (1 + (t >= s - eps).sum(0)) / (K + 1)
    adj = (1 + (t.max(1)[:, None] >= s - eps).sum(0)) / (K + 1)
    return raw, adj


def mixture_p(x: np.ndarray) -> np.ndarray:
    """P-value of a one-parameter boundary test: half chi-square(1), half a point mass at 0."""
    x = np.asarray(x, float)
    return np.where(x > 0, 0.5 * chi2.sf(np.maximum(x, 0.0), 1), 1.0)


def inflation(twins: np.ndarray, r: int) -> float:
    """How much alignment error inflates the gene's statistic, estimated from its twins.

    twins: (K, pathways, branches).  Without error the mean of the statistic is at
    most 0.5, the mean of the mixture null.  The factor is the observed mean over
    all twins and branches divided by 0.5, and never below 1.
    """
    return max(1.0, float(order_stat(twins, r).mean()) / 0.5)


def twin_scaled_p(obs: np.ndarray, twins: np.ndarray, r: int) -> tuple[np.ndarray, np.ndarray, float]:
    """Corrected test: unadjusted and Holm-adjusted p-values, and the inflation factor."""
    lam = inflation(twins, r)
    p = mixture_p(order_stat(obs, r) / lam)
    return p, holm(p), lam


def pooled_p(obs: list[np.ndarray], twins: list[np.ndarray], r: int) -> list[np.ndarray]:
    """P-values for many genes, read from the twins of all genes together.

    Statistics of genes and twins are divided by the inflation factor of their gene.  The p-value of a branch is the
    share of all twin statistics that reach its own.  No theoretical distribution is assumed, and with thousands of
    twins the p-values are fine enough for correction over a genome.
    """
    lam = [inflation(t, r) for t in twins]
    null = np.sort(np.concatenate([(order_stat(t, r) / f).ravel() for t, f in zip(twins, lam)]))
    out = []
    for x, f in zip(obs, lam):
        s = order_stat(x, r) / f
        reach = null.size - np.searchsorted(null, s - 1e-9, "left")
        out.append(np.where(s > 0, (1 + reach) / (1 + null.size), 1.0))
    return out


def supporting_aligners(obs: np.ndarray, twins: np.ndarray, alpha: float = 0.05) -> np.ndarray:
    """Largest r for which the r-th largest statistic is still significant."""
    best = np.zeros(obs.shape[1], int)
    for r in range(1, obs.shape[0] + 1):
        best[twin_scaled_p(obs, twins, r)[1] <= alpha] = r
    return best


def partial_conjunction(p: np.ndarray, r: int) -> np.ndarray:
    """Twin-free fallback, valid while at most r-1 of the m pathways are invalid.

    p: (pathways, branches).  Returns min(1, (m - r + 1) * p_(r)), the
    Bonferroni-type partial-conjunction p-value; no independence is assumed.
    """
    m = p.shape[0]
    return np.minimum(1.0, (m - r + 1) * np.sort(p, axis=0)[r - 1])


def chi2_p(lrt: np.ndarray) -> np.ndarray:
    return chi2.sf(np.maximum(lrt, 0.0), 1)


def holm(p: np.ndarray) -> np.ndarray:
    o = np.argsort(p)
    n = p.size
    adj = np.maximum.accumulate((n - np.arange(n)) * p[o])
    out = np.empty(n)
    out[o] = np.minimum(adj, 1.0)
    return out


def bh(p: np.ndarray) -> np.ndarray:
    o = np.argsort(p)
    n = p.size
    adj = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(adj, 1.0)
    return out
