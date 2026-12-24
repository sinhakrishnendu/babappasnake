"""Codon substitution model and tree likelihood used by the all-branch scan.

The rate matrix is the Goldman-Yang form used by codeml with F3x4 frequencies:
q_ij = pi_j * kappa^[transition] * omega^[nonsynonymous] for single-nucleotide
changes.  Time is measured so that the synonymous rate is the same for every
omega class, which is what the branch-site model assumes.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from Bio.Data import CodonTable
from scipy.optimize import minimize

NUC = "TCAG"
_TABLE = CodonTable.unambiguous_dna_by_id[1]
CODONS = [a + b + c for a in NUC for b in NUC for c in NUC if a + b + c not in _TABLE.stop_codons]
CODON_INDEX = {c: i for i, c in enumerate(CODONS)}
AMINO = [_TABLE.forward_table[c] for c in CODONS]
N = len(CODONS)
_PURINE = set("AG")


def _masks() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    single = np.zeros((N, N), bool)
    ts = np.zeros((N, N), bool)
    nonsyn = np.zeros((N, N), bool)
    for i, a in enumerate(CODONS):
        for j, b in enumerate(CODONS):
            diff = [(x, y) for x, y in zip(a, b) if x != y]
            if len(diff) != 1:
                continue
            single[i, j] = True
            x, y = diff[0]
            ts[i, j] = (x in _PURINE) == (y in _PURINE)
            nonsyn[i, j] = AMINO[i] != AMINO[j]
    return single, ts, nonsyn


SINGLE, TS, NONSYN = _masks()


def f3x4(seqs: list[str]) -> np.ndarray:
    counts = np.ones((3, 4)) * 1e-3
    for s in seqs:
        for k in range(0, len(s) - 2, 3):
            cod = s[k : k + 3]
            if cod in CODON_INDEX:
                for p in range(3):
                    counts[p, NUC.index(cod[p])] += 1
    counts /= counts.sum(1, keepdims=True)
    pi = np.array([np.prod([counts[p, NUC.index(c[p])] for p in range(3)]) for c in CODONS])
    pi = np.maximum(pi, 1e-6)
    return pi / pi.sum()


class RateModel:
    """Eigen-systems for Q(omega) at fixed kappa and codon frequencies."""

    def __init__(self, kappa: float, pi: np.ndarray, ref_omega: float):
        self.kappa, self.pi = kappa, pi
        self.sq = np.sqrt(pi)
        base = SINGLE * np.where(TS, kappa, 1.0)
        self._syn = base * ~NONSYN
        self._non = base * NONSYN
        self.scale = 1.0
        q = self._q(ref_omega)
        self.scale = 1.0 / -(pi * np.diag(q)).sum()
        self._cache: dict[float, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    def _q(self, omega: float) -> np.ndarray:
        q = (self._syn + omega * self._non) * self.pi[None, :] * self.scale
        np.fill_diagonal(q, 0.0)
        np.fill_diagonal(q, -q.sum(1))
        return q

    def eig(self, omega: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        key = float(omega)
        if key not in self._cache:
            q = self._q(omega)
            s = self.sq[:, None] * q / self.sq[None, :]
            w, v = np.linalg.eigh((s + s.T) / 2)
            self._cache[key] = (w, v / self.sq[:, None], v.T * self.sq[None, :])
        return self._cache[key]

    def p(self, t: float, omega: float) -> np.ndarray:
        w, left, right = self.eig(omega)
        return np.maximum((left * np.exp(w * t)) @ right, 0.0)

    def dp(self, t: float, omega: float) -> np.ndarray:
        w, left, right = self.eig(omega)
        return (left * (w * np.exp(w * t))) @ right


def quoted(name: str) -> str:
    """A tip label as Newick needs it: in single quotes when it holds a character with a meaning of its own."""
    return "'" + name.replace("'", "''") + "'" if set(name) & set("()[]{},:;'\" ") else name


@dataclass
class Tree:
    """Unrooted tree stored with an arbitrary (multifurcating) root at node 0."""

    parent: list[int]
    names: list[str]
    children: list[list[int]] = field(default_factory=list)
    lengths: np.ndarray | None = None

    def __post_init__(self) -> None:
        self.children = [[] for _ in self.parent]
        for i, p in enumerate(self.parent):
            if p >= 0:
                self.children[p].append(i)
        self.post = []
        stack = [(0, False)]
        while stack:
            v, seen = stack.pop()
            if seen:
                self.post.append(v)
            else:
                stack.append((v, True))
                stack.extend((c, False) for c in self.children[v])
        self.n = len(self.parent)
        self.leaves = [i for i in range(self.n) if not self.children[i]]

    @classmethod
    def from_newick(cls, text: str) -> "Tree":
        from io import StringIO

        from Bio import Phylo

        t = Phylo.read(StringIO(text), "newick")
        # A bifurcating root splits one branch in two; merge it so that every
        # branch is a single testable branch.
        root = t.root
        while len(root.clades) == 2:
            a, b = root.clades
            if a.is_terminal() and b.is_terminal():
                break
            keep, other = (a, b) if not a.is_terminal() else (b, a)
            other.branch_length = (other.branch_length or 0) + (keep.branch_length or 0)
            root.clades = list(keep.clades) + [other]
        parent, names, lens = [], [], []

        def walk(c, p):
            i = len(parent)
            parent.append(p)
            names.append(c.name if c.is_terminal() else "")
            lens.append(float(c.branch_length or 0.1) if p >= 0 else 0.0)
            for d in c.clades:
                walk(d, i)

        walk(root, -1)
        tree = cls(parent, names)
        for i in range(tree.n):
            if tree.children[i] and i:
                tree.names[i] = "clade(" + ",".join(sorted(tree.tips_below(i))) + ")"
        tree.lengths = np.array(lens)
        return tree

    def tips_below(self, v: int) -> list[str]:
        if not self.children[v]:
            return [self.names[v]]
        return [x for c in self.children[v] for x in self.tips_below(c)]

    def newick(self, lengths: np.ndarray | None = None, label: int | None = None) -> str:
        L = self.lengths if lengths is None else lengths

        def rec(v):
            s = "(" + ",".join(rec(c) for c in self.children[v]) + ")" if self.children[v] else quoted(self.names[v])
            if v == 0:
                return s
            return f"{s}{' #1' if v == label else ''}:{L[v]:.6f}"

        return rec(0) + ";"


@dataclass
class Patterns:
    tips: dict[str, np.ndarray]  # name -> codon index per pattern (-1 missing)
    weight: np.ndarray
    site_to_pattern: np.ndarray


def compress(aln: dict[str, str]) -> Patterns:
    names = list(aln)
    L = len(aln[names[0]]) // 3
    mat = np.array([[CODON_INDEX.get(aln[n][3 * k : 3 * k + 3], -1) for k in range(L)] for n in names])
    uniq, inv, cnt = np.unique(mat, axis=1, return_inverse=True, return_counts=True)
    return Patterns({n: uniq[i] for i, n in enumerate(names)}, cnt.astype(float), np.ravel(inv))


def tip_partials(idx: np.ndarray) -> np.ndarray:
    d = np.zeros((N, idx.size))
    miss = idx < 0
    d[idx[~miss], np.flatnonzero(~miss)] = 1.0
    d[:, miss] = 1.0
    return d


def partials(tree: Tree, pat: Patterns, rm: RateModel, lengths: np.ndarray, omega: float, up: bool = True):
    """Down (subtree) and up (rest of the tree) conditional likelihoods.

    Returns down, upv, log-scaler per pattern.  For branch v,
    L = sum_i upv[v][i] * sum_j P_ij down[v][j] * exp(logscale).
    """
    down: list[np.ndarray | None] = [None] * tree.n
    msg: list[np.ndarray | None] = [None] * tree.n
    ls = np.zeros(pat.weight.size)
    for v in tree.post:
        if not tree.children[v]:
            down[v] = tip_partials(pat.tips[tree.names[v]])
        else:
            d = np.ones((N, pat.weight.size))
            for c in tree.children[v]:
                d *= msg[c]
            m = d.max(0)
            down[v] = d / m
            ls += np.log(m)
        if v:
            P = rm.p(lengths[v], omega)
            if tree.children[v]:
                msg[v] = P @ down[v]
            else:  # a tip selects columns of P; missing data gives row sums
                idx = pat.tips[tree.names[v]]
                m = P[:, idx]
                m[:, idx < 0] = P.sum(1)[:, None]
                msg[v] = m
    site = rm.pi @ down[0]
    if not up:
        return down, None, ls, np.log(site) + ls
    # up partials are normalised so that sum_i up[v][i] * msg[v][i] equals the
    # pattern likelihood divided by exp(ls)
    upv: list[np.ndarray | None] = [None] * tree.n
    lik = site
    for v in reversed(tree.post):
        above = rm.pi[:, None] if v == 0 else None
        if v:
            above = rm.p(lengths[v], omega).T @ upv[v]
        kids = tree.children[v]
        if not kids:
            continue
        for c in kids:
            prod = above * np.ones((1, pat.weight.size))
            for o in kids:
                if o != c:
                    prod = prod * msg[o]
            tot = (prod * msg[c]).sum(0)
            upv[c] = prod * (lik / tot)
    return down, upv, ls, np.log(site) + ls


@dataclass
class M0Fit:
    lengths: np.ndarray
    kappa: float
    omega: float
    pi: np.ndarray
    lnl: float


def fit_m0(tree: Tree, pat: Patterns, pi: np.ndarray, maxiter: int = 60, start: M0Fit | None = None) -> M0Fit:
    idx = np.arange(1, tree.n)

    def lnl_only(lengths, kappa, omega):
        rm = RateModel(kappa, pi, omega)
        return float(pat.weight @ partials(tree, pat, rm, lengths, omega, up=False)[3])

    def fun(x):
        L = np.zeros(tree.n)
        L[idx] = np.exp(x[:-2])
        k, w = np.exp(x[-2:])
        rm = RateModel(k, pi, w)
        down, upv, _, site = partials(tree, pat, rm, L, w)
        f = float(pat.weight @ site)
        g = np.empty_like(x)
        for a, v in enumerate(idx):
            m = rm.p(L[v], w) @ down[v]
            num = (upv[v] * (rm.dp(L[v], w) @ down[v])).sum(0)
            g[a] = (pat.weight * num / (upv[v] * m).sum(0)).sum() * L[v]
        h = 1e-4
        g[-2] = (lnl_only(L, k * np.exp(h), w) - f) / h
        g[-1] = (lnl_only(L, k, w * np.exp(h)) - f) / h
        return -f, -g

    if start is None:
        x0 = np.log(np.r_[np.clip(tree.lengths[idx], 0.02, 3.0), 2.0, 0.3])
    else:
        x0 = np.log(np.r_[np.clip(start.lengths[idx], 1e-3, 5.0), start.kappa, start.omega])
    bounds = [(np.log(1e-5), np.log(20))] * idx.size + [(np.log(0.1), np.log(50)), (np.log(1e-3), np.log(10))]
    r = minimize(fun, x0, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": maxiter, "ftol": 1e-7})
    L = np.zeros(tree.n)
    L[idx] = np.exp(r.x[:-2])
    k, w = np.exp(r.x[-2:])
    return M0Fit(L, float(k), float(w), pi, -float(r.fun))
