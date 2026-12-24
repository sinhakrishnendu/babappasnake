"""All-branch scan for the branch-site test (model A against its null).

For every branch the likelihood factorises into the part of the tree on either
side of that branch.  Both parts depend only on the background omega, so one
up-down pass per background class serves every branch, and the foreground
omega and foreground length only touch a single matrix product.  The remaining
mixture weights are found by EM on a grid that contains omega2 = 1, so the
likelihood-ratio statistic can never be negative and has no restart problem.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar

from .codon import M0Fit, Patterns, RateModel, Tree, compress, f3x4, fit_m0, partials

OMEGA2_GRID = np.array([1.0, 1.5, 2.5, 4.0, 7.0, 12.0, 25.0, 60.0, 200.0])
LENGTH_GRID = np.array([0.35, 0.5, 0.7, 0.85, 1.0, 1.2, 1.5])


@dataclass
class Background:
    omega0: float
    p0: float  # proportion of the conserved class among background classes
    scale: float
    lnl: float


def fit_background(tree: Tree, pat: Patterns, m0: M0Fit, rm: RateModel) -> Background:
    """M1a (nearly neutral) mixture on the M0 branch lengths times one scale."""
    W = float(pat.weight.sum())

    def weights(f0, f1):
        m = np.maximum(f0, f1)
        a, b = np.exp(f0 - m), np.exp(f1 - m)
        p = 0.7
        for _ in range(60):
            r = p * a / (p * a + (1 - p) * b)
            q = min(max(float(pat.weight @ r) / W, 1e-4), 1 - 1e-4)
            if abs(q - p) < 1e-6:
                p = q
                break
            p = q
        return p, float(pat.weight @ (np.log(p * a + (1 - p) * b) + m))

    def at_scale(s):
        f1 = partials(tree, pat, rm, m0.lengths * s, 1.0, up=False)[3]

        def neg(lw):
            f0 = partials(tree, pat, rm, m0.lengths * s, float(np.exp(lw)), up=False)[3]
            return -weights(f0, f1)[1]

        r = minimize_scalar(neg, bounds=(np.log(1e-3), np.log(0.95)), method="bounded", options={"xatol": 0.05})
        w0 = float(np.exp(r.x))
        f0 = partials(tree, pat, rm, m0.lengths * s, w0, up=False)[3]
        p, l = weights(f0, f1)
        return Background(w0, p, s, l)

    # coordinate search: omega0 at scale 1, then the scale, then omega0 again
    best = at_scale(1.0)
    for s in (0.8, 0.9, 1.1, 1.25):
        f0 = partials(tree, pat, rm, m0.lengths * s, best.omega0, up=False)[3]
        f1 = partials(tree, pat, rm, m0.lengths * s, 1.0, up=False)[3]
        p, l = weights(f0, f1)
        if l > best.lnl:
            best = Background(best.omega0, p, s, l)
    return at_scale(best.scale) if best.scale != 1.0 else best


def _em_steps(F, w, u, v, iters):
    """EM for u, v in L = v[(1-u)f0 + u f2a] + (1-v)[(1-u)f1 + u f2b]."""
    W = w.sum()
    for k in range(iters):
        a0, a2 = (1 - u) * v * F[0], u * v * F[2]
        a1, a3 = (1 - u) * (1 - v) * F[1], u * (1 - v) * F[3]
        r = w / (a0 + a1 + a2 + a3)
        nu = ((a2 + a3) * r).sum(1, keepdims=True) / W
        nv = ((a0 + a2) * r).sum(1, keepdims=True) / W
        if k > 3 and k % 3 == 0:  # cheap over-relaxation; the clip keeps the bounds
            nu, nv = nu + 1.5 * (nu - u), nv + 1.5 * (nv - v)
        u, v = np.clip(nu, 1e-9, 0.9999), np.clip(nv, 1e-6, 1 - 1e-6)
    tot = (1 - u) * (v * F[0] + (1 - v) * F[1]) + u * (v * F[2] + (1 - v) * F[3])
    return (w * np.log(tot)).sum(1), u, v


def _newton(F, w, u, v, iters: int = 25):
    """Projected Newton ascent in (u, v), vectorised over cells.

    The mixture is bilinear in u and v, so the derivatives are exact and cheap.
    EM alone needs hundreds of steps when u is close to zero.
    """
    a, b, c = F[1], F[3] - F[1], F[0] - F[1]
    d = F[2] - F[3] - c
    lo, hi = 1e-9, 1 - 1e-6

    def value(x, y):
        return (w * np.log(np.maximum(a + b * x + c * y + d * x * y, 1e-300))).sum(1, keepdims=True)

    best = value(u, v)
    for _ in range(iters):
        L = a + b * u + c * v + d * u * v
        lu, lv = (b + d * v) / L, (c + d * u) / L
        gu, gv = (w * lu).sum(1, keepdims=True), (w * lv).sum(1, keepdims=True)
        huu = -(w * lu * lu).sum(1, keepdims=True) - 1e-9
        hvv = -(w * lv * lv).sum(1, keepdims=True) - 1e-9
        huv = (w * (d / L - lu * lv)).sum(1, keepdims=True)
        # drop a coordinate that sits on its bound and wants to leave
        fu = ~(((u <= lo) & (gu < 0)) | ((u >= hi) & (gu > 0)))
        fv = ~(((v <= lo) & (gv < 0)) | ((v >= hi) & (gv > 0)))
        det = huu * hvv - huv**2
        joint = fu & fv & (det > 1e-12)
        du = np.where(joint, -(hvv * gu - huv * gv) / np.where(joint, det, 1.0), np.where(fu, -gu / huu, 0.0))
        dv = np.where(joint, -(huu * gv - huv * gu) / np.where(joint, det, 1.0), np.where(fv, -gv / hvv, 0.0))
        step, moved = np.ones_like(u), np.zeros_like(u)
        for _ in range(12):  # halve the step until the likelihood does not fall
            nu, nv = np.clip(u + step * du, lo, hi), np.clip(v + step * dv, lo, hi)
            new = value(nu, nv)
            ok = (new >= best) & (moved == 0)
            u, v = np.where(ok, nu, u), np.where(ok, nv, v)
            gain = np.where(ok, new - best, 0.0)
            best = np.where(ok, new, best)
            moved = np.where(ok, 1.0, moved)
            if moved.all():
                break
            step = np.where(moved == 0, step / 2, step)
        if gain.max() < 1e-7 and moved.all():
            break
    return best[:, 0], u, v


def _em(F: np.ndarray, w: np.ndarray, n_length: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Best mixture in every grid cell; F is (4, cells, patterns), classes 0, 1, 2a, 2b.

    All cells get a short run, then only the leading null cells (omega2 = 1) and
    the leading alternative cells are run to convergence.
    """
    G = F.shape[1]
    ll, u, v = _em_steps(F, w, np.full((G, 1), 0.08), np.full((G, 1), 0.7), 10)
    null = np.arange(0, G, G // n_length)
    alt = np.setdiff1d(np.arange(G), null)
    top = np.r_[null[np.argsort(-ll[null])[:3]], alt[np.argsort(-ll[alt])[:6]]]
    sub = F[:, top]
    _, us, vs = _em_steps(sub, w, u[top], v[top], 15)
    ll[top], u[top], v[top] = _newton(sub, w, us, vs)
    return ll, u[:, 0], v[:, 0]


@dataclass
class BranchResult:
    name: str
    lrt: float  # ordinary branch-site LRT, comparable with codeml
    wlrt: float  # homology-weighted LRT, used for calibrated calls
    omega2: float
    p2: float
    length: float
    is_tip: bool
    site_posterior: np.ndarray | None = None


@dataclass
class ScanResult:
    branches: list[BranchResult]
    m0: M0Fit
    background: Background
    tree: Tree
    relaxed: dict[int, float]  # null-model share of sites with omega = 1 on the branch only

    def lrt(self) -> dict[str, float]:
        return {b.name: b.lrt for b in self.branches}

    def wlrt(self) -> dict[str, float]:
        return {b.name: b.wlrt for b in self.branches}


def scan(
    aln: dict[str, str],
    tree: Tree,
    tips_only: bool = True,
    posterior: bool = False,
    pi: np.ndarray | None = None,
    start: M0Fit | None = None,
    weights: dict[int, np.ndarray] | None = None,
) -> ScanResult:
    pat = compress(aln)
    pi = f3x4(list(aln.values())) if pi is None else pi
    m0 = fit_m0(tree, pat, pi, start=start)
    rm = RateModel(m0.kappa, pi, m0.omega)
    bg = fit_background(tree, pat, m0, rm)
    L = m0.lengths * bg.scale
    d0, u0, ls0, _ = partials(tree, pat, rm, L, bg.omega0)
    d1, u1, ls1, _ = partials(tree, pat, rm, L, 1.0)
    ref = np.maximum(ls0, ls1)
    e0, e1 = np.exp(ls0 - ref), np.exp(ls1 - ref)
    out: list[BranchResult] = []
    relaxed: dict[int, float] = {}
    todo = tree.leaves if tips_only else range(1, tree.n)
    for v in todo:
        # P(t) = left exp(w t) right, so the tree-sided products are formed once
        # per omega and every foreground length costs only an elementwise sum.
        ts = np.maximum(L[v] * LENGTH_GRID, 1e-5)

        def profile(up, down, om, e):
            lam, left, right = rm.eig(float(om))
            return np.maximum(np.exp(np.outer(ts, lam)) @ ((up.T @ left).T * (right @ down)), 0.0) * e

        f0, f1 = profile(u0[v], d0[v], bg.omega0, e0), profile(u1[v], d1[v], 1.0, e1)
        F = np.empty((4, LENGTH_GRID.size, OMEGA2_GRID.size, pat.weight.size))
        F[0], F[1] = f0[:, None], f1[:, None]
        for j, w2 in enumerate(OMEGA2_GRID):
            F[2, :, j] = profile(u0[v], d0[v], w2, e0)
            F[3, :, j] = profile(u1[v], d1[v], w2, e1)
        F = np.maximum(F.reshape(4, -1, pat.weight.size), 1e-300)
        ll, u, vv = _em(F, pat.weight, LENGTH_GRID.size)
        ll = ll.reshape(LENGTH_GRID.size, OMEGA2_GRID.size)
        null = ll[:, 0].max()
        relaxed[v] = float(u.reshape(ll.shape)[int(ll[:, 0].argmax()), 0])
        k = int(ll.argmax())
        wlrt = 2 * float(ll.max() - null)
        if weights is not None:  # codon weights specific to this branch
            w = np.maximum(np.bincount(pat.site_to_pattern, weights=weights[v], minlength=pat.weight.size), 1e-9)
            lw = _em(F, w, LENGTH_GRID.size)[0].reshape(ll.shape)
            wlrt = 2 * float(lw.max() - lw[:, 0].max())
        a, b = divmod(k, OMEGA2_GRID.size)
        post = None
        if posterior:
            f = F[:, k]
            tot = (1 - u[k]) * (vv[k] * f[0] + (1 - vv[k]) * f[1]) + u[k] * (vv[k] * f[2] + (1 - vv[k]) * f[3])
            post = (u[k] * (vv[k] * f[2] + (1 - vv[k]) * f[3]) / tot)[pat.site_to_pattern]
            if OMEGA2_GRID[b] <= 1:
                post = np.zeros_like(post)
        out.append(
            BranchResult(
                tree.names[v], 2 * float(ll.max() - null), wlrt, float(OMEGA2_GRID[b]), float(u[k]),
                float(L[v] * LENGTH_GRID[a]), not tree.children[v], post,
            )
        )
    return ScanResult(out, m0, bg, tree, relaxed)
