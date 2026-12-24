"""Cross-aligner homology support for every residue.

For residue i of sequence b in alignment p, support is the share of its
aligned partners (residue j of sequence t) that the *other* aligners also place
in the same column.  A codon that aligners place differently scores low; one
that they all place alike scores 1, whether it is right or wrong.
"""
from __future__ import annotations

import numpy as np


def residue_index(aln: dict[str, str]) -> np.ndarray:
    """(sequences, columns) residue number, -1 at gaps."""
    names = list(aln)
    ncol = len(aln[names[0]]) // 3
    present = np.array([[aln[n][3 * k : 3 * k + 3] != "---" for k in range(ncol)] for n in names])
    return np.where(present, present.cumsum(1) - 1, -1)


def pair_support(alns: list[dict[str, str]]) -> list[tuple[np.ndarray, np.ndarray]]:
    """Per alignment: (sequences, sequences, columns) agreements and comparisons."""
    idx = [residue_index(a) for a in alns]
    nseq = idx[0].shape[0]
    col = []
    for ix in idx:
        c = np.full((nseq, ix.max() + 2), -1)
        s, k = np.nonzero(ix >= 0)
        c[s, ix[s, k]] = k
        col.append(c)
    out = []
    for p, ix in enumerate(idx):
        has = ix >= 0
        both = has[:, None, :] & has[None, :, :]
        both[np.arange(nseq), np.arange(nseq)] = False
        agree = np.zeros(both.shape)
        for q in range(len(alns)):
            if q == p:
                continue
            cq = np.where(has, np.take_along_axis(col[q], np.maximum(ix, 0), 1), -1)
            agree += (cq[:, None, :] == cq[None, :, :]) & both
        out.append((agree, both * float(max(len(alns) - 1, 0))) if len(alns) > 1 else (both.astype(float), both.astype(float)))
    return out


def residue_support(agree: np.ndarray, pairs: np.ndarray) -> np.ndarray:
    """(sequences, columns) support in [0, 1]; gaps and unpaired residues get 0."""
    a, n = agree.sum(1), pairs.sum(1)
    return np.where(n > 0, a / np.maximum(n, 1), 0.0)


def support(alns: list[dict[str, str]]) -> list[np.ndarray]:
    return [residue_support(*x) for x in pair_support(alns)]


def branch_weights(agree: np.ndarray, pairs: np.ndarray, below: np.ndarray, power: float) -> np.ndarray:
    """Codon weight for a branch: support of the residue pairs that it separates.

    A branch splits the sequences in two.  Its likelihood-ratio statistic rests on
    comparisons between the two sides, so only those pairs count.  The result does
    not depend on where the tree is rooted; for a terminal branch it is the
    support of that sequence's own residue.
    """
    a, n = agree[below][:, ~below].sum((0, 1)), pairs[below][:, ~below].sum((0, 1))
    return np.where(n > 0, a / np.maximum(n, 1), 0.0) ** power
