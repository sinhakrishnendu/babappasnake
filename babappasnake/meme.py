"""Read HyPhy MEME results and give sites names that survive realignment."""
from __future__ import annotations

import json
from pathlib import Path


def meme_sites(path: str | Path, threshold: float) -> list[int]:
    """1-based alignment codons with MEME p <= threshold.

    MEME stores one numeric row per site under MLE/content/<partition> and the
    column titles under MLE/headers.  Releases up to 1.4.2 looked for named
    "p-value" fields, which MEME never writes, and therefore reported no sites.
    """
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return []
    data = json.loads(path.read_text(encoding="utf-8"))
    mle = data.get("MLE")
    if not mle:  # HyPhy failed; the wrapper writes a stub
        return []
    titles = [str(h[0] if isinstance(h, (list, tuple)) else h).strip().lower() for h in mle["headers"]]
    try:
        col = titles.index("p-value")
    except ValueError as exc:
        raise RuntimeError(f"No p-value column in MEME output {path}: {titles}") from exc
    partitions = data.get("data partitions", {})
    sites = []
    offset = 0
    for key in sorted(mle["content"], key=int):
        rows = mle["content"][key]
        cover = partitions.get(key, {}).get("coverage", [[]])[0]
        for k, row in enumerate(rows):
            if float(row[col]) <= threshold:
                sites.append((int(cover[k]) if len(cover) == len(rows) else offset + k) + 1)
        offset += len(rows)
    return sites


def _codons(aln: dict[str, str], name: str) -> list[str]:
    s = aln[name].upper()
    return ["---" if s[k : k + 3] in ("TAA", "TAG", "TGA") else s[k : k + 3] for k in range(0, len(s) - 2, 3)]


def residue_names(raw: dict[str, str], used: dict[str, str]) -> list[str]:
    """Name every column of `used` by an ungapped residue, e.g. 'Human:203'.

    Column numbers differ between aligners and shrink after trimming, so they
    cannot be compared.  The residue of the first sequence present in the column
    can.  `raw` is the untrimmed alignment that `used` was cut from.
    """
    names = [n for n in raw if n in used]
    full = {n: _codons(raw, n) for n in names}
    cut = {n: _codons(used, n) for n in names}
    ncol = len(full[names[0]])
    number = {}
    for n in names:
        c, num = 0, []
        for x in full[n]:
            c += x != "---"
            num.append(c)
        number[n] = num
    out, k = [], 0
    for j in range(len(cut[names[0]])):
        want = [cut[n][j] for n in names]
        while k < ncol and [full[n][k] for n in names] != want:
            k += 1
        if k == ncol:
            raise RuntimeError("alignment is not a column subset of its untrimmed parent")
        ref = next((n for n in names if full[n][k] != "---"), None)
        out.append(f"{ref}:{number[ref][k]}" if ref else f"column:{k + 1}")
        k += 1
    return out
