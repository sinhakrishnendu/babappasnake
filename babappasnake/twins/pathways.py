"""Run one alignment pathway (aligner x trimming) from unaligned CDS.

Observed genes and their neutral twins go through exactly these functions, so
whatever an aligner or a trimmer does to the gene it also does to the twins.
"""
from __future__ import annotations

import os
import shlex
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from Bio.Data import CodonTable

from .homology import pair_support, residue_support

_FWD = CodonTable.unambiguous_dna_by_id[1].forward_table

ALIGNERS: dict[str, str] = {
    "mafft": "mafft --quiet --auto --thread 1 {inp}",
    "mafft-linsi": "mafft --quiet --localpair --maxiterate 1000 --thread 1 {inp}",
    "muscle": "muscle -align {inp} -output {out} -threads 1",
    "prank": "prank -d={inp} -o={out} -protein -F -once -seed=1 -quiet",
    "clustalo": "clustalo -i {inp} -o {out} --threads=1 --force",
    "kalign": "kalign -i {inp} -o {out} -n 1",
    "babappalign": "babappalign {inp} --mode protein",
}
TRIMMERS = ("raw", "smart-gap", "kpic-smart-gap")


def register_aligner(name: str, template: str) -> None:
    """Add any protein aligner; the template uses {inp} and optionally {out}."""
    ALIGNERS[name] = template


def parse_pathway(label: str) -> tuple[str, str]:
    aligner, _, trim = label.partition(":")
    trim = trim or "raw"
    if aligner not in ALIGNERS:
        raise ValueError(f"unknown aligner {aligner!r}; known: {', '.join(ALIGNERS)}")
    if trim not in TRIMMERS:
        raise ValueError(f"unknown trimming {trim!r}; known: {', '.join(TRIMMERS)}")
    return aligner, trim


def translate(cds: str) -> str:
    return "".join(_FWD.get(cds[k : k + 3], "X") for k in range(0, len(cds) - 2, 3))


def clean_cds(seqs: dict[str, str]) -> dict[str, str]:
    """Uppercase, drop a terminal stop, and refuse frames that are not codons."""
    stops = {"TAA", "TAG", "TGA"}
    out = {}
    for n, s in seqs.items():
        s = s.upper().replace("-", "")
        odd = sorted(set(s) - set("ACGTURYSWKMBDHVN"))
        if odd:
            raise ValueError(f"{n}: not a nucleotide sequence (found {', '.join(map(repr, odd[:5]))}); coding DNA is needed, not protein")
        s = s.replace("U", "T")
        if not s:
            raise ValueError(f"{n}: the sequence is empty")
        if len(s) % 3:
            raise ValueError(f"{n}: CDS length {len(s)} is not a multiple of three")
        if s[-3:] in stops:
            s = s[:-3]
        inner = [k // 3 + 1 for k in range(0, len(s), 3) if s[k : k + 3] in stops]
        if inner:
            raise ValueError(f"{n}: in-frame stop codon at codon {inner[0]}")
        if translate(s).count("X") * 2 > len(s) // 3:
            raise ValueError(f"{n}: more than half of the codons are ambiguous")
        out[n] = s
    return out


def _read_fasta(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name = None
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if line.startswith(">"):
            words = line[1:].split()
            if not words:
                raise ValueError(f"{path.name}: a sequence has no name")
            name = words[0]
            if name in out:
                raise ValueError(f"{path.name}: two sequences are called {name!r}. Names end at the first space and must be unique; "
                                 "join species names with an underscore, for example Pan_troglodytes")
            out[name] = ""
        elif name is not None:
            out[name] += "".join(line.split()).upper()
        elif line.strip():
            raise ValueError(f"{path.name}: not in FASTA format; the file starts with {line.strip()[:30]!r} instead of '>'")
    return out


def align_codons(cds: dict[str, str], aligner: str) -> dict[str, str]:
    """Align translated sequences and thread the codons back on."""
    names = list(cds)
    with tempfile.TemporaryDirectory(prefix="twin_") as tmp:
        inp, out = Path(tmp) / "in.fasta", Path(tmp) / "out.fasta"
        # neutral identifiers: aligners truncate or rewrite real ones
        inp.write_text("".join(f">s{i}\n{translate(cds[n])}\n" for i, n in enumerate(names)))
        tpl = ALIGNERS[aligner]
        cmd = [w.format(inp=inp, out=out) for w in shlex.split(tpl)]
        if shutil.which(cmd[0]) is None:
            raise FileNotFoundError(f"aligner executable not found: {cmd[0]}")
        env = dict(os.environ, OMP_NUM_THREADS="1")
        r = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=tmp, stdin=subprocess.DEVNULL)
        if aligner == "prank":
            out = next(iter(Path(tmp).glob("out.fasta*.fas")), out)
        elif aligner == "babappalign":
            out = Path(tmp) / "in.protein.aln.fasta"
        elif "{out}" not in tpl:
            out.write_text(r.stdout)
        if not out.exists() or out.stat().st_size == 0:
            raise RuntimeError(f"{aligner} produced no alignment: {r.stderr[-500:]}")
        prot = _read_fasta(out)
    res = {}
    for i, n in enumerate(names):
        codons = iter([cds[n][k : k + 3] for k in range(0, len(cds[n]), 3)])
        res[n] = "".join("---" if a in "-." else next(codons) for a in prot[f"s{i}"])
        if next(codons, None) is not None:
            raise RuntimeError(f"{aligner}: residues lost for {n}")
    return res


def trim(aln: dict[str, str], mode: str) -> dict[str, str]:
    if mode == "raw":
        return aln
    from clipkit import clipkit

    names = list(aln)
    raw = "".join(f">s{i}\n{aln[n]}\n" for i, n in enumerate(names))
    run, _ = clipkit(raw_alignment=raw, mode=mode, codon=True, sequence_type="nt")
    recs = {r.id: str(r.seq).upper() for r in run.trimmed}
    out = {n: recs[f"s{i}"] for i, n in enumerate(names)}
    L = len(out[names[0]])
    return {n: s[: L - L % 3] for n, s in out.items()}


def kept_columns(raw: dict[str, str], trimmed: dict[str, str]) -> list[int]:
    """Raw codon column behind each trimmed column (trimming keeps the order)."""
    names = list(raw)

    def cols(a):
        L = len(a[names[0]]) // 3
        return ["".join(a[n][3 * k : 3 * k + 3] for n in names) for k in range(L)]

    full, out, k = cols(raw), [], 0
    for c in cols(trimmed):
        while k < len(full) and full[k] != c:
            k += 1
        if k == len(full):
            raise RuntimeError("trimmed alignment is not a column subset of the raw alignment")
        out.append(k)
        k += 1
    return out


@dataclass
class PathwayAlignment:
    label: str
    aligner: str
    aln: dict[str, str]
    agree: np.ndarray  # (sequences, sequences, columns) agreements with the other aligners
    pairs: np.ndarray  # the same shape: comparisons made

    @property
    def support(self) -> np.ndarray:
        """(sequences, columns) cross-aligner homology support of every residue."""
        return residue_support(self.agree, self.pairs)


def run_pathways(cds: dict[str, str], labels: list[str]) -> list[PathwayAlignment]:
    parsed = [parse_pathway(x) for x in labels]
    aligners = list(dict.fromkeys(a for a, _ in parsed))
    raw = {a: align_codons(cds, a) for a in aligners}
    sup = dict(zip(aligners, pair_support([raw[a] for a in aligners])))
    out = []
    for lab, (a, t) in zip(labels, parsed):
        aln, (g, n) = raw[a], sup[a]
        if t != "raw":
            aln = trim(raw[a], t)
            k = kept_columns(raw[a], aln)
            g, n = g[..., k], n[..., k]
        out.append(PathwayAlignment(lab, a, aln, g, n))
    return out
