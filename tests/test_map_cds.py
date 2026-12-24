import sys

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from babappasnake.scripts import map_cds_to_proteins as m


def test_partial_coding_sequence_is_kept_as_given():
    assert m.candidate_coding_sequences("AAACCCGGG", "a") == ["AAACCCGGG"]
    with pytest.raises(RuntimeError):
        m.candidate_coding_sequences("AAACCCGG", "a")


@pytest.mark.parametrize("utr, tail", [("", "TAA"), ("GCAGCAGCAGCAGCA", "TAA"), ("GCA" * 15, "TAAGC"), ("GC", "TAA"), ("", "")])
def test_untranslated_sequence_is_removed_and_partial_genes_are_kept(tmp_path, monkeypatch, utr, tail):
    genes = {n: "ATG" + "".join(x) for n, x in zip("abcd", (["AAACTG"] * 12, ["CCCGGT"] * 12, ["GAACAT"] * 12, ["TTCTGG"] * 12))}
    (tmp_path / "c.fa").write_text("".join(f">{n}\n{utr}{s}{tail}\n" for n, s in genes.items()))
    (tmp_path / "p.fa").write_text("".join(f">{n}\n{Seq(s).translate()}\n" for n, s in genes.items()))
    out = tmp_path / "o.fa"
    monkeypatch.setattr(sys, "argv", ["x", "--proteins", str(tmp_path / "p.fa"), "--cds", str(tmp_path / "c.fa"), "--out-cds", str(out),
                                      "--mapping", str(tmp_path / "m.tsv")])
    m.main()
    assert {r.id: str(r.seq) for r in SeqIO.parse(out, "fasta")} == genes
