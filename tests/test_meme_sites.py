import json
from pathlib import Path

import pytest

from babappasnake.meme import meme_sites, residue_names

DATA = Path(__file__).parent / "data"


def test_real_meme_output_yields_sites():
    # Releases up to 1.4.2 returned nothing for every real MEME file.
    assert meme_sites(DATA / "meme_mx_excerpt.json", 0.05) == [203, 207, 224]
    assert meme_sites(DATA / "meme_mx_excerpt.json", 1e-9) == []


def test_missing_and_failed_runs_are_empty(tmp_path):
    assert meme_sites(tmp_path / "none.json", 0.05) == []
    (tmp_path / "stub.json").write_text(json.dumps({"status": "failed"}))
    assert meme_sites(tmp_path / "stub.json", 0.05) == []


def test_unknown_layout_is_an_error_not_zero_sites(tmp_path):
    f = tmp_path / "x.json"
    f.write_text(json.dumps({"MLE": {"headers": [["alpha", ""]], "content": {"0": [[1.0]]}}}))
    with pytest.raises(RuntimeError):
        meme_sites(f, 0.05)


def test_same_codon_has_one_name_in_different_alignments():
    a = {"X": "ATGAAACCC---", "Y": "ATGAAACCCGGG"}
    b = {"X": "---ATGAAACCC---", "Y": "TTTATGAAACCCGGG"}
    assert residue_names(a, a)[1] == residue_names(b, b)[2] == "X:2"


def test_names_survive_trimming():
    raw = {"X": "ATGAAACCCGGG", "Y": "ATG---CCCGGG"}
    cut = {"X": "ATGCCCGGG", "Y": "ATGCCCGGG"}
    assert residue_names(raw, cut) == ["X:1", "X:3", "X:4"]
