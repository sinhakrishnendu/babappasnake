import csv
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from babappasnake.twins import cli as twin_cli
from babappasnake.twins.codon import CODONS, N, RateModel, Tree, compress, f3x4, fit_m0, partials
from babappasnake.twins.homology import branch_weights, pair_support, support
from babappasnake.twins.infer import holm, inflation, mixture_p, order_stat, partial_conjunction, supporting_aligners, twin_pvalues, twin_scaled_p
from babappasnake.twins.pathways import ALIGNERS, _read_fasta, align_codons, clean_cds, kept_columns
from babappasnake.twins.scan import scan
from babappasnake.twins.simulate import gap_events
from babappasnake.twins.twin import build_model, draw_twin

DATA = Path(__file__).parent / "data"
REF = json.loads((DATA / "codeml_reference.json").read_text())


@pytest.mark.parametrize("case", REF["cases"], ids=lambda c: f"{c['branch']}_{c['codeml_lrt']}")
def test_scan_agrees_with_codeml(case):
    got = scan(case["alignment"], Tree.from_newick(REF["tree"])).lrt()[case["branch"]]
    assert got == pytest.approx(case["codeml_lrt"], abs=max(0.6, 0.12 * case["codeml_lrt"]))


def test_lrt_is_never_negative():
    for case in REF["cases"]:
        assert all(b.lrt >= 0 for b in scan(case["alignment"], Tree.from_newick(REF["tree"]), tips_only=False).branches)


def test_transition_matrix_is_stochastic_and_reversible():
    pi = np.random.default_rng(0).dirichlet(np.ones(N) * 5)
    p = RateModel(2.0, pi, 0.3).p(0.4, 0.7)
    assert np.allclose(p.sum(1), 1)
    assert np.allclose(pi[:, None] * p, (pi[:, None] * p).T)


def test_up_down_partials_give_one_likelihood_on_every_branch():
    aln = REF["cases"][0]["alignment"]
    tree = Tree.from_newick(REF["tree"])
    pat, pi = compress(aln), f3x4(list(aln.values()))
    rm = RateModel(2.0, pi, 0.3)
    down, up, ls, site = partials(tree, pat, rm, tree.lengths, 0.3)
    for v in range(1, tree.n):
        lik = (up[v] * (rm.p(tree.lengths[v], 0.3) @ down[v])).sum(0)
        assert np.allclose(np.log(lik) + ls, site)


def test_m0_gradient_reaches_an_optimum():
    aln = REF["cases"][0]["alignment"]
    tree = Tree.from_newick(REF["tree"])
    pat, pi = compress(aln), f3x4(list(aln.values()))
    fit = fit_m0(tree, pat, pi)
    for v in (1, 4):
        for f in (0.9, 1.1):
            L = fit.lengths.copy()
            L[v] *= f
            rm = RateModel(fit.kappa, pi, fit.omega)
            assert pat.weight @ partials(tree, pat, rm, L, fit.omega, up=False)[3] <= fit.lnl + 0.02


def test_bifurcating_root_does_not_split_a_branch():
    a = Tree.from_newick("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.3);")
    assert a.n - 1 == 5  # an unrooted four-taxon tree has five branches
    assert max(a.lengths) == pytest.approx(0.5)


def test_support_is_one_when_aligners_agree_and_low_when_they_do_not():
    a = {"X": "ATGAAACCC", "Y": "ATGAAACCC", "Z": "ATGAAACCC"}
    assert np.allclose(support([a, a])[0], 1)
    b = {"X": "ATGAAACCC---", "Y": "ATGAAACCC---", "Z": "---ATGAAACCC"}
    s = support([a, b])[0]
    assert np.allclose(s[2], 0) and np.allclose(s[0], 0.5)


def test_twin_p_values_are_exact_ranks():
    twins = np.arange(19, dtype=float).reshape(19, 1, 1).repeat(3, 1)
    obs = np.full((3, 1), 18.5)
    raw, adj = twin_pvalues(obs, twins, 3)
    assert raw[0] == adj[0] == 1 / 20
    assert twin_pvalues(np.full((3, 1), 17.0), twins, 3)[0][0] == 3 / 20


def test_twin_p_values_are_valid_under_exchangeability():
    rng = np.random.default_rng(1)
    hits = 0
    for _ in range(2000):
        x = rng.chisquare(1, (20, 4, 6)) * (1 + 5 * (rng.random((20, 1, 6)) < 0.1))
        hits += twin_pvalues(x[0], x[1:], 4)[1].min() <= 0.05
    assert hits / 2000 <= 0.065


def test_one_corrupt_pathway_cannot_create_a_call():
    rng = np.random.default_rng(2)
    twins = rng.chisquare(1, (99, 5, 4))
    obs = np.zeros((5, 4))
    obs[2, 1] = 500.0  # a single aligner goes badly wrong
    assert order_stat(obs, 5).max() == 0
    assert supporting_aligners(obs, twins)[1] == 1
    assert twin_pvalues(obs, twins, 5)[1][1] == 1.0
    assert twin_scaled_p(obs, twins, 5)[1][1] == 1.0


def test_inflation_factor_is_one_without_error_and_scales_with_it():
    rng = np.random.default_rng(3)
    clean = rng.chisquare(1, (40, 1, 8)) * (rng.random((40, 1, 8)) < 0.5)
    assert inflation(clean, 1) < 1.25
    assert inflation(clean * 0, 1) == 1.0
    assert inflation(clean * 3, 1) == pytest.approx(3 * clean.mean() / 0.5)
    obs = np.full((1, 8), 9.0)
    p1, _, lam = twin_scaled_p(obs, clean * 3, 1)
    assert p1[0] == pytest.approx(float(mixture_p(9.0 / lam)))


def test_mixture_p_and_holm():
    assert mixture_p(np.array([0.0, 2.7055]))[0] == 1.0
    assert mixture_p(np.array([2.7055]))[0] == pytest.approx(0.05, abs=1e-4)
    assert np.allclose(holm(np.array([0.01, 0.04, 0.03])), [0.03, 0.06, 0.06])


def test_twin_scaled_test_holds_its_level_when_error_inflates_the_statistic():
    rng = np.random.default_rng(4)
    calls = plain = 0
    for _ in range(1500):
        x = 2.0 * rng.chisquare(1, (31, 1, 8)) * (rng.random((31, 1, 8)) < 0.5)
        calls += twin_scaled_p(x[0], x[1:], 1)[1].min() <= 0.05
        plain += holm(mixture_p(x[0, 0])).min() <= 0.05
    assert calls / 1500 <= 0.075 < 0.12 < plain / 1500


def test_branch_weights_do_not_depend_on_the_root_and_match_residue_support_on_tips():
    rng = np.random.default_rng(5)
    base = "".join(rng.choice(["ATG", "AAA", "CCC"], 12))
    a = {n: base for n in "WXYZ"}
    b = {"W": base + "---", "X": base + "---", "Y": "---" + base, "Z": base + "---"}
    agree, pairs = pair_support([a, b])[0]
    side = np.array([True, True, False, False])
    assert np.allclose(branch_weights(agree, pairs, side, 4), branch_weights(agree, pairs, ~side, 4))
    tip = np.array([False, False, True, False])
    assert np.allclose(branch_weights(agree, pairs, tip, 1), support([a, b])[0][2])
    assert np.allclose(branch_weights(agree, pairs, tip, 1), 0)  # full disagreement is weight 0, not a gap


def test_duplicate_names_are_refused(tmp_path):
    f = tmp_path / "d.fa"
    f.write_text(">Pan troglodytes\nATG\n>Pan paniscus\nATG\n")
    with pytest.raises(ValueError, match="unique"):
        _read_fasta(f)
    with pytest.raises(SystemExit, match="more than one tip"):
        twin_cli.match_names(Tree.from_newick("(a:1,a:1,b:1,c:1);"), ["a", "b", "c"])


@pytest.mark.parametrize("aligner", ["mafft", "muscle", "prank", "clustalo", "kalign"])
def test_every_aligner_gives_the_same_alignment_twice(aligner):
    if not shutil.which(ALIGNERS[aligner].split()[0]):
        pytest.skip(f"{aligner} is not installed")
    rng = np.random.default_rng(6)
    root = [str(c) for c in rng.choice([c for c in CODONS], 80)]
    seqs = {}
    for n in "ABCDEF":
        s = [str(rng.choice(CODONS)) if rng.random() < 0.35 else c for c in root]
        k = int(rng.integers(5, 60))
        seqs[n] = "".join(s[:k] + s[k + int(rng.integers(0, 8)) :])
    assert align_codons(seqs, aligner) == align_codons(seqs, aligner)


def test_input_mistakes_end_with_a_message(tmp_path):
    f, t = tmp_path / "x.fa", tmp_path / "t.nwk"
    f.write_text("".join(f">{n}\nATGTAAAAA\n" for n in "abcd"))
    t.write_text("#NEXUS\n")
    base = ["--out", str(tmp_path / "o"), "--pathways", "mafft,muscle"]
    if shutil.which("mafft") and shutil.which("muscle"):
        with pytest.raises(SystemExit, match="stop codon"):
            twin_cli.main(["--cds", str(f), "--tree", str(t), *base])
        f.write_text("".join(f">{n}\nATGAAAAAA\n" for n in "abcd"))
        with pytest.raises(SystemExit, match="Newick"):
            twin_cli.main(["--cds", str(f), "--tree", str(t), *base])
    with pytest.raises(SystemExit, match="at least 20|not found"):
        twin_cli.main(["--cds", str(f), "--tree", str(t), *base, "--twins", "5"])


def test_files_that_are_not_coding_dna_are_refused(tmp_path):
    f = tmp_path / "x.fa"
    f.write_bytes("\ufeff>a\nATG AAA\n>b\nATGAAA\n".encode())
    assert _read_fasta(f) == {"a": "ATGAAA", "b": "ATGAAA"}  # a byte-order mark must not hide the first sequence
    f.write_text("ATGAAA\n>b\nATGAAA\n")
    with pytest.raises(ValueError, match="not in FASTA"):
        _read_fasta(f)
    for bad, why in (("MKLEVF", "not protein"), ("ATG...", "not a nucleotide"), ("", "empty"), ("NNNNNNATG", "ambiguous")):
        with pytest.raises(ValueError, match=why):
            clean_cds({"a": bad})


def test_run_stops_before_computing_when_it_cannot_finish(tmp_path):
    if not (shutil.which("mafft") and shutil.which("muscle")):
        pytest.skip("needs MAFFT and MUSCLE")
    f, t, afile = tmp_path / "x.fa", tmp_path / "t.nwk", tmp_path / "file"
    f.write_text("".join(f">{n}\nATGAAAAAA\n" for n in "abcd"))
    t.write_text("((a:1,b:1:1,c:1,d:1);")
    afile.write_text("")
    base = ["--cds", str(f), "--tree", str(t), "--out", str(tmp_path / "o"), "--pathways", "mafft,muscle"]
    with pytest.raises(SystemExit, match="Newick"):
        twin_cli.main(base)
    for more, why in ((["--out", str(afile / "run")], "ERROR"), (["--alpha", "5"], "alpha"), (["--pathways", "mafft,mafft:raw,muscle"], "twice"),
                      (["--cds", str(tmp_path)], "ERROR")):
        with pytest.raises(SystemExit, match=why):
            twin_cli.main([*base, *more])


def test_names_with_special_characters_survive_newick():
    tree = Tree.from_newick("('a(1):x':1,\"b\":1,(c:1,d:1):1);")
    again = Tree.from_newick(tree.newick())
    assert sorted(again.names[v] for v in again.leaves) == sorted(tree.names[v] for v in tree.leaves) and "a(1):x" in tree.names


def test_partial_conjunction_formula():
    p = np.array([[0.001], [0.002], [0.5]])
    assert partial_conjunction(p, 2)[0] == pytest.approx(0.004)
    assert partial_conjunction(p, 3)[0] == pytest.approx(0.5)


def test_twins_are_open_reading_frames_with_the_same_names_and_similar_length():
    aln = REF["cases"][0]["alignment"]
    tree = Tree.from_newick(REF["tree"])
    model = build_model("mafft", aln, tree, scan(aln, tree))
    model.indel_rate, model.indel_mean = 0.05, 3.0
    twin = draw_twin(model, np.random.default_rng(3))
    assert set(twin) == set(aln)
    for s in twin.values():
        assert len(s) % 3 == 0 and all(s[k : k + 3] in CODONS for k in range(0, len(s), 3))
        assert 0.6 < len(s) / 600 < 1.5


def test_gap_events_count_shared_gaps_once():
    aln = {"A": "ATG---CCC", "B": "ATG---CCC", "C": "ATGAAACCC", "D": "------CCC"}
    assert gap_events(aln) == (2, 1.5)


def test_clean_cds_rejects_broken_frames():
    assert clean_cds({"a": "atgaaatag"}) == {"a": "ATGAAA"}
    with pytest.raises(ValueError):
        clean_cds({"a": "ATGA"})
    with pytest.raises(ValueError):
        clean_cds({"a": "ATGTAAAAA"})


def test_kept_columns_maps_back():
    raw = {"A": "ATGAAACCC", "B": "ATG---CCC"}
    assert kept_columns(raw, {"A": "ATGCCC", "B": "ATGCCC"}) == [0, 2]


def test_tree_labels_that_differ_in_punctuation_are_matched():
    t = twin_cli.match_names(Tree.from_newick("(sp_1:1,b:1,c:1);"), ["sp|1", "b", "c"])
    assert {t.names[v] for v in t.leaves} == {"sp|1", "b", "c"}
    with pytest.raises(SystemExit):
        twin_cli.match_names(Tree.from_newick("(x:1,b:1,c:1);"), ["a", "b", "c"])


@pytest.mark.skipif(not (shutil.which("mafft") and shutil.which("muscle")), reason="needs MAFFT and MUSCLE")
def test_command_line_end_to_end_and_reproducible(tmp_path):
    aln = REF["cases"][0]["alignment"]
    (tmp_path / "c.fa").write_text("".join(f">{n}\n{s}\n" for n, s in aln.items()))
    (tmp_path / "t.nwk").write_text(REF["tree"])
    runs = []
    for k in "ab":
        twin_cli.main(["--cds", str(tmp_path / "c.fa"), "--tree", str(tmp_path / "t.nwk"), "--out", str(tmp_path / k),
                       "--pathways", "mafft:raw,muscle:raw", "--twins", "20", "--seed", "5", "--jobs", "1" if k == "a" else "2"])
        runs.append((tmp_path / k / "branches.tsv").read_text())
    assert runs[0] == runs[1]
    rows = {r["branch"]: r for r in csv.DictReader(runs[0].splitlines(), delimiter="\t")}
    assert rows["B"]["selected"] == rows["B"]["selected_corrected_test"] == "yes" and rows["B"]["aligners_supporting"] == "2"
    assert json.loads((tmp_path / "a" / "provenance.json").read_text())["twins"] == 20


def _fake_run(folder, rng, signal=0.0, genes=4, twins=40, branches=11):
    folder.mkdir()
    null = lambda shape: np.where(rng.random(shape) < 0.5, 0.0, rng.chisquare(1, shape))
    x, t = np.repeat(null((1, branches)), genes, 0), np.repeat(null((twins, 1, branches)), genes, 1)
    x[:, 0] += signal
    np.savez(folder / "twins.npz", lrt=x, wlrt=x, twin_lrt=t, twin_wlrt=t, branches=np.array([f"b{i}" for i in range(branches)]),
             pathways=np.array([f"a{i}" for i in range(genes)]))
    return folder


def test_pooled_p_is_uniform_without_selection_and_finds_strong_signals(tmp_path):
    from babappasnake.twins.infer import pooled_p

    rng = np.random.default_rng(3)
    runs = [np.load(_fake_run(tmp_path / f"n{i}", rng) / "twins.npz") for i in range(150)]
    p = np.concatenate(pooled_p([z["wlrt"] for z in runs], [z["twin_wlrt"] for z in runs], 4))
    assert abs((p <= 0.05).mean() - 0.05) < 0.02 and p.min() >= 1 / (1 + 150 * 40 * 11)


def test_pool_command(tmp_path, capsys):
    from babappasnake.twins.pool import main

    rng = np.random.default_rng(4)
    runs = [str(_fake_run(tmp_path / f"g{i}", rng, signal=60.0 if i == 0 else 0.0)) for i in range(20)]
    out = tmp_path / "pooled.tsv"
    assert main([*runs, "--out", str(out)]) == 0
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert rows[0] == ["gene", "branch", "selected", "p_pooled", "q_pooled", "p_rank", "inflation_factor"]
    assert len(rows) == 1 + 20 * 11 and rows[1][:3] == ["g0", "b0", "yes"]
    (tmp_path / "empty").mkdir()
    assert main([runs[0], str(tmp_path / "empty"), "--out", str(out)]) == 1
    assert "no twins.npz" in capsys.readouterr().err
    assert main([runs[0], runs[0] + "/", "--out", str(out)]) == 1 and "twice" in capsys.readouterr().err
    assert main([*runs, "--out", str(tmp_path / "new" / "pooled.tsv")]) == 0 and "only 20 genes" in capsys.readouterr().err
    other = _fake_run(tmp_path / "three", rng, genes=3)
    assert main([*runs, str(other), "--out", str(out)]) == 1 and "different aligners" in capsys.readouterr().err
    (tmp_path / "empty" / "twins.npz").write_bytes(b"PK")
    assert main([runs[0], str(tmp_path / "empty"), "--out", str(out)]) == 1 and "could not be read" in capsys.readouterr().err


def test_pool_tells_genes_with_the_same_folder_name_apart(tmp_path):
    from babappasnake.twins.pool import gene_names

    assert gene_names([tmp_path / "g1" / "run", tmp_path / "g2" / "run"]) == ["g1/run", "g2/run"]
