# Benchmarks

Everything needed to check or repeat the numbers in the paper. Run the commands from this folder, with the programs of
`environment.yml` on the path and `pip install "babappasnake[benchmark]"` for the figures. MACSE 2 (`conda install -c bioconda macse`)
is needed for one comparison only.

## Check the archived results (seconds)

| Command | Result |
|---|---|
| `python analyse.py out/` | Table 1, error rates, power at equal error with bootstrap intervals, analyses of many genes |
| `python twin_prediction.py out/twin_prediction.csv` | How well the twins predict the errors of each aligner (Figure 4A) |
| `python score_hyphy.py results/hyphy results/development.npz out/hyphy_comparison.csv` | aBSREL and BUSTED-E on development genes (Table 2) |
| `python figures.py out/` | Figures 1–5 |

## Repeat the computations

| Step | Command | Time per gene and core |
|---|---|---|
| Confirmatory genes | `python run_confirmatory.py conf/ 8 0/1`, then `python analyse.py out/ --pack confirmatory conf/ comp/` | 2 min |
| Hard genes | `python run_confirmatory.py hard/ 8 0/1 null_hard,selected_hard`, then `python analyse.py out/ --pack hard hard/` | 4 min |
| Development genes | `python run_benchmark.py dev/ 8 0/1 null_low,null_mid,null_high,relaxed_mid,sel_low,sel_mid,sel_high`, `python development_codon.py codon.csv 8`, then `python analyse.py out/ --pack development dev/ codon.csv` | 2 min |
| Weight exponent and masking threshold | `python sensitivity.py sens/ 8 null:200,selected:120`, then `python score_sensitivity.py sens/ sensitivity.csv` | 15 s |
| MACSE and aBSREL on confirmatory genes | `python run_comparators.py comp/ 8 null:200,selected:120 macse`, `python run_comparators.py comp/ 8 null:80,selected:80 absrel`, then `python score_absrel.py comp/ absrel_confirmatory.csv 80` | 10 s and 90 s |
| aBSREL and BUSTED-E on development genes | `python run_hyphy.py hyphy/ 8` | 3 min |
| Scan against codeml | `python validate_codeml.py codeml.csv 8 40` and `python validate_scan.py codeml_hard.csv 8 11` | 1 to 10 min |
| Trimming | `python trimming.py trimming.csv 8`, then `python score_trimming.py trimming.csv trimming_summary.csv` | 6 s |
| Ant genes | `python run_ants.py PosiGene/test_data ants/ 8`, then `python score_ants.py ants/ results/ants` | 5 min |
| Ant genes without a suspect stretch or codon | `python ants_gene_models.py ants/groups.json ants/ gene_models.csv` | 10 s |
| *Mx* | `babappasnake-twins --cds data/mx_cds.fasta --tree data/mx_topology.nwk --branches all --twins 200 --jobs 4 --out mx/`; the other four runs are recorded in `results/mx/*/provenance.json` | 40 min |
| *Mx* against codeml | `python validate_mx.py mx/alignments/mafft_raw.fasta codeml_mx.csv 4` | 10 min |

## Three stages

**Development.** `truth.py` simulates 450 genes on one tree of eight taxa; the eight terminal branches are tested with 39 twins.
The weight exponent (4) and the rule that every aligner must support a branch were chosen on pilot genes with seeds below 5000.
On the 450 genes a rank test against the twins proved strict, and the inflation factor was added. These genes are therefore not
an independent test. They were analysed with an earlier version of the scan, and the run was split between two computers.

**Confirmation.** `independent.py` is a second simulator that shares no code with the first or with the package. The rules, the
seeds and the numbers of genes were fixed before any of its 470 genes was simulated, and all are reported. The plan was not
registered publicly.

**Hard genes.** 200 further genes from `independent.py` with more indels. `PLAN_hard_genes.md` was written before they were
simulated; `results/hard_genes_checksums.txt` holds the checksums of the plan and of the code as it was then. `__init__.py`, `cli.py`,
`codon.py`, `gene.py`, `infer.py` and `pathways.py` were edited afterwards (input checks, one thread per process, quoted names, order
of the output columns, comments); a hard gene that was repeated with both versions gave identical statistics. The last 14 null and 8
selected genes of this set were computed on a second computer.

`analyse.py` applies every decision rule to the stored statistics, so other rules can be scored without repeating the runs.
A repeated run can differ in the third digit of a statistic, because NumPy builds differ between computers.

## Files in `results/`

| File | Content |
|---|---|
| `development.npz`, `confirmatory.npz`, `hard.npz` | All statistics of all genes, aligners and twins |
| `*_rules.csv` | False and true calls per rule and set |
| `*_genes.csv` | Smallest p-values and inflation factor of every gene |
| `*_matched_power.csv` | Selected branches found at 5% error, with bootstrap intervals |
| `*_many_genes.csv` | True and false calls with Benjamini–Hochberg over all branches of all genes |
| `sensitivity.csv` | Other weight exponents and masking thresholds |
| `hyphy/`, `hyphy_comparison.csv` | aBSREL and BUSTED-E on 60 development genes |
| `absrel_confirmatory.csv`, `absrel_confirmatory_genes.csv` | aBSREL on confirmatory genes (Table 2) |
| `twin_prediction.csv`, `twin_prediction_prank_codon.csv` | Predicted and observed errors of each aligner (Figure 4A), and false calls on PRANK codon alignments by predicted difficulty |
| `codeml.csv`, `codeml_hard.csv`, `codeml_mx.csv` | Scan against codeml |
| `trimming.csv`, `trimming_summary.csv` | Effect of ClipKIT modes |
| `ants/` | Calls in 42 ant orthogroups; `gene_models.csv` repeats four of them without a suspect stretch or codon |
| `mx/`, `mx_gard_summary.json` | *Mx* with two trees, whole and codons 334–734; recombination screening |

Rules whose name ends in "(chi-squared)" use the χ² distribution with one degree of freedom instead of the 50:50 mixture of 0 and
that distribution.

The origin and licence of the sequences are given in `data/README.md`. The ant sequences are the test data of PosiGene
(Sahm et al., 2017; https://github.com/gengit/PosiGene) and are not copied here.
