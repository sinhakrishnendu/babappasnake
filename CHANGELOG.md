# Changelog

## 2.0.0

### Added
- **Homology-weighted branch-site test** (`babappasnake-twins`, and the `twin_calibration` stage of the workflow). Codons
  count in proportion to how well the other aligners agree with their alignment, and the statistic of a branch is the
  smallest over all aligners.
- **Neutral twins.** Synthetic copies of each gene without positive selection pass through the same aligners and the same
  test. A rank test compares the gene with them, and a less strict corrected test divides its statistics by the inflation that
  they show. `pathways.tsv` reports how often each aligner would mislead an ordinary test on this gene.
- **Many genes.** `babappasnake-twins-pool` combines the twins of many genes and controls the false discovery rate over all
  branches of all genes.
- **All-branch scan**, a grid-based branch-site test that evaluates every branch in one pass.
- PRANK runs with a fixed seed, so repeated runs give the same alignment.
- `--alignment-methods 5` (MAFFT and PRANK) for machines without the BABAPPAlign language-model weights.
- Continuous integration, `CITATION.cff`, `environment.yml` and the simulation benchmark in `benchmark/`.

### Fixed
- MEME results were never read: the parser looked for named `p-value` fields, but MEME writes numeric arrays. **Every
  MEME site count reported by 1.4.2 and earlier is 0 whatever the data say.** Unknown layouts now raise an error.
- MEME sites were compared between pathways by alignment column. They are now named by residue (`Human:203`).
- `--trim-strategy raw` or `clipkit` was silently replaced by both. The request is now honoured.
- When codeml's alternative model converged below its null, the LRT was silently set to 0. It is now restarted from other
  starting values, and a remaining failure is reported.

- FASTA files with duplicate or empty names are refused. Earlier versions kept the last copy without a message.
- Partial coding sequences without a start or stop codon are no longer excluded from the workflow.

### Changed
- BABAPPAlign, which needs a protein language model, is an optional extra: `pip install "babappasnake[babappalign]"`.
- `babappasnake` uses `--alignment-methods 5` unless told otherwise.
- ClipKIT mode is `smart-gap` instead of `kpic-smart-gap`. The `kpi*` modes keep only parsimony-informative (and constant)
  sites, which removes substitutions unique to one lineage, the signal that a branch-site test on a tip needs.
- The aBSREL threshold is no longer relaxed from 0.05 to 0.20 until a branch is found. Set `--absrel-dynamic-max` above
  `--absrel-dynamic-start` to restore the old behaviour.
- aBSREL, MEME and codeml results are now labelled exploratory. Branch calls corrected for alignment error are in `twins/branches.tsv`.
