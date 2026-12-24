# Plan for the hard genes (written before any of them was simulated, 24 December 2026)

**Why.** On the first 470 confirmatory genes the inflation factor was 1 for almost every gene, so they do not test the twins.
These genes have more indels. The decision rules and the software are unchanged; one analysis for many genes is added (3).

**Genes.** `independent.py`, as for the first round but with indel rates from 0.05 to 0.15 (log-uniform).
120 null genes (seeds 500000–500119) and 80 selected genes (seeds 600000–600079), all branches tested, 40 twins. All are reported.

**Analyses, fixed in advance**
1. Null genes with a false call at a family-wise error rate of 5% per gene, for the corrected test and the rank test, against the
   ordinary test on MAFFT alignments, on PRANK codon alignments, and required in all five aligners (unweighted; and after
   removing codons with support below 0.9). Every rule except the rank test uses the same 50:50 mixture of 0 and chi-squared(1).
2. Selected branches found, at the nominal threshold and with the threshold of each rule set so that 5% of null genes have a false call.
3. Many genes: p-values from the pooled, scaled twin statistics of all 200 genes (`babappasnake-twins-pool`), with
   Benjamini-Hochberg at 10%, on all genes and on 120 null genes with 10 or 20 selected genes drawn at random (200 draws),
   compared with Benjamini-Hochberg on the corrected p-values.
4. The first round is rescored with the same reference distribution for all rules. Its counts for the corrected test and the rank test do not change.
