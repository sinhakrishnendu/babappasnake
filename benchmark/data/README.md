# Data that did not originate in this project

| File | Origin | Terms |
|---|---|---|
| `mx_cds.fasta`, `mx_topology.nwk` | Coding sequences and tree topology of *Mx* from the PAML tutorial on positive selection (Álvarez-Carretero et al., 2023, https://doi.org/10.1093/molbev/msad041; https://github.com/abacus-gene/paml-tutorial) | GNU General Public License v3.0, as in that repository |
| `mx_codons_334_734.fasta` | Codons 334–734 of the MAFFT alignment of `mx_cds.fasta`, gaps removed | as above |

These files are data for the benchmark. They are not part of the Python package, and the MIT licence of BABAPPASnake does not apply
to them. `mx_topology_rodents_with_primates.nwk` places rodents next to primates; `mx_segment_334_734.nwk` is the tree that
GARD inferred for codons 334–734.
