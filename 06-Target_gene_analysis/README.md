# Screening of target genes using a whole-gene query approach

For some target genes, we used a whole-gene query approach to screen its presence/absence and number in the *Rickettsia* and *Tisiphia* genomes. We used `OrthoFinder v2.5.4` (<https://github.com/davidemms/OrthoFinder>, doi: <https://doi.org/10.1186/s13059-019-1832-y>) to compare the predicted proteins of the `.faa` files against specific queries for `Biotin operon`, `Undecim cluster`, `Virulence factors`, `cif genes`, `Spaid`, `Oscar`, `Pif`, `RIP`, `Octomom`, `APSE` and `dip genes`. The queries used for the target genes listed above are deposited in this GitHub section.

To screen the *cif* genes, please consult theses references for the complete method used: Amoros et al, 2025 (<https://doi.org/10.1371/journal.pgen.1011856>, <https://github.com/julien01A/cif_evolution>).

Here is the command for OrthoFinder:

```
####bash####
orthofinder -f ./genomes_faa/ -t 10 -S diamond

# genomes_faa/ contains the .faa files of the genomes, as well as one or multiple queries of target genes
```

Before to conclude, positive matches were manually inspected using UGENE v52.0 (Okonechnikov et al. (2012), https://doi.org/10.1093/bioinformatics/bts091, https://ugene.net/) and align to the queries with MAFFT to decipher the true and false positives from OrthoFinder.











