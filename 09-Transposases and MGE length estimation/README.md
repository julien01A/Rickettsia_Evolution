# Identification and quantification of insertion sequences (IS) and estimation of total mobile genetic element (MGE) content

## 1. Identification and quantification of IS-associated transposases

IS were identified in the .fna genome files using `ISEScan` (v1.7.2.3) (Xie & Tang, 2017; <https://doi.org/10.1093/bioinformatics/btx433>; <https://github.com/xiezhq/ISEScan>) with the `isescan.py` command:

```bash
####bash####
# Loop through all .fna genome files to identify IS
for genome in *.fna; do
    base=$(basename "$genome" .fna)
    isescan.py --seqfile "$genome" --output "results_$base"
done
```

The quantitative summary of all the IS families identified across the analyzed genomes is provided in the `IS_family_matrix.txt` file. Additional information is provided in a supplementary table associated with this study.

## 2.  Estimation of the total genomic length occupied by MGEs

For each genome, the total genomic length occupied by MGEs was estimated by summing the cumulative lengths of `IS-associated transposases`, `plasmids`, `RAGE` and `RAGE-like islands`, and `putative prophages`, while accounting for overlaps between these nest elements to avoid double-counting and artificially inflating their estimated contribution to genome size. To this end, the genomic coordinates of `IS` were compared with those of `RAGE` and `RAGE-like islands`, `putative prophages`, and `plasmids`. The lengths of `IS` located within these elements were subtracted from the cumulative `IS length` used to estimate the total genomic length occupied by MGEs. Similarly, the lengths of `RAGE` and `RAGE-like islands` located on `plasmids` were subtracted from their cumulative length, as these regions were already accounted for in the total `plasmid length`.
