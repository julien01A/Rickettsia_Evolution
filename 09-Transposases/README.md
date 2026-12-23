# Identification and quantification of insertion sequence (IS)-associated transposases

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
