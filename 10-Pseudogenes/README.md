# Pseudogene identification and quantification

Pseudogenes were identified and quantified in each genome using `PseudoFinder v1.1.0` (Syberg-Olsen et al. 2022, <https://doi.org/10.1093/molbev/msac153>; <https://github.com/filip-husnik/pseudofinder>). The objective of this analysis was to estimate the number and proportion of pseudogenes in each genome and to quantify the genomic regions associated with intact genes, pseudogenes, intergenic sequences, etc. The analysis was performed using the `.gbk` and `.faa` files generated for each genome by `Prokka` (see section 02 of this GitHub page). Two additional tools, `BLAST v2.16.0+` (https://blast.ncbi.nlm.nih.gov/Blast.cgi, Altschul et al. (1990), <https://doi.org/10.1016/S0022-2836(05)80360-2>) and `SeqKit v2.1.0` (Shen et al. 2016, <https://doi.org/10.1371/journal.pone.0163962>; <https://github.com/shenwei356/seqkit>), were also required for the analysis.

Before running PseudoFinder, the `.gbk` files were standardized to avoid problems caused by possible non-standard date formats in their headers:
```bash
####bash####
mkdir -p gbk_fixed
# Standardize month names in GenBank headers.
for GBK in gbk/*.gbk; do
    NAME=$(basename "$GBK")
    sed -e 's/JANV/JAN/g' -e 's/JANUARY/JAN/g' -e 's/JUNAURY/JAN/g' -e 's/FEVR/FEB/g' -e 's/FEBRUARY/FEB/g' -e 's/FEVRIER/FEB/g' -e 's/MARS/MAR/g' -e 's/MARCH/MAR/g' -e 's/AVR/APR/g' -e 's/APRIL/APR/g' -e 's/AVRIL/APR/g' -e 's/JUIN/JUN/g' -e 's/JUNE/JUN/g' -e 's/JUIL/JUL/g' -e 's/JULY/JUL/g' -e 's/AOUT/AUG/g' -e 's/AUGUST/AUG/g' -e 's/SEPT/SEP/g' -e 's/SEPTEMBER/SEP/g' -e 's/OCTOBER/OCT/g' -e 's/NOVEMBER/NOV/g' -e 's/DEC\./DEC/g' -e 's/DECEMBER/DEC/g' "$GBK" > "gbk_fixed/$NAME"
done
```

PseudoFinder was then run independently for each genome using the `pseudofinder.py` command:
```bash
####bash####
# Create the final summary table and define its column names.
FINAL_OUT="summary_all_genomes.tsv"
echo -e "Genome\tPseudogenes_total\tIntact_genes\tTotal_genes\tPercent_pseudogenes\tCoding_functional_bp\tPseudogene_bp\tIntergenic_bp" > "$FINAL_OUT"

# Process each corrected GenBank file independently.
for GBK in gbk_fixed/*.gbk; do
    # Extract the genome name and define the prefix for PseudoFinder output files
    NAME=$(basename "$GBK" .gbk)
    PREFIX="${NAME}_pseudofinder_results"
    echo "Processing $NAME ..."
    # Create a protein BLAST database from the corresponding protein FASTA file
    makeblastdb -in faa/"$NAME".faa -dbtype prot -parse_seqids
    # Run PseudoFinder to identify pseudogenes in the genome
    /usr/local/bioinfo/Miniforge3-24.9.2-0/envs/pseudofinder-1.1.0/bin/python /usr/local/bioinfo/pseudofinder-1.1.0/pseudofinder.py annotate -g "$GBK" -db faa/"$NAME".faa -op "$PREFIX"

    # Extract the number of predicted pseudogenes and intact genes from the PseudoFinder log file
    LOG="${PREFIX}_log.txt"
    PSEUDO=$(grep "Pseudogenes (total)" "$LOG" | awk -F'\t' '{print $2}')
    INTACT=$(grep "Intact genes:" "$LOG" | awk -F'\t' '{print $2}')

    # Calculate the total number of genes and the percentage of predicted pseudogenes
    TOTAL=$((PSEUDO + INTACT))
    PCT=$(awk -v p="$PSEUDO" -v t="$TOTAL" 'BEGIN {if (t>0) printf "%.2f", (p/t)*100; else print "NA"}')

    # Define a function to calculate the total sequence length (bp) using SeqKit.
    get_sum_len () {
        seqkit stats -T "$1" | awk 'NR==2 {print $5}'
    }

    # Calculate the total length of intact genes, pseudogenes, and intergenic regions
    FUNC_LEN=$(get_sum_len "${PREFIX}_intact.ffn")
    PSEUDO_LEN=$(get_sum_len "${PREFIX}_pseudos.fasta")
    INTER_LEN=$(get_sum_len "${PREFIX}_intergenic.fasta")

    # Add the results for the current genome to the final summary table
    echo -e "${NAME}\t${PSEUDO}\t${INTACT}\t${TOTAL}\t${PCT}\t${FUNC_LEN}\t${PSEUDO_LEN}\t${INTER_LEN}" >> "$FINAL_OUT"

done

# Display the name of the final output file when the analysis is complete.
echo "Done -> $FINAL_OUT"
```

Information for each genome is provided in a `Supplementary Data 3` available online and associated with this study.
