# Pathway composition based on KO numbers

`KEGG` (<https://www.kegg.jp/kegg/>; Kanehisa et al. 2024, <https://doi.org/10.1093/nar/gkae909>) is a database resource for the representation and analysis of biological systems. In this study, metabolic pathways, secretion systems, and DNA repair systems were assessed by predicting **KEGG Orthology (KO)** numbers in the analyzed genomes. All genomes were functionally annotated based on the KEGG database using `anvi’o` (v8) (<https://anvio.org/>, Eren et al. 2021, <https://doi.org/10.1038/s41564-020-00834-3>).

First, a `contigs database` was created for each genome using the `anvi-gen-contigs-database` command:
```bash
####bash####
# Loop through all .fasta files and create an anvi'o database (.db) for each genome
for f in *.fasta; do
    base=$(basename "$f" .fasta)
    echo "Processing $f ..."
    anvi-script-reformat-fasta "$f" --seq-type NT --simplify-names -o "${base}_reformatted.fasta"
    anvi-gen-contigs-database -f "${base}_reformatted.fasta" -o "${base}.db" -n "$base"
done
```

Then, the `contigs databases` were annotated with `KOfams` using the `anvi-run-kegg-kofams` command:
```bash
####bash####
# Copy the KEGG database into the working directory
scp -r san:/databases/anvio_data/KEGG/ .
# Loop through all .db files and annotate them with KEGG KOfams
for db in *.db; do
    echo "Processing $db with anvi-run-kegg-kofams..."
    anvi-run-kegg-kofams -c "$db" --kegg-data-dir KEGG --num-threads 12
done
```

### 1. Metabolic pathways

To characterize the metabolic potential encoded by each genome, KEGG-based metabolic pathways and modules were reconstructed using the `anvi-estimate-metabolism` command in anvi’o:
```bash
####bash####
# Define the output file
output_file="FULL_v2_metabolism_results.txt"
# Loop through all .db files and estimate metabolism
for db in *.db; do
    prefix="${db%.db}"
    anvi-estimate-metabolism -c "$db" --kegg-data-dir KEGG -O "$prefix"
done
# Add the header of the first results file to the final output file (here, RafriESF5 was the first genome alphabetically: Rickettsia africae str. ESF-5)
head -n 1 RafriESF5_modules.txt > "$output_file"
# Loop through all module result files and combine them into one file
for f in *_modules.txt; do
    tail -n +2 "$f" >> "$output_file"
done
```

The raw output file, `FULL_v2_metabolism_results.txt`, is available on this GitHub repository.

### 2. Secretion systems and DNA repair systems 

Genomes were also screened for the presence and copy number of specific genes by exporting functional annotations with `anvi-export-functions` and searching for the corresponding KO numbers. This analysis was performed for genes associated with **secretion systems** and **DNA repair systems**. For both functional categories, KO numbers of interest were defined using two curated lists, `Secretion.txt` and `DNArepair.txt`, for secretion systems and DNA repair systems, respectively. Additional information on the selected KO numbers and their associated functions is provided in the corresponding “details” files. All these files are available in this GitHub repository.

Below, we describe the procedure used to identify and quantify KO numbers associated with DNA repair systems. The same procedure was applied to secretion systems.

The KOfam annotations of each genome were compared with the list of DNA repair-associated KO numbers provided in `DNArepair.txt`, and a summary matrix reporting the copy number of each KO in each genome was generated:
```bash
####bash####
# Load the DNA repair KO numbers into an array.
mapfile -t knumbers < DNArepair.txt

# For each contigs database, export the functional annotations and extract all KO numbers.
for db in *.db; do
    base=$(basename "$db" .db)
    anvi-export-functions -c "$db" -o "${base}_functions.txt"
    # Keep all KO numbers, including duplicated KOs.
    cut -f 3 "${base}_functions.txt" | grep -E '^K[0-9]{5}$' > "${base}_knums.txt"
    rm "${base}_functions.txt"
done

# Create the DNA repair KO copy-number matrix.
(
    # Create the header with one column per genome.
    echo -ne "Knumber"
    for db in *.db; do
        base=$(basename "$db" .db)
        echo -ne "\t$base"
    done
    echo
    # Count the number of copies of each KO in each genome.
    for k in "${knumbers[@]}"; do
        echo -n "$k"
        for db in *.db; do
            base=$(basename "$db" .db)
            count=$(grep -cw "$k" "${base}_knums.txt")
            echo -ne "\t$count"
        done
        echo
    done
) > DNArepair_copy_number_matrix_complete.txt
```

The raw output files, `DNArepair_copy_number_matrix_complete.txt` and its equivalent for secretion systems, `Secretion_copy_number_matrix_complete.txt`, are available in this GitHub repository.
