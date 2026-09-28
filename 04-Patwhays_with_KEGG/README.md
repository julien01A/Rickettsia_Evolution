# Pathway composition based on KEGG Orthology (KO) numbers

KEGG is a database resource for representation and analysis of biological systems. Dans cette étude, les voies métaboliques, les systèmes de sécrétions et les systèmes de réparation de l'ADN ont été estimé par la prédiction des KO numbers dans les génomes analysés. Pour cela, All genomes were annotated for functions and metabolic pathways on the basis of the KEGG database using anvi’o (v8) 

```
First, we create the `contigs database` for each genome:
# Loop through all .fasta files and create an Anvi'o database (.db) for each genome.
for f in *.fasta; do
    base=$(basename "$f" .fasta)
    echo "Processing $f ..."
    anvi-script-reformat-fasta "$f" --seq-type NT --simplify-names \
        -o "${base}_reformatted.fasta"
    anvi-gen-contigs-database -f "${base}_reformatted.fasta" \
        -o "${base}.db" -n "$base"
done
```

Then, we annotated the `contigs databases` with KOfams (KEGG data):
```
# Copy the KEGG database into the working directory.
scp -r san:/databases/anvio_data/KEGG/ .
# Loop through all .db files and annotate them with KEGG KOfams.
for db in *.db; do
    echo "Processing $db with anvi-run-kegg-kofams..."
    anvi-run-kegg-kofams -c "$db" --kegg-data-dir KEGG \
        --num-threads 12
done
```

### 1. Metabolic pathways

To dévoiler les capacités métaboliques des génomes, nous avons utilisé la commande KEGG module metabolism de anvi’o:
```
# Define the KEGG directory and output file.
KEGG_DIR="KEGG"
output_file="all_metabolism_results.txt"
# Loop through all .db files and estimate metabolism.
for db in *.db; do
    prefix="${db%.db}"
    anvi-estimate-metabolism -c "$db" --kegg-data-dir "$KEGG_DIR" \
        -O "$prefix"
done
# Add the header of the first results file to the final output file.
head -n 1 RafriESF5_modules.txt > "$output_file"
# Loop through all module result files and combine them into one file.
for f in *_modules.txt; do
    tail -n +2 "$f" >> "$output_file"
done
```

### 2. Secretion systems and DNA repair systems 

Genomes were also screened for the presence and copy number of secretion systems and DNA repair systems by exporting functional annotations with anvi-export-functions and filtering for the corresponding KEGG orthologs (KOs).
anvi-export-functions 

Compare the annotations with the DNA repair KO list and create a summary file.

```
# For each database, export the functional annotations, extract unique KO numbers,
# and check whether each DNA repair KO is present or absent.
for db in *.db; do
    base=$(basename "$db" .db)
    anvi-export-functions -c "$db" -o "${base}_functions.txt"
    cut -f 3 "${base}_functions.txt" | grep -E '^K[0-9]{5}$' | sort -u > "${base}_knums.txt"

    echo "=== $base ==="

    # Load the DNA repair KO numbers into an array.
    mapfile -t knumbers < DNArepair.txt

    for k in "${knumbers[@]}"; do
        if grep -qw "$k" "${base}_knums.txt"; then
            echo "$k: present"
        else
            echo "$k: absent"
        fi
    done
    echo
done

# Load the DNA repair KO numbers into an array.
mapfile -t knumbers < DNArepair.txt

(
# Create the header of the presence/absence matrix.
echo -ne "Knumber"
for db in *.db; do
    base=$(basename "$db" .db)
    echo -ne "\t$base"
done
echo

# For each KO number, check its presence in each database and record 1 for present and 0 for absent.
for k in "${knumbers[@]}"; do
    echo -n "$k"
    for db in *.db; do
        base=$(basename "$db" .db)

        # Create the KO number file if it does not already exist.
        if [ ! -f "${base}_knums.txt" ]; then
            anvi-export-functions -c "$db" -o "${base}_functions.txt"
            cut -f 3 "${base}_functions.txt" | grep -E '^K[0-9]{5}$' | sort -u > "${base}_knums.txt"
            rm "${base}_functions.txt"
        fi

        if grep -qw "$k" "${base}_knums.txt"; then
            echo -ne "\t1"
        else
            echo -ne "\t0"
        fi
    done
    echo
done

# Save the final presence/absence matrix.
) > DNArepair_presence_matrix.txt
```
