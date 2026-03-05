# Putative prophages: phage-related regions

### Prediction, gene content and structural characterization

Before this study, as little information existed regarding the presence, structure, or phylogenetic origin of prophages in *Rickettsia* and *Tisiphia*, we undertook a *de novo* exploration. To begin, putative prophage content were assessed using both the `PHAge Search Tool Enhanced Release`, so-called `PHASTER (v.march2026)` (Arndt et al. (2016), <https://doi.org/10.1093/nar/gkw387>, <https://phaster.ca/>) and `PHAge Search Tool with Enhanced Sequence Translation`, so-called `PHASTEST (v.sept2025)` (Wishart et al. (2023), <https://doi.org/10.1093/nar/gkad382>, <https://phastest.ca/>). The `.fna` files of each genomes were submitted on `PHASTER` and `PHASTEST`. Number of predicted prophage regions, length and completeness (Intact, Questionnable or Incomplete) were retained.

For further investigations, we then selected a random subset of the "Intact" and "Questionnable" prophages from complete, or nearly complete, circularized *Rickettsia* and *Tisiphia* genomes. Putative prophage `.fna` sequences were retrieved and annotated using `prokka v1.14.6` (Seemann (2014), <https://doi.org/10.1093/bioinformatics/btu153>) using the `--kingdom Viruses` option followed by a comparison with the `Virus Remote Homologous Groups database (PHROGS)` (Terzian et al. (2021), <https://doi.org/10.1093/nargab/lqab067>, <https://phrogs.lmge.uca.fr/>):

```
####bash####
# download the PHROG database (https://phrogs.lmge.uca.fr/), decompress it, and combine all the proteins into a single file.
tar -xvzf FAA_phrog.tar.gz
cat FAA_phrog/*.faa > phrog_all.faa
# use diamond (v.2.0.9) to create the database
diamond makedb --in phrog_all.faa -d phrog_all
# annotate with prokka
for f in *.fna; do
    sample=$(basename "$f" .fna)
    echo "=== PROKKA : $sample ==="
    prokka --kingdom Viruses --outdir prokka_${sample} --prefix ${sample} $f
done
# Iterates over all Prokka output directories and runs DIAMOND BLASTp to compare each sample’s protein file against the PHROG database, saving the best hit for each protein.
PHROG_DB="phrog_all"  # phrog_all.dmnd
for dir in prokka_*; do
    if [ -d "$dir" ]; then
        sample=$(basename "$dir" | sed 's/^prokka_//')
        faa_file="${dir}/${sample}.faa"
        if [ -f "$faa_file" ]; then
            echo "=== PHROG : $sample ==="
            diamond blastp -d $PHROG_DB -q $faa_file -o ${dir}/${sample}_phrog_hits.tab --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle --max-target-seqs 1 --evalue 1e-5
        else
            echo "!!! No FAA file found for $sample"
        fi
    fi
done
# Iterates over Prokka output directories and updates each GFF file by replacing “hypothetical protein” annotations with the corresponding best PHROG hit from the DIAMOND results
for dir in prokka_*; do
    if [ -d "$dir" ]; then
        sample="${dir#prokka_}"
        gff_file="${dir}/${sample}.gff"
        hits_file="${dir}/${sample}_phrog_hits.tab"
        out_file="${dir}/${sample}_phrog_annot.gff"
        if [ ! -f "$gff_file" ] || [ ! -f "$hits_file" ]; then
            echo "!!! Missing files for $sample."
            continue
        fi
        echo "=== Fusion Prokka + PHROG : $sample ==="
        while IFS= read -r line; do
            if [[ "$line" == \#* ]]; then
                echo "$line"
                continue
            fi
            prot_id=$(echo "$line" | awk -F'\t' '{print $9}' | grep -o "ID=[^;]*" | cut -d'=' -f2)
            if [[ -n "$prot_id" && "$line" == *"hypothetical protein"* ]]; then
                new_annot=$(grep -P "^${prot_id}\t" "$hits_file" | head -n 1 | cut -f13-)
                if [[ -n "$new_annot" ]]; then
                    line=$(echo "$line" | sed "s/hypothetical protein/${new_annot}/")
                fi
            fi
            echo "$line"
        done < "$gff_file" > "$out_file"
    fi
done
```

Hypothetical proteins or genes with unknown functions were compared using `BLASTp` (<https://blast.ncbi.nlm.nih.gov/Blast.cgi>) against the `NCBI database` to complete the annotation. 

Once the annotation of each putative prophage sequence was achieved, we found that most of these sequences encoded one or several of these genes: `Major head protein`, `Terminase large subunit`, `Tail assembly protein`, `Tail protein`, `Head-tail joining` and/or `Head-tail adaptor`. These protein were then used to screen the *Rickettsia* and *Tisiphia* genomes using `OrthoFinder v2.5.4` (Emms & Kelly (2019), <https://doi.org/10.1186/s13059-019-1832-y>, <https://github.com/davidemms/OrthoFinder>):

```
####bash####
orthofinder -f ./genomes_faa/ -t 10 -S diamond

# genomes_faa/ contains the .faa files of the genomes, as well as Major_head_queries.fasta, Terminase_large_subunit.fasta, Tail_assembly_protein.fasta, Tail_protein.fasta, Head_tail_joining.fasta and Head_tail_adaptor.fasta
```

Each positive matches with the six phage proteins screened were manually inspected using `UGENE v52.0` (Okonechnikov et al. (2012), <https://doi.org/10.1093/bioinformatics/bts091>, <https://ugene.net/>) to decipher the true and false positives. The number of corresponding proteins was retrieved based on the number of true positive matches (as pseudogenizations and insertions of sequences within ancestral genes are frequent in prophage regions, two outputs of the same protein were counted as a single protein if they were spaced by 5 genes or fewer). After compiling the presence/absence information and the number of proteins per genome, we estimated the number of putative prophage regions based on the architectural proximity of proteins within the genome. To do this, if at least two of the six screened proteins were physically close in the genome (separated by fewer than 20 genes), we counted one prophage region.

For positive matches of the `Major head protein` (the most common protein shared by putative prophages), we further investigated by retrieving the 50,000-nt nucleotide regions upstream and downstream of the newly identified major head proteins in their respective genomes. The retrieved regions were subsequently annotated using the method described above where we identified the key phage components and a putative prophage length.

