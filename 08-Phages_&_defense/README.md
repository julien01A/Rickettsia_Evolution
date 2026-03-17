# Putative prophages and bacterial defense : Prediction, gene content and structural characterization

### 1. Exploratory approach to assess the number and nature of prophages infecting *Rickettsia* and *Tisiphia* genomes

Before this study, as little information existed regarding the presence, structure, or phylogenetic origin of prophages in *Rickettsia* and *Tisiphia*, we undertook a *de novo* exploration. To begin, putative prophage content were assessed using both the `PHAge Search Tool Enhanced Release`, so-called `PHASTER (v.march2026)` (Arndt et al. (2016), <https://doi.org/10.1093/nar/gkw387>, <https://phaster.ca/>) and `PHAge Search Tool with Enhanced Sequence Translation`, so-called `PHASTEST (v.sept2025)` (Wishart et al. (2023), <https://doi.org/10.1093/nar/gkad382>, <https://phastest.ca/>) by submitting the whole genome `.fna` files. Number of predicted prophage regions, length and completeness (whether there were "Intact", "Questionnable" or "Incomplete") were retained.

For further investigations, we then selected a random subset of the "Intact" and "Questionnable" prophages from *Rickettsia* and *Tisiphia* genomes. Putative prophage `.fna` sequences were retrieved and annotated using `prokka v1.14.6` (Seemann (2014), <https://doi.org/10.1093/bioinformatics/btu153>) using the `--kingdom Viruses` option followed by a comparison with the `Virus Remote Homologous Groups database (PHROGS)` (Terzian et al. (2021), <https://doi.org/10.1093/nargab/lqab067>, <https://phrogs.lmge.uca.fr/>):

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

### 2. Screening genomes using established key prophage genes as queries

Once the annotation of each putative prophage sequence was achieved, we found that most of these sequences encoded one or several of these genes: `Major head protein`, `Terminase large subunit`, `Tail assembly protein`, `Tail protein`, `Head-tail joining` and/or `Head-tail adaptor`. These protein were then used to re-screen all the *Rickettsia* and *Tisiphia* genomes, both those previously predicted as "positive" or "negative" by PHASTER and/or PHASTEST, using `OrthoFinder v2.5.4` (Emms & Kelly (2019), <https://doi.org/10.1186/s13059-019-1832-y>, <https://github.com/davidemms/OrthoFinder>):

```
####bash####
orthofinder -f ./genomes_faa/ -t 10 -S diamond

# genomes_faa/ contains the .faa files of the genomes, as well as Major_head_queries.fasta, Terminase_large_subunit.fasta, Tail_assembly_protein.fasta, Tail_protein.fasta, Head_tail_joining.fasta and Head_tail_adaptor.fasta
```

For the six phage proteins screened, positive matches were manually inspected using `UGENE v52.0` (Okonechnikov et al. (2012), <https://doi.org/10.1093/bioinformatics/bts091>, <https://ugene.net/>) to decipher the true and false positives. In each genomes, the number of positive and validated corresponding proteins was retrieved. Note that as pseudogenizations and insertions of sequences within ancestral genes are frequent in prophage regions, two outputs of the same protein were counted as a single protein if they were spaced by 5 genes or fewer. After compiling the presence/absence information and the number of proteins per genome, we estimated the number of putative prophage regions based on the architectural proximity of the proteins founded within the genome. To do this, if at least two of the six screened proteins were physically close in the genome (separated by fewer than 20 genes), we counted as one prophage region. We found that this formal number often differed from the PHASTER and PHASTEST predictions; these two tools also provided contradictory information relative to each other, with numerous false-positive regions. However, our OrthoFinder-based screening method successfully retrieved the confidently identified prophage regions previously reported by PHASTER and PHASTEST, and additionally highlighted new prophage regions that were missed by these two tools.

### 3. Gene content

We then deeply explored each OrthoFinder-based putative prophage region by annotating the region as well as the upstream and downstream regions. To this end, the `.faa` files of the corresponding regions in each complete, or nearly complete, genome were compared against the PHROG database (<https://phrogs.lmge.uca.fr/>). Hypothetical proteins or genes with unknown functions were then deeply analysed with blast using (i) `BLASTp` (<https://blast.ncbi.nlm.nih.gov/Blast.cgi>) against the `NCBI database` (treshold: 70% identityn 70% coverage), and (ii) Blast against the `NCBI Virus` (<https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/>, treshold: score >80) to complete the annotation.


