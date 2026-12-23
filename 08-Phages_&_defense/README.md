# Putative prophages and bacterial defense : Prediction, gene content and structural characterization

## 1. Characterization of putative prophages

### 1.1. Exploratory approach to assess the number and nature of prophages infecting *Rickettsia* and *Tisiphia* genomes

Before this study, as little information existed regarding the presence, structure, or phylogenetic origin of prophages in *Rickettsia* and *Tisiphia*, we undertook a *de novo* exploration. To begin, putative prophage content were assessed using both the `PHAge Search Tool Enhanced Release`, so-called `PHASTER (v.march2026)` (Arndt et al. (2016), <https://doi.org/10.1093/nar/gkw387>, <https://phaster.ca/>) and `PHAge Search Tool with Enhanced Sequence Translation`, so-called `PHASTEST (v.sept2025)` (Wishart et al. (2023), <https://doi.org/10.1093/nar/gkad382>, <https://phastest.ca/>) by submitting the whole genome `.fna` files. Number of predicted prophage regions, length and completeness (whether there were "Intact", "Questionnable" or "Incomplete") were retained.

For further investigations, we then selected a random subset of the "Intact" and "Questionnable" prophages from *Rickettsia* and *Tisiphia* genomes. Putative prophage `.fna` sequences were retrieved and annotated using `prokka v1.14.6` (Seemann (2014), <https://doi.org/10.1093/bioinformatics/btu153>) using the `--kingdom Viruses` option followed by a comparison with the `Virus Remote Homologous Groups database (PHROGS)` (Terzian et al. (2021), <https://doi.org/10.1093/nargab/lqab067>, <https://phrogs.lmge.uca.fr/>):

```bash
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

### 1.2. Screening genomes using established key prophage genes as queries

Once the annotation of each putative prophage sequence was achieved, we found that most of these sequences encoded one or several of these genes: `Major head protein`, `Terminase large subunit`, `Tail assembly protein`, `Tail protein`, `Head-tail joining` and/or `Head-tail adaptor`. These protein were then used to re-screen all the *Rickettsia* and *Tisiphia* genomes, both those previously predicted as "positive" or "negative" by PHASTER and/or PHASTEST, using `OrthoFinder v2.5.4` (Emms & Kelly (2019), <https://doi.org/10.1186/s13059-019-1832-y>, <https://github.com/davidemms/OrthoFinder>):

```bash
####bash####
orthofinder -f ./genomes_faa/ -t 10 -S diamond

# genomes_faa/ contains the .faa files of the genomes, as well as Major_head_queries.fasta, Terminase_large_subunit.fasta, Tail_assembly_protein.fasta, Tail_protein.fasta, Head_tail_joining.fasta and Head_tail_adaptor.fasta
```

For the six phage proteins screened, positive matches were manually inspected using `UGENE v52.0` (Okonechnikov et al. (2012), <https://doi.org/10.1093/bioinformatics/bts091>, <https://ugene.net/>) to decipher the true and false positives. In each genomes, the number of positive and validated corresponding proteins was retrieved. Note that as pseudogenizations and insertions of sequences within ancestral genes are frequent in prophage regions, two outputs of the same protein were counted as a single protein if they were spaced by 5 genes or fewer. After compiling the presence/absence information and the number of proteins per genome, we estimated the number of putative prophage regions based on the architectural proximity of the proteins founded within the genome. To do this, if at least two of the six screened proteins were physically close in the genome (separated by fewer than 20 genes), we counted as one prophage region. We found that this formal number often differed from the PHASTER and PHASTEST predictions; these two tools also provided contradictory information relative to each other, with numerous false-positive regions. However, our OrthoFinder-based screening method successfully retrieved the confidently identified prophage regions previously reported by PHASTER and PHASTEST, and additionally highlighted new prophage regions that were missed by these two tools.

### 1.3. Gene content and other analyses

We then deeply explored each OrthoFinder-based putative prophage region by annotating the region as well as the upstream and downstream regions. To this end, the `.faa` files of the corresponding regions in each complete, or nearly complete, genome were compared against the PHROG database (<https://phrogs.lmge.uca.fr/>). Hypothetical proteins or genes with unknown functions were then deeply analysed with blast using (i) `BLASTp` (<https://blast.ncbi.nlm.nih.gov/Blast.cgi>) against the `NCBI database` (treshold: 70% identity, 70% coverage), and (ii) Blast against the `NCBI Virus` (<https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/>, treshold: score >40) to complete the annotation.

The gene content of each prophage was then characterized, along with its putative length and genomic location. The same methods as those described for RAGE were used for graphical representation and positional analysis relative to replication origins. Please refer to section [07](../07-RAGE) for further details.

## 2. Defence systems and prophage analyses

This workflow identifies bacterial defence systems using `DefenseFinder (v2.0.1)` (Tesson et al. 2022 <https://doi.org/10.1038/s41467-022-30269-9>; <https://github.com/mdmparis/defense-finder>), summarises their distribution across genomes, and investigates their associations with putative prophage abundance.

To characterize the defense repertoires of each genomes, we run DefenseFinder on all predicted proteomes (`.faa` files).

```bash
####bash####
for faa_file in *.faa; do
    echo "Processing $faa_file..."
    defense-finder run "$faa_file"
done
```

Then, we merged individual system tables into a single TSV file:

```bash
####bash####
output="All_systems.tsv"
first=1

for file in *_systems.tsv; do
    [[ "$file" == "$output" || ! -s "$file" ]] && continue

    # Extract the genome identifier
    genome=${file%_systems.tsv}
    genome=${genome%_defense_finder}
    genome=${genome%.faa}

    # Write the header once
    if [ "$first" -eq 1 ]; then
        printf "Genome_prefix\t%s\n" "$(head -n 1 "$file")" > "$output"
        first=0
    fi

    # Append detected systems
    awk -v genome="$genome" 'NR > 1 {print genome "\t" $0}' "$file" >> "$output"
done

echo "Results saved to $output"
```

Statistical associations between defence systems and prophage abundance were then managed. Spearman's rank correlations assessed the associations between the combined abundance of selected defence systems and predicted prophage abundance. Poisson generalized linear models (GLMs) assessed the contribution of individual defence system categories.

```r
####R####
df <- read.delim("defense_finder_test.txt")

defence_types <- c("RM", "MazEF", "SoFIC", "AbiE")

df$Defense_count <- rowSums(df[, defence_types])

# Spearman correlations
cor.test(df$Defense_count, df$predicted_number_phage_Orthofinder,  method = "spearman")
cor.test(df$Defense_count, df$predicted_number_phage_PHASTEST,  method = "spearman")
cor.test(df$Defense_count, df$predicted_number_phage_PHASTER, method = "spearman")

# Poisson GLMs
m1 <- glm(predicted_number_phage_Orthofinder ~ RM + MazEF + SoFIC + AbiE, family = poisson(), data = df)
m2 <- glm(predicted_number_phage_PHASTEST ~ RM + MazEF + SoFIC + AbiE, family = poisson(), data = df)
m3 <- glm(predicted_number_phage_PHASTER ~ RM + MazEF + SoFIC + AbiE, family = poisson(), data = df)
summary(m1)
summary(m2)
summary(m3)
```
```
Spearman's rank correlation rho
data:  df$Defense_count and df$predicted_number_phage_Orthofinder S = 52446, p-value = 1.401e-09
alternative hypothesis: true rho is not equal to 0
sample estimates: rho 0.5823686 

data:  df$Defense_count and df$predicted_number_phage_PHASTEST S = 72792, p-value = 3.349e-05
alternative hypothesis: true rho is not equal to 0
sample estimates: rho 0.4203527 

data:  df$Defense_count and df$predicted_number_phage_PHASTER S = 96384, p-value = 0.02658
alternative hypothesis: true rho is not equal to 0
sample estimates: rho 0.2324904 
      
> summary(m1)
glm(formula = predicted_number_phage_Orthofinder ~ RM + MazEF + SoFIC + AbiE, family = poisson(), data = df)
Coefficients:
            Estimate Std. Error z value Pr(>|z|)    
(Intercept) -1.36406    0.22857  -5.968 2.40e-09 ***
RM           0.37036    0.05327   6.953 3.57e-12 ***
MazEF        0.21285    0.12300   1.730   0.0835 .  
SoFIC       -0.37368    0.43811  -0.853   0.3937    
AbiE         0.86887    0.54800   1.586   0.1128    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
(Dispersion parameter for poisson family taken to be 1)
    Null deviance: 159.389  on 90  degrees of freedom
Residual deviance:  88.547  on 86  degrees of freedom
AIC: 171.77
Number of Fisher Scoring iterations: 6

> summary(m2)
glm(formula = predicted_number_phage_PHASTEST ~ RM + MazEF + SoFIC + AbiE, family = poisson(), data = df)
Coefficients:
            Estimate Std. Error z value Pr(>|z|)    
(Intercept) -0.91789    0.19251  -4.768 1.86e-06 ***
RM           0.22710    0.05744   3.954 7.70e-05 ***
MazEF        0.20894    0.13289   1.572    0.116    
SoFIC       -0.95307    0.64209  -1.484    0.138    
AbiE         0.93548    0.59434   1.574    0.115    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
(Dispersion parameter for poisson family taken to be 1)
    Null deviance: 149.18  on 90  degrees of freedom
Residual deviance: 117.99  on 86  degrees of freedom
AIC: 202.22
Number of Fisher Scoring iterations: 6

> summary(m3)
glm(formula = predicted_number_phage_PHASTER ~ RM + MazEF + SoFIC + AbiE, family = poisson(), data = df)
Coefficients:
            Estimate Std. Error z value Pr(>|z|)    
(Intercept)  1.09604    0.07276  15.064  < 2e-16 ***
RM           0.18153    0.02610   6.955 3.52e-12 ***
MazEF       -0.11615    0.07137  -1.627   0.1036    
SoFIC       -0.35671    0.17403  -2.050   0.0404 *  
AbiE        -0.36966    0.50771  -0.728   0.4666    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
(Dispersion parameter for poisson family taken to be 1)
    Null deviance: 406.32  on 90  degrees of freedom
Residual deviance: 356.42  on 86  degrees of freedom
AIC: 604.48
Number of Fisher Scoring iterations: 5
```
