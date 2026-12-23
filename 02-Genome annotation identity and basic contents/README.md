# Genome annotation, identity and first step analyses

The new *Rickettsia* R-Cv genome as well as all assembled genomes from public databases (see `Supplementary Data 1`), were subjected to initial analyses to obtain genome metrics, annotations, and identities.

## 1. Genome annotation

We put the `.fasta` (or `.fna`) of each assembled genome in a directory. Then, they were annotated using `Prokka (v1.14.6)` (Seemann (2014), <https://doi.org/10.1093/bioinformatics/btu153>) with the following command:

```bash
#### bash ####
prokka $ech-genome.fasta --locustag $ech --prefix $ech --outdir Prokka-$ech --rfam --compliant --cpus 20
```

For each genome, Prokka produces a set of useful subfiles for further analyses (see the following sections) such as: `.ffn` (list of genes with nucleotide sequence), `.faa` (list of genes with amino acid sequences), or the `.gbk` (complete genome annotation with gene positions, directions, intergenic regions, tRNA regions, etc.).

## 2. Completeness evaluation of genomes

The completeness (in %), number of contigs, and total length (in bp) of each genome in `.fna` format were measured using `BUSCO (v5.3.2)` (<https://github.com/metashot/busco>, doi: <https://doi.org/10.1093/molbev/msab199>) and the `rickettsiales_odb10` database. After running, informations were summarized in a CSV file called "busco_summary.csv" which contains one line per genome :

```bash
#### bash ####
#!/bin/bash
echo "Genome,Completeness(%),Num_Contigs,Total_Length(bp)" > busco_summary.csv
for fna in *.fna; do
    genome=${fna%.fna}
    busco_output=${genome}_BUSCO
    echo "Running BUSCO for $genome"
    # run BUSCO
    busco -i "$fna" -o "$busco_output" -l rickettsiales_odb10 -m genome --cpu 10 --force
    # get summary file
    summary=$(ls "$busco_output"/short_summary*.txt | head -n1)
    # extract completeness (C:%), number of contigs, and total length
    completeness=$(grep "C:" "$summary" | head -n1 | grep -oE '[0-9]+\.[0-9]+' | head -n1)
    num_contigs=$(grep -i "Number of contigs" "$summary" | awk '{print $1}')
    total_length=$(grep -i "Total length" "$summary" | awk '{print $1}')
    echo "$genome,${completeness:-NA},${num_contigs:-NA},${total_length:-NA}" >> busco_summary.csv
done
```

## 3. Determining the ANI and AAI

### 3.1. ANI

To determine the ANI of genomes, we perform an "all-vs-all" genome comparison using `fastANI (v.1.33)` (<https://github.com/ParBLiSS/FastANI>). All the genomes are in `.fna` format. The script is as follow:

```bash
#### bash ####
# create a list of the genomes
ls ./*.fna > Rick_genomes_list.txt
# run fastANI on this list
fastANI --ql Rick_genomes_list.txt --rl Rick_genomes_list.txt -o Rick_genomes_result_ani.txt -t 15
```

Then, we only keep genome comparison with ANI≥95%:

```bash
#### bash ####
awk '$3 >= 95 && $1 != $2 {print}' Rick_genomes_result_ani.txt | sed 's|./||g; s|\.fna||g' > Rick_genomes_result_ani_95.txt
```

### 3.2. AAI

For AAI, we used the `aai.rb` script from `Enveomics Collection` (<https://github.com/lmrodriguezr/enveomics.git>) performing an "all-vs-all" ("Two-way") genome comparison. All the genomes are in `.faa` format predicted by `Prokka` (see above). We download the `Enveomics Collection` files, and used `ruby (v.4.0.1)` (<https://github.com/ruby/ruby>) and `blast (v.2.16.0+)` (Altschul et al. (1990), <https://doi.org/10.1016/S0022-2836(05)80360-2>, <https://github.com/blast-io/blast>) to run the `aai.rb` script:


```bash
#### bash ####
git clone https://github.com/lmrodriguezr/enveomics.git

faa_dir="faa_AAI"
output="aai_enveomics_results.tsv"
echo -e "Genome1\tGenome2\tAAI" > "$output"
export BLAST_NUM_THREADS=2
MAX_JOBS=30
job_count=0
for f1 in "$faa_dir"/*.faa; do
  for f2 in "$faa_dir"/*.faa; do
    [[ "$f1" < "$f2" ]] || continue

    {
      aai_val=$(ruby enveomics/Scripts/aai.rb -1 "$f1" -2 "$f2" | awk '/Two-way AAI/ {gsub("%","",$5); print $5}')
      printf "%s\t%s\t%s\n" "$(basename "$f1")" "$(basename "$f2")" "$aai_val" >> "$output"
    } &
    ((++job_count % MAX_JOBS == 0)) && wait
  done
done
wait

# with faa_dir/ a repository containing all the .faa genome files to analyze
```

Then, we only keep genome comparison with AAI>65%:

```bash
#### bash ####
awk -F'\t' 'NR==1 || $3 > 65' aai_enveomics_results.tsv > aai_enveomics_results_AAIgt65.tsv
```

The Fruchterman–Reingold networks for ANI≥95% and AAI>65% were then represented with `Gephi v.0.10` (<https://gephi.org/>).
