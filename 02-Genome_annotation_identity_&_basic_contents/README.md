# Genome annotation, identity and first step analyses

The two new *Rickettsia* and *Tisiphia* genome strains, R-Av and T-Av, as well as all assembled genomes from public databases (see Supplementary Table), were subjected to initial analyses to obtain genome metrics, annotations, and identities.

### Genome annotation

We put the `.fasta` (or `.fna`) of each assembled genome in a directory. Then, they were annotated using `Prokka (v1.14.6)` (doi: <https://doi.org/10.1093/bioinformatics/btu153>) with the following command:

```
#### bash ####
prokka $ech-genome.fasta --locustag $ech --prefix $ech --outdir Prokka-$ech --rfam --compliant --cpus 20
```

For each genome, Prokka produces a set of useful subfiles for further analyses (see the following sections) such as: `.ffn` (list of genes with nucleotide sequence), `.faa` (list of genes with amino acid sequences), or the `.gbk` (complete genome annotation with gene positions, directions, intergenic regions, tRNA regions, etc.).

### Completeness evaluation of genomes

The completeness (in %), number of contigs, and total length (in bp) of each genome in `.fna` format were measured using `BUSCO (v5.3.2)` (doi: <https://github.com/metashot/busco>) and the `rickettsiales_odb10` database. After running, informations were summarized in a CSV file called "busco_summary.csv" which contains one line per genome :

```
#### bash ####
#!/bin/bash
echo "Genome,Completeness(%),Num_Contigs,Total_Length(bp)" > busco_summary.csv # initialize CSV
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

### Determining the ANI and AAI

To determine the ANI of genomes, we perform an "all-vs-all" genome comparison using `fastANI (v.1.33)` (<https://github.com/ParBLiSS/FastANI>). All the genomes are in `.fna` format. The script is as follow:

```
#### bash ####
# create a list of the genomes
ls ./*.fna > Rick_genomes_list.txt
# run fastANI on this list
fastANI --ql Rick_genomes_list.txt --rl Rick_genomes_list.txt -o Rick_genomes_result_ani.txt -t 15
```

Then, we only keep genome comparison with ANI ≥ 95%:

```
#### bash ####
awk '$3 >= 95 && $1 != $2 {print}' Rick_genomes_result_ani.txt | sed 's|./||g; s|\.fna||g' > Rick_genomes_result_ani_95.txt
```

For AAI, we used `EzAAI (v.1.2.4)` (doi: <https://doi.org/10.1007/s12275-021-1154-0>, <https://github.com/endixk/ezaai>). We started from the predicted protein files `.faa` of each genomes determined with prokka (see above). The `.faa` files of each genome were placed in a folder called "Genomes_EZAAI_Rick/":

```
#### bash ####
# produce the db for each genome (in a loop)
for f in ./Genomes_EZAAI_Rick/*.faa; do
name="$(basename "${f%.faa}")"
ezaai convert -i "$f" -s prot -o "./db_EZAAI_Rick/${name}_db"
done
# calculations
ezaai calculate -i db_EZAAI_Rick/ -j db_EZAAI_Rick/ -o EZAAI_Rick_matrix_v1.txt -t 4
# reformate the matrix into a one vs one genome analysis dataframe
awk 'NR==1{for(i=2;i<=NF;i++)c[i]=$i;next}{for(i=2;i<=NF;i++)if($1!=c[i]){v=$i;gsub(/\./,",",v);print $1"\t"c[i]"\t"v}}' EZAAI_Rick_matrix_v1_matrix.txt > EZAAI_Rick_matrix_v1_racc_noDiag.txt
```

Then, we only keep genome comparison with AAI > 65%:

```
#### bash ####
awk '$3 > 65 && $1 != $2 {print}' EZAAI_Rick_matrix_v1_racc_noDiag.txt | sed 's|./||g; s|\.fna||g' > Rick_genomes_result_aai_65.txt
```


With compareM:

```
#### bash ####
comparem aai_wf --proteins --cpus 8 faa/ results/
# reformate the matrix into a one vs one genome analysis dataframe
awk 'NR>1 {print $1 "\t" $3 "\t" $6}' results/aai/aai_summary.tsv > results/aai/aai_summary_racc.txt
```

Then, we only keep genome comparison with AAI > 65%:

```
awk '$3 > 66' results/aai/aai_summary_racc.txt > results/aai/aai_summary_65.txt
```
