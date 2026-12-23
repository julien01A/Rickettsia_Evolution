1. ASSEMBLING
  
## 2. Genome coverage

Genome sequencing depth was estimated by mapping Oxford Nanopore reads (SRA accession: `ERR15747838`; <https://www.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=ERR15747838&display=metadata>) against the assembled *Rickettsia* R-Cv genome using `Minimap2 (v.2.24)` (Li, 2018, <https://doi.org/10.1093/bioinformatics/bty191>, <https://github.com/lh3/minimap2>) and `samtools (v.1.9)` (<https://github.com/samtools/samtools>).

### 2.1. Read mapping

Nanopore reads were aligned against the reference genome `R-Cv.fna`. Unmapped reads, secondary and supplementary alignments, and alignments with a mapping quality below 20 were excluded.

```bash
####bash####
# Input files
REF="R-Cv.fna"
READS="ERR15747838.fastq.gz"
PREFIX="ERR15747838_Rickettsia"

# Map reads and generate a sorted BAM file
minimap2 -ax map-ont -t 10 --secondary=no "$REF" "$READS" | samtools view -u -F 2308 -q 20 - | samtools sort -@ 3 -m 2G -o "${PREFIX}.sorted.bam" -

# Index the BAM file
samtools index "${PREFIX}.sorted.bam"

# Generate mapping statistics
samtools flagstat "${PREFIX}.sorted.bam" > "${PREFIX}.flagstat.txt"
```

### 2.2. Mean genome coverage

Mean sequencing depth was calculated across all nucleotide positions, including uncovered positions (-aa).

```bash
####bash####
samtools depth -aa "${PREFIX}.sorted.bam" | awk '{sum += $3} END {if (NR > 0) print "Mean coverage:", sum/NR, "x"}'
```
```
Mean coverage: 100.9 x
```

### 2.3. Mean coverage per contig

Mean sequencing depth was calculated independently for each contig by dividing the cumulative read depth by the contig length.

```bash
####bash####
samtools depth -aa "${PREFIX}.sorted.bam" | \
awk 'BEGIN {OFS="\t"; print "Contig","Length","Mean_depth"} {sum[$1]+=$3; len[$1]++}
END {for(c in sum) print c,len[c],sum[c]/len[c]}' > coverage_per_contig.tsv
```
```
Contig  Length   Mean_depth
R-Cv_2  77048    36.1682
R-Cv_3  43186    22.923
R-Cv_1  1521618  106.391
```

Each contig was subsequently analyzed individually using the NCBI `BLASTn` web interface (<https://blast.ncbi.nlm.nih.gov/Blast.cgi>). The linear contigs `R-Cv_1` and `R-Cv_3` showed sequence similarity to chromosomal sequences, whereas the circular contig `R-Cv_2` showed similarity to plasmid sequences. However, the substantial difference in mean sequencing depth between `R-Cv_1` (106.39X) and `R-Cv_3` (22.92X) warrants consideration of the possibility that `R-Cv_3` may represent an independent extrachromosomal element.

## 3. Quality check

Quality and multiple statistics were accessed using `miComplete (v1.1.1)` (<https://pypi.org/project/micomplete/>, doi: <https://doi.org/10.1093/bioinformatics/btz664>) and `BUSCO (v5.3.2)` (<https://github.com/metashot/busco>, doi: <https://doi.org/10.1093/molbev/msab199>) (see the next setion of the GitHub for BUSCO).

```bash
####bash####
miComplete set.tab --hmms Bact105 #set.tab a tabular separated file containing per line both a path to the Rickettsia genome and the type (here fna)
```

## 4. Genome visualization
The *Rickettsia* R-Cv genome representations was then performed using the `Proksee` online tool (<https://proksee.ca/>, doi: <https://doi.org/10.1093/nar/gkad326>).


