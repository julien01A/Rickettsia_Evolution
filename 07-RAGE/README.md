# Rickettsiales Associated Genetic Elements (RAGEs): Identification, prevalence, structure, evolution and genomic ecology

The RAGE content of each genome was assessed by comparing `.faa` and `.gbk` files using `OrthoFinder v2.5.4` (<https://github.com/davidemms/OrthoFinder>, doi: <https://doi.org/10.1186/s13059-019-1832-y>) against the “RAGE” database developed in Amoros et al. (2025) (<https://doi.org/10.1371/journal.pgen.1011856>, see the supplementary table 6 associated). Orthogroup analysis allowed a major initial screening and the identification of RAGE regions *sensu largo* by detecting the main RAGE core genes (F-T4SS *Tra* genes, Ti-T4SS *Tra* genes, and associated genes) and their genomic localization. Genes without matches within (or near) the identified *sensu largo* RAGE regions were subsequently analyzed using BlastP (https://blast.ncbi.nlm.nih.gov/Blast.cgi, Altschul et al. (1990), <https://doi.org/10.1016/S0022-2836(05)80360-2>) to finalize the annotation of each region (threshold: 70% coverage and 70% identity). Upstream and downstream boundaries of the regions were examined until, when possible, the identification of a 5′ integrase and a 3′ tRNA gene, which are markers of RAGE start and end, respectively (see Giengkam et al. (2023), <https://doi.org/10.1128/msphere.00268-23>). After complete annotation, regions containing a complete or near-complete "mobilization" module (> 7 genes), including a "conjugation" module (F-T4SS *Tra*) and a "relaxosome" module (Ti-T4SS *Tra*), were considered as “true” RAGEs (see Gillespie et al. (2012), <https://doi.org/10.1128/jb.06244-11> ; Giengkam et al. (2023), <https://doi.org/10.1128/msphere.00268-23>). Regions containing at least two *Tra* genes (F- and/or Ti-T4SS) but displaying overly incomplete structures (< 7 genes) and/or being densely populated with small mobile genetic elements (*e.g.* transposases, reverse transcriptases), and therefore not qualifying as “true” RAGEs, were classified as RAGE-like islands, in reference to the WO-like islands described by Bordenstein & Bordenstein (2022) (<https://doi.org/10.1371/journal.pgen.1010227.g003>) in comparable cases involving prophages of intracellular *Wolbachia* bacteria.

Here is the command for OrthoFinder:

```
####bash####
orthofinder -f ./genomes_faa/ -t 10 -S diamond

# genomes_faa/ contains the .faa files of the genomes, as well as RAGE_Queries.fasta, the "RAGE" database used in Amoros et al. (2025) which includes queries for the main RAGE genes.
# RAGE_Queries.fasta is provided in this GitHub folder.
```

For circular chromosomes and/or plasmids, we performed a standardized and centered analysis of the genomic location of each RAGE and RAGE-like island by examining their positions relative to the origin of replication of the bacterial chromosome and/or plasmid. For each genome, the coordinates of RAGE and RAGE-like islands were retrieved, and the origin of replication was determined using `Ori-Finder version-feb2026` (Dong et al. (2022), <https://doi.org/10.1016/j.gpb.2022.10.002>, <https://tubic.org/Ori-Finder2022>) for chromosome and `OriV-Finder version-feb2026` (Li & Gao (2025), <https://doi.org/10.1093/nar/gkaf341>, <https://tubic.org/OriV-Finder/>) for plasmid(s). The linear genomic coordinates were transformed into angular values to allow comparison across genomes and/or plasmids of different lengths. Positions were expressed as degrees on a 0–360° scale, where 0° corresponds to the origin of replication.

```
####xlsx####
Angle =((MOD(R-S+N;N))/N)*360

# R is the genomic coordinate of the RAGE or RAGE-like island (mean of the start and end points),
# S is the coordinate of the origin of replication,
# N is the total length of the chromosome or plasmid.
```

The synthesis of the data is presented in the `RAGEv2_coordinates.txt` file attached to this GitHub repository.
