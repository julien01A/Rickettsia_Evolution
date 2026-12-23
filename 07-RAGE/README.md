# Rickettsiales Associated Genetic Elements (RAGEs): Identification, prevalence, structure, evolution and genomic ecology

### Detection, gene content and structural characterization

The RAGE content of each genome was assessed by comparing `.faa` and `.gbk` files using `OrthoFinder v2.5.4` (<https://github.com/davidemms/OrthoFinder>, doi: <https://doi.org/10.1186/s13059-019-1832-y>) against the “RAGE” database developed in Amoros et al. (2025) (<https://doi.org/10.1371/journal.pgen.1011856>, see the supplementary table 6 associated). Orthogroup analysis (coupled with Prokka informations) allowed a major initial screening and the identification of RAGE regions *sensu largo* by detecting the main RAGE core genes (F-T4SS *Tra* genes, Ti-T4SS *Tra* genes, and associated genes) and their genomic localization. Genes without matches within (or near) the identified *sensu largo* RAGE regions were subsequently analyzed using BlastP (https://blast.ncbi.nlm.nih.gov/Blast.cgi, Altschul et al. (1990), <https://doi.org/10.1016/S0022-2836(05)80360-2>) to finalize the annotation of each region (threshold: 70% coverage and 70% identity). Upstream and downstream boundaries of the regions were examined until, when possible, the identification of a 5′ integrase and a 3′ tRNA gene, which are markers of RAGE start and end, respectively (see Giengkam et al. (2023), <https://doi.org/10.1128/msphere.00268-23>). After final annotation, regions containing a complete or near-complete "mobilization" module (> 7 genes), including a "conjugation" module (F-T4SS *Tra*) and/or a "relaxosome" module (Ti-T4SS *Tra*), were considered as “true” RAGEs (see Gillespie et al. (2012), <https://doi.org/10.1128/jb.06244-11> ; Giengkam et al. (2023), <https://doi.org/10.1128/msphere.00268-23>). Regions containing at least two *Tra* genes (F- and/or Ti-T4SS) but displaying overly incomplete structures (< 7 genes) and/or being densely populated with small mobile genetic elements (*e.g.* transposases, reverse transcriptases), and therefore not qualifying as “true” RAGEs, were classified as RAGE-like islands, in reference to the WO-like islands described by Bordenstein & Bordenstein (2022) (<https://doi.org/10.1371/journal.pgen.1010227.g003>) in comparable cases involving prophages of intracellular *Wolbachia* bacteria.

Here is the command for OrthoFinder:

```bash
####bash####
orthofinder -f ./genomes_faa/ -t 10 -S diamond

# genomes_faa/ contains the .faa files of the genomes, as well as RAGE_Queries.fasta, the "RAGE" database used in Amoros et al. (2025) which includes queries for the main RAGE genes.
# RAGE_Queries.fasta is provided in this GitHub folder.
```

### Graphical representation of RAGE structures

#### (i) Structure map

To generate the structure map of selected RAGEs and RAGE-like island, we first retrieved their respective sequences, then annotated them with `Prokka` (see section 02 of the GitHub), and the precise identification of each gene was manually curated (see section above). For the graphical representation, we used `clinker v.0.0.32` (Gilchrist and Chooi (2021), <https://doi.org/10.1093/bioinformatics/btab007>) implemented on the `CAGECAT webserver` (<https://cagecat.bioinformatics.nl/>). The default parameters were applied.

#### (ii) Presence/Absence matrix

To fully assess the gene content and length of the described RAGE elements, we focused only on chromosomes and plasmids that were completely or nearly circularized for the following analyses. A presence/absence matrix of key genes was generated along with associated metadata, named `RAGE_gene_content_phylo.txt`, available in this GitHub folder.

The presence/absence matrix was encoded as follows using an in-house R script:

```r
####R####
# librairies
library(tidyverse)
library(patchwork)
library(scales)
# load the data
df <- read.delim("RAGE_gene_content_phylo.txt", header = TRUE, sep = "\t", check.names = FALSE)
# Order of rows
row_order <-rev(c("REArgVesRick_1","REArgVesTis_2","RELasVil_2","RELasVil_1","RbuchPL_5","REIxsREIS_1","REArgVesTis_3","RErNten_1","RERhiCon_3","RmasMTU5_1","REPolTer_1","REAspAen_1","RERhiCon_1","REIxsREIS_6","RbelOSU85389_1","RbelRML369C_1","RbelAn04_2","Roklaho_2","RrhiHJ5_2","REIxsREIS_2","REIxsREIS_4","RbuchPL_3","REArgVesTis_1","RbuchPL_4","REIxsREIS_3","RrhiHJ5_1","RECuiRiCimp_1","REDioRuf02_1","REMetSeg_1","REMetSeg_3","RbuchPL_2","RbuchPL_1","REIxsREIS_5","RESerSqu_1","OtsuKarp_1","OriGil_2","REIxsREIS_9","NucAmoFS5_1","SphinKA1pl_1","BurHumFDA899_1","REPisGeo_1","RETheAtr_1","RECilRiClec_1","REDitAng_1","REPtyAlb_1","RtamAT1_1","RasiMay_1","REIxsREIS_10","REIxpHumb_1","RfelLSULb_1","CdMegNEIS_1","REOegW744_1","TriMobKr1544_1","BanNumSAG_1","LegFalLLAP10_1","EcoliMG1655K12_plasmidFTn10_1","HamAS3_1"))
# Rows to exclude (because not included in phylogeny)
exclude_rows <- c("RpeaRustic_1", "REIxsREIS_7", "RhooCro_1", "Roklaho_1","RbelAn04_1", "RERhiCon_2", "RESiaLut_1", "REMetSeg_2","REDasCer_1", "TENemUli01_1")
# Order of genes
gene_order <-c("Integrase5","Phage_like","LRR","TraA","TraL","TraE","TraK","TraB","TraV","TraC","TraW","TATm","Phage_likem","TraU","TrbC","TraN","TraF","TraH","TraG","TPRm","TraD","TraAI","TraDti","SpoT_synthase","SpoT_hydrolase","HisKinase","Dna_methyl","DnaI","TPR","ANK","cif","mystery protein","MFS transporter","Integrase3")
# Only keep the columns of genes
df_long <- df %>%
  select(RAGEname, all_of(gene_order)) %>%
  pivot_longer(-RAGEname, names_to = "Gene", values_to = "Presence")
# Setup the gene presents
df_long <- df_long %>%
  filter(Presence == "C", !RAGEname %in% exclude_rows)
# Setup the order of the rows and genes
df_long$RAGEname <- factor(df_long$RAGEname, levels = setdiff(row_order, exclude_rows))
df_long$Gene <- factor(df_long$Gene, levels = gene_order)   # ← obligatoire pour garder l'ordre
# Setup the colors
gene_colors <- c("Integrase5"="red", "Integrase3"="red",
  "Phage_like"="white","LRR"="white","TATm"="white","Phage_likem"="white","ANK"="white","cif"="white","mystery protein"="white","MFS transporter"="white", "TraA"="darkgreen","TraL"="darkgreen","TraE"="darkgreen","TraK"="darkgreen","TraB"="darkgreen","TraV"="darkgreen","TraC"="darkgreen","TraW"="darkgreen","TraU"="darkgreen","TrbC"="darkgreen","TraN"="darkgreen","TraF"="darkgreen",
   "TraH"="darkgreen","TraG"="darkgreen","TraD"="darkgreen",
  "TraAI"="lightgreen","TraDti"="lightgreen",
  "TPRm"="orange","SpoT_synthase"="orange","SpoT_hydrolase"="orange","HisKinase"="orange","Dna_methyl"="orange","DnaI"="orange","TPR"="orange")
# Setup the lengths
df_length <- df %>%
  filter(!RAGEname %in% exclude_rows) %>%
  select(RAGEname, RAGE_length)
df_length$RAGEname <- factor(df_length$RAGEname, levels = setdiff(row_order, exclude_rows))
# Plot
p_matrix <- ggplot() +
  geom_point(data = df_long, aes(x = Gene, y = RAGEname, fill = Gene), shape = 21, size = 5, color = "black") +
  scale_fill_manual(values = gene_colors) +
  scale_x_discrete(position = "top") +
  theme_minimal() +
  theme(panel.grid.major = element_line(color = "grey70"),panel.grid.minor = element_blank(),axis.text.x = element_text(angle = 45, hjust = 0, vjust = 0), legend.position = "none",panel.background = element_blank()) +
  labs(x = NULL, y = NULL) + coord_fixed()
p_length <- ggplot(df_length, aes(x = RAGE_length, y = RAGEname)) +
  geom_col(fill = "grey40") +
  scale_x_continuous(labels = scales::label_comma(),breaks = seq(0, max(df_length$RAGE_length) + 10000, by = 10000)) +
  theme_minimal() +
  theme(panel.grid.major.x = element_line(color = "grey70"), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5), axis.title.y = element_blank(),axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  labs(x = "RAGE length (bp)", y = NULL)
p_matrix + p_length + plot_layout(widths = c(5, 1))
# The final R plot is attached to this GitHub repository as "RAGE_gene_content_main.svg"
```

### Positional analysis of RAGEs relative to replication origins

For circular chromosomes and/or plasmids, we performed a standardized and centered analysis of the genomic location of each RAGE and RAGE-like island by examining their positions relative to the origin of replication of the bacterial chromosome and/or plasmid. For each genome, the coordinates of RAGE and RAGE-like islands were retrieved, and the origin of replication was determined using `Ori-Finder #version-feb2026` (Dong et al. (2022), <https://doi.org/10.1016/j.gpb.2022.10.002>, <https://tubic.org/Ori-Finder2022>) for chromosome and `OriV-Finder #version-feb2026` (Li & Gao (2025), <https://doi.org/10.1093/nar/gkaf341>, <https://tubic.org/OriV-Finder/>) for plasmid(s). The linear genomic coordinates were transformed into angular values to allow comparison across genomes and/or plasmids of different lengths. Positions were expressed as degrees on a 0–360° scale, where 0° corresponds to the origin of replication.

The angular position of each RAGE or RAGE-like island (θ, in degree) was calculated using the following equation:

$$
\theta = \frac{(R-S+N)\bmod N}{N}\times 360
$$

```xlsx
####xlsx####
Angle =((MOD(R-S+N;N))/N)*360

# R is the genomic coordinate of the RAGE or RAGE-like island (mean of the start and end points),
# S is the coordinate of the origin of replication,
# N is the total length of the chromosome or plasmid.
```

The synthesis of the data is presented in the `RAGEv2_coordinates.txt` file attached to this GitHub repository.

Normalized positions of RAGEs and RAGE-like islands relative to the origin of replication were represented and analyzed independently for chromosomes and plasmids. The following script was used for the graphical representation:

```r
####R####
# librairies
library(tidyverse)
library(ggforce)
# load the data
data <- read.table("RAGEv2_coordinates.txt",sep="\t",dec=",",header =T,row.names=NULL)
# Convert polar angle to Cartesian coordinates
polar_to_cartesian <- function(angle_deg, radius = 1) {
  angle_rad <- (360 - angle_deg + 90) * pi / 180
  tibble(x = radius * cos(angle_rad), y = radius * sin(angle_rad))
}
# Prepare coordinates for chromosome vs plasmid
coords <- data %>%
  mutate(cart = map2(coordinates_360, genomic_location, ~polar_to_cartesian(.x))) %>%
  unnest(cart) %>%
  mutate(x = ifelse(genomic_location == "plasmid", x + 2.5, x))  # shift plasmid circle
# Angular reference lines (for both circles)
key_angles <- c(0, 90, 180, 270)
repere_lines <- map_dfr(key_angles, ~{
  polar_to_cartesian(.x) %>%
    bind_cols(polar_to_cartesian(.x, radius = 1.1)) %>%
    set_names(c("x_start", "y_start", "x_end", "y_end")) %>%
    mutate(angle = .x)
}) %>%
  bind_rows(., mutate(., x_start = x_start + 2.5, x_end = x_end + 2.5))
angle_labels <- repere_lines %>% mutate(x = x_end, y = y_end, label = paste0(angle, "°"))
# Tick marks for each feature
tick_length <- 0.1
coords_segments <- coords %>%
  mutate(
    x_start = x - tick_length * cos((360 - coordinates_360 + 90) * pi / 180),
    y_start = y - tick_length * sin((360 - coordinates_360 + 90) * pi / 180),
    x_end   = x + tick_length * cos((360 - coordinates_360 + 90) * pi / 180),
    y_end   = y + tick_length * sin((360 - coordinates_360 + 90) * pi / 180),
    alpha   = ifelse(RAGE_type == "RAGE", 0.8, 0.3)
  )
# Function to draw full circular plot
draw_circle_plot <- function(features) {
  ggplot() +
    geom_path(data = tibble(theta = seq(0, 2*pi, length.out = 200), x = cos(theta), y = sin(theta)), aes(x, y), linewidth = 1) +
    geom_path(data = tibble(theta = seq(0, 2*pi, length.out = 200), x = cos(theta) + 2.5, y = sin(theta)), aes(x, y), linewidth = 1) +
    geom_segment(data = features, aes(x = x_start, y = y_start, xend = x_end, yend = y_end, color = RAGE_type, alpha = alpha), linewidth = 2) +
    geom_segment(data = repere_lines, aes(x = x_start, y = y_start, xend = x_end, yend = y_end), color = "#000000") +
    geom_text(data = angle_labels, aes(x = x, y = y, label = label), fontface = "bold", size = 5) +
    # Titles
    annotate("text", x = 0, y = 1.5, label = "Chromosome", fontface = "bold") +
    annotate("text", x = 2.5, y = 1.5, label = "Plasmid", fontface = "bold") +
    coord_fixed() +
    theme_void() +
    scale_color_manual(values = c("RAGE" = "#000000", "RAGE_island" = "#CCCCCC")) +
    scale_alpha_identity() +
    theme(legend.position = "none")
}
# Draw full plot with RAGEs in black and RAGE-like islands in grey
draw_circle_plot(coords_segments)

# This plot has been deposited in this GitHb repository under the name "rage_coordinates.svg"
```

We then statistically measure whether RAGEs and RAGE-like islands preferentially localize opposite the origin of replication (ori) on chromosomes or plasmids. To this end, we retrieved the normalized position of each RAGE or RAGE-like island (0–360 degrees) and converted it to a single dimension (absolute value relative to 180 degrees). The command used is as follows:

```xlsx
####xlsx####
Absolute_180 = 180-ABS(A-180)

# A is the angle calculated above.
```

Once this information was collected, we performed a one-sided Student’s t-test to assess whether, on average, the positions of RAGEs and RAGE-like islands tended to be located in the region of the genome opposite the origin of replication—that is, greater than 90 degrees (absolute value) on a normalized circular scale. The scripts used for graphical visualization and statistical testing of RAGEs and RAGE-like islands on chromosomes and plasmids are provided here:

```r
####R####
# librairy
library(tidyverse)
# load the data
data <- read.table("RAGEv2_coordinates.txt",sep="\t",dec=",",header =T,row.names=NULL)
# Plot with points and mean, separated by genomic_location
ggplot(data, aes(x = RAGE_type, y = absolute_180)) +
  geom_jitter(width = 0.2, alpha = 0.7, size = 4, color = "gray40") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, color = "black", linewidth = 0.8) +
  geom_hline(yintercept = 90, linetype = "dashed", color = "gray40") +
  facet_wrap(~genomic_location) +
  labs(x = "RAGE's type", y = "Position compared to ori (absolute value of 180° angles)") +
  theme_minimal()
# This plot has been deposited in this GitHb repository under the name "rage_position_Ori.svg"
# T-test for each RAGE_type within each genomic_location
test_results <- data %>%
  group_by(genomic_location, RAGE_type) %>% 
  summarise(mean = mean(absolute_180), 
            p_value = t.test(absolute_180, mu = 90, alternative = "greater")$p.value,
            test_direction = case_when(mean > 90 & p_value < 0.05 ~ "Significantly > 90",
                                       mean < 90 & p_value < 0.05 ~ "Significantly < 90",
                                       TRUE ~ "Not significant"),
            .groups = "drop")
print(test_results)
```
```
# Test results
#  genomic_location RAGE_type   mean p_value test_direction    
# 1 chrm             RAGE           94.9  0.257  Not significant   
# 2 chrm             RAGE_island    84.5  0.774  Not significant   
# 3 plasmid          RAGE          113.   0.0424 Significantly > 90
# 4 plasmid          RAGE_island    94.0  0.392  Not significant
```

### Fruchterman–Reingold RAGE network based on pairwise ANI

For this analysis, RAGE-like islands were removed. ANIs were calculated on "true" RAGE sequences using `fastANI` (see section 02 of the GitHub). Results were then filtred to only keep pairwise ANI values ≥80% (treshold used by Siozios et al. (2024), <https://doi.org/10.1016/j.cub.2024.10.044>) and ≥50% of the query fragment shared with the reference sequence. The Fruchterman–Reingold network was then represented with `Gephi v.0.10` (<https://gephi.org/>). The pairwise ANI file filtred with values ≥80%, prior to removing the ≥50% treshold similarity is available on this GitHub repository under the name "Rick_genomes_result_ani_80.txt"

### Test the statistical correlation between co-phylogenies

Two new curated, gap-free alignments were generated for the Mantel test: (i) the `RAGE alignment` (419 amino acids) obtained by concatenating *traE*, *traK*, and *traU* genes for each RAGE, and (ii) the `Bacterial core alignment` (120,029 amino acids) obtained by concatenating 455 shared single-copy orthologous genes identified with `Orthofinder` (see section 03 of this GitHub) and including *Rickettsia* and *Tisiphia* genomes (without outgroups). The same label names were used in both alignments. Each RAGE label corresponds exactly to the matching bacterial concatenated core single-gene entry. For genomes containing multiple RAGEs, the corresponding bacterial concatenated core sequence was duplicated as many times as necessary to ensure a strict one-to-one correspondence between entries in the two alignments. Using these two alignments, we computed two pairwise distance matrices (AAI) based on the Hamming dissimilarity algorithm implemented in `UGENE`: (i) RAGE_distance.txt and (ii) Bacteria_distance.txt, deposited in this GitHub repository. These matrices were then used as input for the following script:

```r
####R####
# load the libraries
library(vegan)
library(ggplot2)
# Load the distance matrix of Core genome bacteria
Bacteria_dist <- read.table("Bacteria_distance.txt", header = TRUE, row.names = 1, sep = "\t", dec = ",", check.names = FALSE)
Bacteria_dist <- as.dist(Bacteria_dist)
# Load the distance matrix of RAGEs
RAGE_dist <- read.table("RAGE_distance.txt", header = TRUE, row.names = 1, sep = "\t", dec = ",", check.names = FALSE)
RAGE_dist <- as.dist(RAGE_dist)
# Mantel
common_taxa <- intersect(labels(Bacteria_dist), labels(RAGE_dist))
Bacteria_dist <- as.dist(as.matrix(Bacteria_dist)[common_taxa, common_taxa])
RAGE_dist <- as.dist(as.matrix(RAGE_dist)[common_taxa, common_taxa])
mantel_res <- mantel(Bacteria_dist,  RAGE_dist, method = "spearman", permutations = 9999)
mantel_res
# plot
mantel_df <- data.frame(Bacteria = as.vector(Bacteria_dist), RAGE = as.vector(RAGE_dist))
p_mantel <- ggplot(mantel_df, aes(x = Bacteria, y = RAGE)) + geom_point(size = 5, alpha = 0.6) + geom_smooth(method = "lm", se = TRUE, color="black",fill="grey70") + labs(x = "Phylogenetic distance of Core genome Bacteria", y = "Phylogenetic distance of RAGE") + theme_classic(base_size = 12)
p_mantel
```

```
Mantel statistic based on Spearman's rank correlation rho 

Call:
mantel(xdis = Bacteria_dist, ydis = RAGE_dist, method = "spearman",      permutations = 9999) 

Mantel statistic r: 0.2577 
      Significance: 0.0018 

Upper quantiles of permutations (null model):
   90%    95%  97.5%    99% 
0.0901 0.1252 0.1604 0.2032 
Permutation: free
Number of permutations: 9999
```

Then, we calculated ML phylogenetic trees with the two alignment files using `raxml-ng` (see section 03 of this GitHub), and models JTT+G4 for RAGEs and JTT+I+G4 for Bacteria core single genes. The newick files obtained were deposited in this GitHub repository under the name "RAGE_tree.nwk" and "Bacteria_tree.nwk", and then used for an additionnal Mantel test based on branch lengths:

```r
####R####
# load the libraries
library(vegan)
library(ggplot2)
library(ape)
# Read the newick trees and calculate the distance matrix based on branch lengths
bac_tree <- read.tree("Bacteria_tree.nwk")
Bacteria_dist <- cophenetic.phylo(bac_tree)
Bacteria_dist <- as.dist(Bacteria_dist)
rage_tree <- read.tree("RAGE_tree.nwk")
RAGE_dist <- cophenetic.phylo(rage_tree)
RAGE_dist <- as.dist(RAGE_dist)
# Mantel
common_taxa <- intersect(labels(Bacteria_dist), labels(RAGE_dist))
Bacteria_dist <- as.dist(as.matrix(Bacteria_dist)[common_taxa, common_taxa])
RAGE_dist <- as.dist(as.matrix(RAGE_dist)[common_taxa, common_taxa])
mantel_res <- mantel(Bacteria_dist, RAGE_dist, method = "spearman", permutations = 9999)
mantel_res
```
```
Mantel statistic based on Spearman's rank correlation rho 

Call:
mantel(xdis = Bacteria_dist, ydis = RAGE_dist, method = "spearman",      permutations = 9999) 

Mantel statistic r: 0.171 
      Significance: 0.0228 

Upper quantiles of permutations (null model):
  90%   95% 97.5%   99% 
0.096 0.131 0.166 0.212 
Permutation: free
Number of permutations: 9999
```
