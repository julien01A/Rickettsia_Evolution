# Statistical analyses

## 1. Statistical relationships between genomic characteristics

#### Relationships between genome length, MGE content, number of coding genes and GC content 

We used the `global_statsG.txt` file which contains all general genomic metrics and metadata, to performed linear regression analyses between total genome length and selected genomic characteristics. We also investigated whether the genomic fractions occupied by specific MGE categories were associated with the overall genomic fraction occupied by MGEs.

| Model | Response variable (Y) | Explanatory variable (X) |
|---|---|---|
| m1 | Number of intact genes (`Intact_genes`) | Total genome length (`Total_genome_length`) |
| m2 | GC content (`GC`) | Total genome length (`Total_genome_length`) |
| m3 | Total MGE length (`MGE_length`) | Total genome length (`Total_genome_length`) |
| m4 | Total IS-associated transposase length (`Trp_tot_length`) | Total genome length (`Total_genome_length`) |
| m5 | Genomic fraction occupied by IS-associated transposases (`Trp_fraction_genome`) | Genomic fraction occupied by MGEs (`MGE_fraction`) |
| m6 | Genomic fraction occupied by RAGE and RAGE-like islands (`RAGE_fraction_genome`) | Genomic fraction occupied by MGEs (`MGE_fraction`) |

```r
####R####
df <- read.delim("~global_statsG.txt", dec=",",stringsAsFactors = FALSE)
# Test the relationship between genome length and the number of intact genes
m1 <- lm(Intact_genes ~ Total_genome_length, data = df)
summary(m1)
# Test the relationship between genome length and GC content
m2 <- lm(GC ~ Total_genome_length, data = df)
summary(m2)
# Test the relationship between genome length and total MGE length
m3 <- lm(MGE_length ~ Total_genome_length, data = df)
summary(m3)
# Test the relationship between genome length and total IS-associated transposase length
m4 <- lm(Trp_tot_length ~ Total_genome_length, data = df)
summary(m4)
# Test the relationship between overall MGE fraction and IS-associated transposase fraction
m5 <- lm(Trp_fraction_genome ~ MGE_fraction, data = df)
summary(m5)
# Test the relationship between overall MGE fraction and RAGE fraction
m6 <- lm(RAGE_fraction_genome ~ MGE_fraction, data = df)
summary(m6)
```
```
# m1
Residuals:
    Min      1Q  Median      3Q     Max 
-250.11 -129.00   38.79  113.17  388.35 
Coefficients:
                     Estimate Std. Error t value Pr(>|t|)    
(Intercept)         2.582e+02  8.090e+01   3.192  0.00195 ** 
Total_genome_length 7.457e-04  5.231e-05  14.254  < 2e-16 ***
---
Residual standard error: 153.4 on 89 degrees of freedom
Multiple R-squared:  0.6954,	Adjusted R-squared:  0.692 
F-statistic: 203.2 on 1 and 89 DF,  p-value: < 2.2e-16

# m2
Residuals:
      Min        1Q    Median        3Q       Max 
-0.027562 -0.004570  0.002626  0.004789  0.041838 
Coefficients:
                     Estimate Std. Error t value Pr(>|t|)    
(Intercept)         2.976e-01  5.686e-03  52.347  < 2e-16 ***
Total_genome_length 1.703e-08  3.677e-09   4.631 1.24e-05 ***
---
Residual standard error: 0.01078 on 89 degrees of freedom
Multiple R-squared:  0.1942,	Adjusted R-squared:  0.1851 
F-statistic: 21.44 on 1 and 89 DF,  p-value: 1.236e-05

# m3
Residuals:
    Min      1Q  Median      3Q     Max 
-336881  -62065    6515   48025  376916 
Coefficients:
                      Estimate Std. Error t value Pr(>|t|)    
(Intercept)         -9.632e+05  5.746e+04  -16.76   <2e-16 ***
Total_genome_length  7.567e-01  3.716e-02   20.37   <2e-16 ***
---
Residual standard error: 108900 on 89 degrees of freedom
Multiple R-squared:  0.8233,	Adjusted R-squared:  0.8213 
F-statistic: 414.8 on 1 and 89 DF,  p-value: < 2.2e-16

# m4
Residuals:
    Min      1Q  Median      3Q     Max 
-375937  -60436    4255   33139  404590 
Coefficients:
                      Estimate Std. Error t value Pr(>|t|)    
(Intercept)         -7.453e+05  6.153e+04  -12.11   <2e-16 ***
Total_genome_length  5.714e-01  3.979e-02   14.36   <2e-16 ***
---
Residual standard error: 116700 on 89 degrees of freedom
Multiple R-squared:  0.6985,	Adjusted R-squared:  0.6951 
F-statistic: 206.2 on 1 and 89 DF,  p-value: < 2.2e-16

# m5
Residuals:
      Min        1Q    Median        3Q       Max 
-0.093496 -0.012649  0.005085  0.014574  0.079768 
Coefficients:
              Estimate Std. Error t value Pr(>|t|)    
(Intercept)  -0.013606   0.004025   -3.38  0.00108 ** 
MGE_fraction  0.773657   0.026598   29.09  < 2e-16 ***
---
Residual standard error: 0.02863 on 89 degrees of freedom
Multiple R-squared:  0.9048,	Adjusted R-squared:  0.9037 
F-statistic:   846 on 1 and 89 DF,  p-value: < 2.2e-16

# m6
Residuals:
   Min     1Q Median     3Q    Max 
-5.776 -1.027 -0.742  1.228  9.859 
Coefficients:
             Estimate Std. Error t value Pr(>|t|)    
(Intercept)    0.7000     0.3427   2.043    0.044 *  
MGE_fraction  11.3244     2.2644   5.001 2.84e-06 ***
---
Residual standard error: 2.437 on 89 degrees of freedom
Multiple R-squared:  0.2194,	Adjusted R-squared:  0.2106 
F-statistic: 25.01 on 1 and 89 DF,  p-value: 2.841e-06
```

#### Comparison of GC content between genomic chromosomes and plasmids

We first calculated the global functional mean GC content for chromosome and plasmid based on the `chromosome-plasmid.txt` file deposited in this GitHub repository which gives the GC content of each gene inside each genome.

```r
####R####
df <- read.delim("~chromosome-plasmid.txt", dec=",",stringsAsFactors = FALSE)
# Calculate the mean GC content for each genome and genomic context (chromosome or plasmid)
gc_mean <- df %>%
  group_by(Strain, genome_context) %>%
  summarise(
    mean_GC = mean(GC_content, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )
```
```
  genome_context mean_GC     n
1 chromosome        32.1    91
2 plasmid           33.0   22
```

We then compared the resulting distributions using a Wilcoxon rank-sum test.

```r
####R####
# Compare mean GC content between genomic contexts
wilcox.test(mean_GC ~ genome_context, data = gc_mean)
```
```
W = 469, p-value = 0.0001162
```

#### Relationship between DNA repair gene copy number and MGEs

To investigate whether the abundance of `DNA repair genes` was associated with `MGE` accumulation, we examined the relationship between the cumulative copy number of DNA repair genes and the genomic fraction occupied by MGEs. We also independently investigated the relationship between `DNA adenine methylase (DAM)` copy number and the abundance of different MGE categories. Two `.txt` files were used: `DNArepair_copy_number_matrix_complete.txt` which give the complete matrix of DNA repair repertoire for each genome, and the `global_statsG.txt`.

```r
####R####
library(dplyr)
library(ggplot2)
library(stringr)
# Import the .txt files
df <- read.delim("~/DNArepair_copy_number_matrix_complete.txt", stringsAsFactors = FALSE)
df$full_name <- str_trim(str_remove(df$full_name, "\\s*\\[.*?\\]"))
global_stats <- read.delim("~/global_statsG.txt", dec = ",",stringsAsFactors = FALSE, check.names = FALSE)
```

First, to investigate whether the abundance of `DNA repair genes` was associated with `MGE` accumulation, we calculated the cumulative copy number of genes belonging to three major DNA repair categories: (i) `Base excision repair (BER)`, `Mismatch repair (MMR)`, and `Nucleotide excision repair (NER)`. The `DNA adenine methylases (DAM)` were excluded from this analysis and investigated separately.

We start to calculate the cumulative DNA repair gene copy number for the three categories:

```r
####R####
# Select the three major DNA repair categories
categories_keep <- c("Glycosylases and Base Excision Repair (BER)", "Mismatch Repair (MMR)","Nucleotide Excision Repair (NER)")
# Retain the selected categories and exclude DNA adenine methylases
df_no_DAM <- df %>%
  filter(Category %in% categories_keep,
         subcategory != "DNA adenine methylase")
# Extract the gene copy number matrix
mat_no_DAM <- df_no_DAM %>%
  select(-Category, -subcategory, -abb, -full_name, -Knumber) %>%
  as.data.frame()
rownames(mat_no_DAM) <- df_no_DAM$Knumber
mat_no_DAM <- mat_no_DAM %>%
  mutate(across(everything(), as.numeric))
# Calculate the cumulative DNA repair gene copy number per genome
DNArepair_sum <- colSums(mat_no_DAM, na.rm = TRUE)
DNArepair_stats <- data.frame(Acro = names(DNArepair_sum), DNArepair_count = as.numeric(DNArepair_sum))
# Merge DNA repair gene copy numbers with MGE fractions
stats_DNArepair <- global_stats %>%
  select(Acro, MGE_fraction) %>%
  inner_join(
    DNArepair_stats,
    by = "Acro"
  )
```

We performed a linear regression to determine whether DNA repair gene copy number was associated with the genomic fraction occupied by MGEs:

```r
####R####
model <- lm(DNArepair_count ~ MGE_fraction, data = stats_DNArepair)
summary(model)
```
```
Residuals:
    Min      1Q  Median      3Q     Max 
-3.5642 -0.4901 -0.3252  0.5311  3.6526 
Coefficients:
             Estimate Std. Error t value Pr(>|t|)    
(Intercept)   18.3169     0.1722 106.400   <2e-16 ***
MGE_fraction   1.5795     1.1243   1.405    0.164    
---
Residual standard error: 1.198 on 84 degrees of freedom
Multiple R-squared:  0.02295,	Adjusted R-squared:  0.01132 
F-statistic: 1.973 on 1 and 84 DF,  p-value: 0.1638
```

Then, we investigate whether `DAM` abundance was associated with `MGE` accumulation:

```r
####R####
# Select DNA adenine methylases from the complete dataset
dam_df <- df %>%
  filter(subcategory == "DNA adenine methylase")
# Calculate the cumulative DAM copy number per genome
DAM_sum <- dam_df %>%
  select(-Category, -subcategory, -abb, -full_name, -Knumber) %>%
  mutate(across(everything(), as.numeric)) %>%
  colSums(na.rm = TRUE)
DAM_stats <- data.frame(Acro = names(DAM_sum),DNA_adenine_methylase_copy_number = as.numeric(DAM_sum))
# Merge DAM copy numbers with MGE-associated genomic characteristics
stats_DAM <- global_stats %>%
  select(Acro,
         MGE_fraction,
         RAGEsl_fraction_genome,
         predicted_number_phage_PHASTEST,
         Trp_fraction_genome) %>%
  inner_join(
    DAM_stats,
    by = "Acro"
  )
```

To determine whether `DAM` abundance was associated with overall `MGE` accumulation or specific `MGE` categories (RAGEs, transposases and putative prophages), we performed four independent linear regressions:

| Model | Response variable (Y) | Explanatory variable (X) |
|---|---|---|
| model_DAM_MGE | DAM copy number | Total MGE fraction |
| model_DAM_RAGE | DAM copy number | RAGE and RAGE-like island fraction |
| model_DAM_phage | DAM copy number | Number of putative prophages |
| model_DAM_Trp | DAM copy number | IS-associated transposase fraction |

```r
####R####
model_DAM_MGE <- lm(DNA_adenine_methylase_copy_number ~ MGE_fraction, data = stats_DAM)
summary(model_DAM_MGE)
model_DAM_RAGE <- lm(DNA_adenine_methylase_copy_number ~ RAGEsl_fraction_genome, data = stats_DAM)
summary(model_DAM_RAGE)
model_DAM_phage <- lm(DNA_adenine_methylase_copy_number ~ predicted_number_phage_PHASTEST, data = stats_DAM)
summary(model_DAM_phage)
model_DAM_Trp <- lm(DNA_adenine_methylase_copy_number ~ Trp_fraction_genome, data = stats_DAM)
summary(model_DAM_Trp)
```
```
#model_DAM_MGE
Residuals:
    Min      1Q  Median      3Q     Max 
-4.3371 -1.1338 -0.1583  0.7449  6.3233 
Coefficients:
             Estimate Std. Error t value Pr(>|t|)    
(Intercept)    1.1052     0.2579   4.285 4.84e-05 ***
MGE_fraction   7.8102     1.6846   4.636 1.29e-05 ***
---
Residual standard error: 1.795 on 84 degrees of freedom
Multiple R-squared:  0.2038,	Adjusted R-squared:  0.1943 
F-statistic:  21.5 on 1 and 84 DF,  p-value: 1.288e-05

#model_DAM_RAGE
Residuals:
    Min      1Q  Median      3Q     Max 
-3.7731 -0.7623 -0.2180  0.4471  5.0955 
Coefficients:
                       Estimate Std. Error t value Pr(>|t|)    
(Intercept)              0.7623     0.1968   3.874 0.000211 ***
RAGEsl_fraction_genome  34.8334     3.7942   9.181 2.57e-14 ***
---
Residual standard error: 1.422 on 84 degrees of freedom
Multiple R-squared:  0.5008,	Adjusted R-squared:  0.4949 
F-statistic: 84.28 on 1 and 84 DF,  p-value: 2.568e-14

#model_DAM_phage
Residuals:
    Min      1Q  Median      3Q     Max 
-3.5189 -1.4452 -0.4452  0.8451  7.5548 
Coefficients:
                                Estimate Std. Error t value Pr(>|t|)    
(Intercept)                       1.4452     0.2278   6.345 1.07e-08 ***
predicted_number_phage_PHASTEST   0.6912     0.1713   4.035  0.00012 ***
---
Residual standard error: 1.842 on 84 degrees of freedom
Multiple R-squared:  0.1623,	Adjusted R-squared:  0.1524 
F-statistic: 16.28 on 1 and 84 DF,  p-value: 0.00012

#model_DAM_Trp
Residuals:
    Min      1Q  Median      3Q     Max 
-3.7728 -1.5368 -0.5384  0.7474  6.9894 
Coefficients:
                    Estimate Std. Error t value Pr(>|t|)    
(Intercept)           1.5167     0.2534   5.986 5.11e-08 ***
Trp_fraction_genome   5.8402     2.2190   2.632   0.0101 *  
---
Residual standard error: 1.934 on 84 degrees of freedom
Multiple R-squared:  0.07618,	Adjusted R-squared:  0.06519 
F-statistic: 6.927 on 1 and 84 DF,  p-value: 0.0101
```

## 2. Association between genomic characteristics and isolation sources while accounting for phylogenetic relationships

To investigate whether genomic characteristics across *Rickettsia* and *Tisiphia* were associated with isolation sources after accounting for phylogenetic relatedness, we performed phylogenetic generalized least squares (`PGLS`) analyses for quantitative traits and phylogenetic logistic mixed models (`GMMAT`) for binary traits. These analyses were complemented by conventional linear models to assess how accounting for phylogenetic relationships affected the observed associations. Three isolation source categories were considered: `non-hematophagous` hosts, `hematophagous` hosts, and `vertebrate` hosts.

Genomic characteristics and associated metadata were compiled into the `global_statsG.csv` file. The phylogenetic tree corresponding to the analyzed genomes was provided in Newick format (`tree_pruned.nwk`):

```r
####R####
library(ape) #v5.8
library(phangorn) #v2.12.1
library(phylolm) #v2.6.5
library(GMMAT) #v1.5.0
# Import genomic characteristics and associated metadata
df <- read.table("global_statsG.csv", header = TRUE, sep = "\t", dec = ",", stringsAsFactors = FALSE)
# Import the phylogenetic tree
tree <- read.tree("tree_pruned.nwk")
# Root the phylogenetic tree if necessary
tree <- if (is.rooted(tree)) tree else phangorn::midpoint(tree)
# Resolve multifurcations and replace non-positive branch lengths
tree <- multi2di(tree)
tree$edge.length[tree$edge.length <= 0] <- 1e-8
# Check consistency between genome identifiers and phylogenetic tree tips
stopifnot(setequal(df$Acro, tree$tip.label))
# Reorder the genomic dataset according to the phylogenetic tree
rownames(df) <- df$Acro
df <- df[tree$tip.label, ]
stopifnot(identical(rownames(df), tree$tip.label))
# Define isolation source categories and the reference category
df$Host_category2 <- factor(df$Host_category2,levels = c("Non_Hematophageous","Hematophageous","vertebrate"))
# Check the number of genomes per isolation source category
table(df$Host_category2)
```

Depending on their distributions and numerical properties (see the `histogrammes_global_statsG.pdf` file attached to this GitHub repository), genomic variables were analyzed either without transformation or after logarithmic or logit transformation.

```r
####R####
# Define logit transformation functions
logit     <- function(p) log(p / (1 - p))
logit_eps <- function(p) { e <- min(p[p > 0]) / 2; log((p + e) / (1 - p + e)) }
```

### 2.1. Phylogenetic generalized least squares (PGLS) analyses

To determine whether genomic characteristics differed among isolation sources after accounting for phylogenetic relatedness, we fitted separate Gaussian `PGLS` models using the `phylolm (v2.6.5)` package. Phylogenetic covariance was modeled using `Pagel's lambda (λ)`, which was estimated independently for each genomic characteristic.

The model can be expressed as follows:

$$
y = X\beta + \varepsilon
$$

where: $y$ is the genomic characteristic investigated, $X$ is the design matrix describing isolation source categories, $\beta$ represents the estimated regression coefficients and $\varepsilon$ represents residual variation with a covariance structure determined by the phylogenetic tree and `Pagel's lambda`.

Pagel's λ ranges from 0 to 1, with values approaching 1 indicating stronger phylogenetic dependence.

16 quantitative genomic characteristics were analyzed independently using the following transformations:

| Genomic characteristic | Variable | Transformation |
|---|---|---|
| Total genome length | `Total_genome_length` | Log10 |
| Number of pseudogenes | `nb_pseudogenes` | Natural logarithm |
| Number of intact genes | `Intact_genes` | Natural logarithm |
| Total number of genes | `Total_genes` | Natural logarithm |
| Functional coding sequence length | `coding_functional_length` | Natural logarithm |
| Intergenic sequence length | `intergenic_length` | Natural logarithm |
| Total MGE length | `MGE_length` | Natural logarithm |
| Number of IS-associated transposases | `nb_Trp` | Natural logarithm |
| GC content | `GC` | Logit |
| Proportion of pseudogenes | `proportion_pseudogenes` | Logit |
| Number of putative virulence genes | `nb_virulence` | None |
| Genomic fraction occupied by MGEs | `MGE_fraction` | Logit |
| Genomic fraction occupied by IS-associated transposases | `Trp_fraction_genome` | Natural logarithm |
| Number of LRR-containing ORFs | `LRR_ORF` | Log(1 + x) |
| Number of TPR-containing ORFs | `TPR_ORF` | Log(1 + x) |
| Number of ANK-containing ORFs | `ANK_ORF` | Log(1 + x) |

The occurrence of `RAGE` and `RAGE-like islands`, and `putative prophages` was investigated separately using `GMMAT`, as described in the next section (see later).

For each genomic characteristic, a model including isolation source as an explanatory variable was compared with an intercept-only model using a `likelihood ratio test (LRT)`. Pairwise comparisons were also performed between the three isolation source categories: `hematophagous` versus `non-hematophagous` hosts, `vertebrate` versus `non-hematophagous` hosts, and `vertebrate` versus `hematophagous` hosts.

A custom function was defined to perform `PGLS` analyses and extract the estimated `Pagel's lambda`, regression coefficients, pairwise comparison p-values, and global p-value associated with isolation source. An approximate variance decomposition was also calculated to estimate the relative contributions of isolation source, phylogenetic covariance, and residual variation:

```r
####R####
# Define a function to perform PGLS analyses
# y: response variable
# df: genomic dataset
# tree: phylogenetic tree
mod1 <- function(y, df, tree) {
  nom <- paste(deparse(substitute(y)), collapse = "")
  # Exclude non-finite response values and prune the phylogenetic tree accordingly
  ok <- is.finite(y)
  if (any(!ok)) {
    tree <- drop.tip(tree, rownames(df)[!ok])
    y    <- y[ok]
    df   <- df[ok, , drop = FALSE]
  }
  d <- df
  d$y <- y
  # Fit the full and intercept-only phylogenetic models
  m1 <- phylolm(y ~ Host_category2, data = d, phy = tree, model = "lambda")
  m0 <- phylolm(y ~ 1,              data = d, phy = tree, model = "lambda")
  # Fit the same model using hematophagous hosts as the reference category
  # This allows the comparison between vertebrate and hematophagous hosts
  d2 <- d
  d2$Host_category2 <- relevel(d$Host_category2, ref = "Hematophageous")
  m2 <- phylolm(y ~ Host_category2, data = d2, phy = tree, model = "lambda")
  # Perform a likelihood ratio test to assess the overall association with isolation source
  LRT <- as.numeric(2 * (logLik(m1) - logLik(m0)))
  p   <- pchisq(LRT, df = 2, lower.tail = FALSE)
  # Extract Pagel's lambda and calculate approximate variance components
  lam     <- m1$optpar
  h       <- mean(node.depth.edgelength(tree)[1:Ntip(tree)])
  f       <- as.numeric(model.matrix(~ Host_category2, data = d) %*% coef(m1))
  V_hote  <- mean((f - mean(f))^2)
  V_phylo <- lam       * m1$sigma2 * h
  V_res   <- (1 - lam) * m1$sigma2 * h
  V_tot   <- V_hote + V_phylo + V_res
  # Extract model coefficients and associated p-values
  co  <- summary(m1)$coefficients
  co2 <- summary(m2)$coefficients
  # Compile the results into a summary table
  data.frame(
    variable    = nom,
    n           = nrow(d),
    n_exclus    = sum(!ok),
    lambda      = round(lam, 3),
    beta_H      = signif(co["Host_category2Hematophageous", "Estimate"], 3),
    beta_V      = signif(co["Host_category2vertebrate", "Estimate"], 3),
    p_H_vs_NH   = signif(co["Host_category2Hematophageous", "p.value"], 3),
    p_V_vs_NH   = signif(co["Host_category2vertebrate", "p.value"], 3),
    p_H_vs_V    = signif(co2["Host_category2vertebrate", "p.value"], 3),
    LRT         = round(LRT, 2),
    p_global    = signif(p, 3),
    part_hote   = round(100 * V_hote  / V_tot, 1),
    part_phylo  = round(100 * V_phylo / V_tot, 1),
    part_residu = round(100 * V_res   / V_tot, 1),
    alerte      = ifelse(lam > 0.99, "lambda proche de 1 : instable", ""),
    row.names   = NULL
  )
}

# Perform PGLS analyses for each quantitative genomic characteristic
result <- rbind(
  mod1(log10(df$Total_genome_length),df, tree),
  mod1(log(df$nb_pseudogenes),df, tree),
  mod1(log(df$Intact_genes),df, tree),
  mod1(log(df$Total_genes),df, tree),
  mod1(log(df$coding_functional_length), df, tree),
  mod1(log(df$intergenic_length),df, tree),
  mod1(log(df$MGE_length), df, tree),
  mod1(log(df$nb_Trp), df, tree),
  mod1(logit(df$GC), df, tree),
  mod1(logit(df$proportion_pseudogenes),df, tree),
  mod1(df$nb_virulence, df, tree),
  mod1(logit(df$MGE_fraction), df, tree),
  mod1(log(df$Trp_fraction_genome), df, tree),
  mod1(log1p(df$LRR_ORF), df, tree),
  mod1(log1p(df$TPR_ORF), df, tree),
  mod1(log1p(df$ANK_ORF), df, tree)
)
result
```

### 2.2. Phylogenetic logistic mixed models (GMMAT) analyses

Given the large proportion of genomes lacking `RAGE` and `RAGE-like islands` or `putative prophages`, these genomic characteristics were analyzed as binary traits rather than quantitative traits. This approach aimed to determine whether the occurrence of these MGEs was associated with isolation source after accounting for phylogenetic relatedness. The original quantitative variables were converted into binary variables, with 0 indicating absence and 1 indicating the presence of at least one element.

| Genomic characteristic | Original variable | Transformation |
|---|---|---|
| Occurrence of RAGE and RAGE-like islands | `RAGEsl_fraction_genome` | Binarization (0 vs. > 0) |
| Occurrence of putative prophages | `predicted_number_phage_PHASTEST` | Binarization (0 vs. > 0) |

Phylogenetic logistic mixed models were fitted using the `GMMAT (v1.5.0)` package. Isolation source was included as a fixed effect, while phylogenetic relatedness was accounted for through a phylogenetically structured random effect.

The model can be expressed as follows:

$$
Y_i \sim \mathrm{Bernoulli}(p_i)
$$

$$
\mathrm{logit}(p_i) = X_i\beta + u_i
$$

$$
u \sim \mathcal{N}(0,\tau A)
$$

where: $Y_i$ is the presence or absence of the investigated MGE category in genome $i$, $p_i$ is the probability of occurrence of the investigated MGE category, $X_i$ describes the isolation source of genome $i$, $\beta$ represents the estimated regression coefficients, $u_i$ represents the phylogenetically structured random effect, $\tau$ is the phylogenetic variance component, and $A$ is the phylogenetic correlation matrix derived from the phylogenetic tree.

Global associations with isolation source were assessed using a multivariate `Wald chi-square` test. Pairwise comparisons between isolation source categories were performed using `Wald z-tests`.

Phylogenetic dependence was quantified using the phylogenetic intraclass correlation coefficient (ICC), calculated as the proportion of residual variance attributable to the phylogenetically structured random effect on the latent logistic scale:

$$
ICC = \frac{\tau}{\tau + \pi^2/3}
$$

where $\tau$ is the estimated phylogenetic variance component and $\pi^2/3$ is the theoretical residual variance on the latent logistic scale.

The ICC ranges from 0 to 1, with values approaching 1 indicating stronger phylogenetic dependence.

As for the PGLS analyses, an approximate variance decomposition was calculated to estimate the relative contributions of isolation source, phylogenetic dependence, and residual variation. The total variance on the latent scale was estimated as:

$$
V_{\mathrm{total}} = V_{\mathrm{host}} + V_{\mathrm{phylo}} + V_{\mathrm{res}}
$$

where $V_{\mathrm{host}}$ corresponds to the variance of the fitted values associated with isolation source, $V_{\mathrm{phylo}} = \tau$, and $V_{\mathrm{res}} = \pi^2/3$. 

The relative contribution of each component was expressed as a percentage of the total estimated variance.

A custom function was defined to perform phylogenetic logistic mixed model (`GMMAT`) analyses and extract regression coefficients, pairwise comparison p-values, global Wald test statistics and associated p-values, phylogenetic dependence (phylogenetic ICC), and estimated variance components.

```r
####R####
# Define a function to perform phylogenetic logistic mixed model (GMMAT) analyses
# y: binary response variable
# df: genomic dataset
# tree: phylogenetic tree
mod_bin <- function(y, df, tree) {
  nom <- paste(deparse(substitute(y)), collapse = "")
  # Exclude non-finite response values and prune the phylogenetic tree accordingly
  ok <- is.finite(y)
  if (any(!ok)) {
    tree <- drop.tip(tree, rownames(df)[!ok])
    y    <- y[ok]
    df   <- df[ok, , drop = FALSE]
  }
  d      <- df
  d$y    <- y
  d$Acro <- rownames(d)
  # Generate and reorder the phylogenetic correlation matrix
  A <- ape::vcv.phylo(tree, corr = TRUE)
  A <- A[d$Acro, d$Acro]
  # Define hematophagous hosts as an alternative reference category
  d2 <- d
  d2$Host_category2 <- relevel(d$Host_category2, ref = "Hematophageous")
  # Fit phylogenetic logistic mixed models
  m1 <- glmmkin(y ~ Host_category2, data = d,  kins = A, id = "Acro",
                family = binomial(link = "logit"))
  m2 <- glmmkin(y ~ Host_category2, data = d2, kins = A, id = "Acro",
                family = binomial(link = "logit"))
  # Assign coefficient names using the corresponding design matrices
  nms             <- colnames(model.matrix(~ Host_category2, data = d))
  names(m1$coefficients) <- nms
  dimnames(m1$cov)       <- list(nms, nms)
  nms2            <- colnames(model.matrix(~ Host_category2, data = d2))
  names(m2$coefficients) <- nms2
  dimnames(m2$cov)       <- list(nms2, nms2)
  # Define a function to extract coefficients and calculate Wald z-test p-values
  pval <- function(m, nm) {
    i <- which(names(m$coefficients) == nm)
    if (length(i) == 0) return(c(est = NA, p = NA))
    z <- m$coefficients[i] / sqrt(m$cov[i, i])
    c(est = unname(m$coefficients[i]), p = unname(2 * pnorm(-abs(z))))
  }
  # Perform pairwise comparisons between isolation source categories
  bH  <- pval(m1, "Host_category2Hematophageous")
  bV  <- pval(m1, "Host_category2vertebrate")
  bVH <- pval(m2, "Host_category2vertebrate")
  # Perform a global multivariate Wald chi-square test
  idx  <- which(names(m1$coefficients) %in%
                c("Host_category2Hematophageous", "Host_category2vertebrate"))
  b    <- m1$coefficients[idx]
  V    <- m1$cov[idx, idx, drop = FALSE]
  khi2 <- as.numeric(t(b) %*% solve(V) %*% b)
  p    <- pchisq(khi2, df = length(idx), lower.tail = FALSE)
  # Extract phylogenetic variance and calculate approximate variance components
  tau     <- m1$theta[length(m1$theta)]
  f       <- as.numeric(model.matrix(~ Host_category2, data = d) %*% m1$coefficients)
  V_hote  <- mean((f - mean(f))^2)
  V_res   <- pi^2 / 3
  V_tot   <- V_hote + tau + V_res
  # Compile the results into a summary table
  data.frame(
    variable    = nom,
    n           = nrow(d),
    n_exclus    = sum(!ok),
    ICC       = round(tau / (tau + V_res), 3),
    beta_H      = signif(bH["est"], 3),
    beta_V      = signif(bV["est"], 3),
    p_H_vs_NH   = signif(bH["p"], 3),
    p_V_vs_NH   = signif(bV["p"], 3),
    p_H_vs_V    = signif(bVH["p"], 3),
    Wald_chi2   = round(khi2, 2),
    p_global    = signif(p, 3),
    part_hote   = round(100 * V_hote / V_tot, 1),
    part_phylo  = round(100 * tau    / V_tot, 1),
    part_residu = round(100 * V_res  / V_tot, 1),
    row.names   = NULL
  )
}
```

Then, the phylogenetic logistic mixed model function was applied independently to the occurrence of `RAGE` and `RAGE-like islands`, and `putative prophages`:

```r
####R####
rage <- mod_bin(as.integer(df$RAGEsl_fraction_genome > 0), df, tree)
pnpp <- mod_bin(as.integer(df$predicted_number_phage_PHASTEST > 0), df, tree)
# Combine the results of the two phylogenetic logistic mixed models
result_GMMAT <- rbind(rage, pnpp)
result_GMMAT
```

#### Summary of phylogenetic model results and correction for multiple testing

Global p-values obtained from the `PGLS` and `GMMAT` analyses were adjusted for multiple testing using the `Benjamini–Hochberg (BH)` procedure.

```r
####R####
# Adjust global p-values for multiple testing
result_complete$p_global_BH <- signif(p.adjust(result_complete$p_global, method = "BH"), 3)
result_complete
```

Finally, the results of the `PGLS` and `GMMAT` analyses were compiled into the `Supplementary Table 3` containing the following information: type of statistical model (PGLS or GMMAT), global test statistic (likelihood ratio test or Wald chi-square test), global p-value associated with isolation source, Benjamini–Hochberg-adjusted global p-value, estimated relative contributions of isolation source, phylogeny, and residual variation, pairwise comparison p-values between isolation source categories, and estimated phylogenetic dependence (Pagel's $\lambda$ for PGLS or ICC for GMMAT).

### 2.3. Statistical analyses without accounting for phylogenetic relationships

To investigate the associations between genomic characteristics and isolation sources without accounting for phylogenetic relatedness, we fitted linear models. For each genomic characteristic, the full model including isolation source as an explanatory variable was compared with an intercept-only model using an `F-test`. Pairwise comparisons between isolation source categories were also performed, and the proportion of variance explained by isolation source was quantified using the coefficient of determination (`R²`). Unlike the phylogenetic logistic mixed model (GMMAT) analyses, `RAGE` and `RAGE-like islands` and `putative prophages` were here analyzed as quantitative traits using a modified logit transformation (`logit_eps`) and a `log1p` transformation, respectively.

```r
# Define a function to perform linear regressions without phylogenetic correction
# y: response variable
# df: genomic dataset
mod0 <- function(y, df) {
  d <- df
  d$y <- y
  # Fit the full and intercept-only linear models
  m1 <- lm(y ~ Host_category2, data = d)
  m0 <- lm(y ~ 1,              data = d)
  # Fit the same model using hematophagous hosts as the reference category
  # This allows the comparison between vertebrate and hematophagous hosts
  d2 <- d
  d2$Host_category2 <- relevel(d$Host_category2, ref = "Hematophageous")
  m2 <- lm(y ~ Host_category2, data = d2)
  # Extract regression coefficients and perform an F-test
  co  <- summary(m1)$coefficients
  co2 <- summary(m2)$coefficients
  a   <- anova(m0, m1)
  # Compile the results into a summary table
  data.frame(
    variable  = paste(deparse(substitute(y)), collapse = ""),
    p_global  = signif(a$`Pr(>F)`[2], 3),
    R2_pct    = round(100 * summary(m1)$r.squared, 1),
    beta_H    = signif(co["Host_category2Hematophageous", 1], 3),
    beta_V    = signif(co["Host_category2vertebrate", 1], 3),
    p_H_vs_NH = signif(co["Host_category2Hematophageous", 4], 3),
    p_V_vs_NH = signif(co["Host_category2vertebrate", 4], 3),
    p_H_vs_V  = signif(co2["Host_category2vertebrate", 4], 3),
    row.names = NULL
  )
}
```

The linear model function was applied independently to 18 quantitative genomic characteristics using the following transformations:

```r
# Define logit transformation functions
logit     <- function(p) log(p / (1 - p))
logit_eps <- function(p) { e <- min(p[p > 0]) / 2; log((p + e) / (1 - p + e)) }

# Perform linear regression analyses for each genomic characteristic
without_phylo <- rbind(
  mod0(log10(df$Total_genome_length),df),
  mod0(log(df$nb_pseudogenes),df),
  mod0(log(df$Intact_genes),df),
  mod0(log(df$Total_genes),df),
  mod0(log(df$coding_functional_length),df),
  mod0(log(df$intergenic_length),df),
  mod0(log(df$MGE_length),df),
  mod0(log(df$nb_Trp),df),
  mod0(logit(df$GC),df),
  mod0(logit(df$proportion_pseudogenes),df),
  mod0(df$nb_virulence,df),
  mod0(logit(df$MGE_fraction),df),
  mod0(logit(df$Trp_fraction_genome),df),
  mod0(log1p(df$LRR_ORF),df),
  mod0(log1p(df$TPR_ORF),df),
  mod0(log1p(df$ANK_ORF),df),
  mod0(logit_eps(df$RAGEsl_fraction_genome), df),
  mod0(log1p(df$predicted_number_phage_PHASTEST), df)
)
without_phylo
```

The results were compiled in the `Supplementary Table 2`.

### 2.4. Analysis restricted to a subset of 65 phylogenetically closely related genomes

To further investigate the associations between genomic characteristics and isolation sources within a more restricted phylogenetic framework, we repeated the analyses on a subset of 65 genomes belonging to eight phylogenetic groups (Spotted Fever, Scapularis, Helvetica, Transitional, Typhus, Canadensis, Adalia, and Belli). For the `PGLS` and `GMMAT`, we used the `phylo-modif-belli.nwk`. The results were compiled in the `Supplementary Table 4`.

## 3. Multivariate comparisons of genomic repertoires

#### 3.1. Comparison of metabolic profiles across phylogenetic groups and isolation sources

#### Phylogenetic groups

To investigate the diversity of metabolic repertoires across *Rickettsia* and *Tisiphia*, we compared genome-level metabolic module profiles using `Bray–Curtis` dissimilarities. Differences in metabolic profiles were investigated according to phylogenetic group and isolation source. To this end, metabolic module profiles were extracted from the `FULL_v2_synthesis.txt` file (obtained from KEGG analyses, see section [04](../04-Patwhays_with_KEGG)), while phylogenetic group and isolation source information were obtained from the `metadata.txt` file:

```r
####R####
library(dplyr)
library(tibble)
library(vegan)
library(ggplot2)
library(FSA)
library(multcompView)

# Import metabolic module profiles
df <- read.delim("~/FULL_v2_synthesis.txt", stringsAsFactors = FALSE)
df[, 4:ncol(df)] <- lapply(df[, 4:ncol(df)], function(x) as.numeric(gsub(",", ".", x)))
# Import genome metadata
metadata <- read.delim("D:/THESE_Julien/Papier_Rickettsia_genomic_evolution/metabolism/metadata.txt", stringsAsFactors = FALSE)
# Generate a genome-by-module matrix
mat <- df %>%
  select(module_name, 4:ncol(df)) %>%
  column_to_rownames("module_name")
mat <- as.data.frame(t(mat))
# Match genome identifiers between the metabolic matrix and metadata
common <- intersect(rownames(mat), metadata$Acro)
mat_f <- mat[common, ]
metadata_f <- metadata %>%
  filter(Acro %in% common) %>%
  column_to_rownames("Acro")
# Reorder metadata according to the metabolic matrix
metadata_f <- metadata_f[rownames(mat_f), ]
stopifnot(all(rownames(mat_f) == rownames(metadata_f)))
```

Then, pairwise dissimilarities between genome-level metabolic profiles were calculated using the `Bray–Curtis` dissimilarity index using the `vegan` package:

```r
####R####
dist_bc <- vegdist(mat_f, method = "bray")
```

To determine whether metabolic profiles differed among phylogenetic groups, a permutational multivariate analysis of variance (PERMANOVA) was performed with 999 permutations.

```r
####R####
# Test the association between metabolic profiles and phylogenetic group
adonis2(dist_bc ~ Phylogenetic_group, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2      F Pr(>F)  
Model    12 0.042166 0.23244 1.9684  0.012 *
Residual 78 0.139242 0.76756                
Total    90 0.181408 1.00000                
```

A principal coordinate analysis (`PCoA`) was performed on the Bray–Curtis dissimilarity matrix to visualize similarities and differences in metabolic profiles among genomes. Genomes were projected onto the first two principal coordinate axes and colored according to their phylogenetic group:

```r
####R####
# Perform principal coordinate analysis
pcoa <- cmdscale(dist_bc, eig = TRUE, k = 2)
# Compile principal coordinates and associated metadata
pcoa_df <- data.frame(Axis1 = pcoa$points[,1], Axis2 = pcoa$points[,2], Phylogenetic_group = metadata_f$Phylogenetic_group, Host_category2 = metadata_f$Host_category2)
# Calculate the proportion of variation associated with each axis
pcoa <- cmdscale(dist_bc, eig = TRUE, k = 2)
eig <- pcoa$eig
variance_explained <- eig / sum(eig)
variance_explained[1:2]
paste0("Axis1: ", round(100 * variance_explained[1], 2), "%")
paste0("Axis2: ", round(100 * variance_explained[2], 2), "%")
# Define colors associated with phylogenetic groups
colors_phylo <- c("SFG" = "#000000", "buchneri" = "#99CC33", "helvetica" = "#000099", "transitional" = "#FF9999", "typhus" = "#990066", "canadensis" = "#CC0000", "adalia" = "#00FFFF", "belli" = "#006600", "meloidae" = "#006666",
  "rhyzobius" = "darkorange", "limoniae" = "#6600CC", "leech" = "#CC99FF", "other_tisiphia" = "#CC9999")
cols <- adjustcolor(colors_phylo[pcoa_df$Phylogenetic_group], alpha.f = 0.85)
# Visualize metabolic profiles according to phylogenetic group
plot(pcoa_df$Axis1, pcoa_df$Axis2,
     col = cols,
     pch = 15,
     cex = 2.2,
     xlab = "PCoA1", ylab = "PCoA2")
```
```
> variance_explained[1:2]
[1] 0.6809430 0.1796605
```

#### Isolation source

Here, the association between metabolic profiles and isolation source was investigated using the same general analytical framework as that described for phylogenetic groups.

The PERMANOVA performed using 999 permutations:

```r
####R####
# Test the association between metabolic profiles and isolation source
adonis2(dist_bc ~ Host_category2, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2      F Pr(>F)  
Model     2 0.009448 0.05208 2.4174  0.053 .
Residual 88 0.171960 0.94792                
Total    90 0.181408 1.00000  
```

The visualization:

```r
####R####
# Perform principal coordinate analysis
pcoa <- cmdscale(dist_bc, eig = TRUE, k = 2)
# Compile principal coordinates and associated metadata
pcoa_df <- data.frame(Axis1 = pcoa$points[,1], Axis2 = pcoa$points[,2], Phylogenetic_group = metadata_f$Phylogenetic_group, Host_category2 = metadata_f$Host_category2)
# Define colors associated with isolation source categories
colors_host <- c("vertebrate" = "#CC0000", "Hematophageous" = "#000000", "Non_Hematophageous" = "#00FFFF")
pcoa_df$Host_category2 <- factor(pcoa_df$Host_category2, levels = names(colors_host))
cols <- adjustcolor(colors_host[pcoa_df$Host_category2], alpha.f = 0.85)
# Visualize metabolic profiles according to isolation source
plot(pcoa_df$Axis1, pcoa_df$Axis2, col = cols, pch = 15, cex = 2.2)
```

#### 3.2. Comparison of secretion system and virulence factor repertoires

Here, we used the `matrix_SS_virulence_factors.txt` which includes a secretion system synthesis and putative virulence list for each genome (obtained from KEGG analyses, see section [04](../04-Patwhays_with_KEGG), and from gene target analyses, see section [06](../06-Target_gene_analysis)).

```r
####R####
library(ape)
library(vegan)
library(ggplot2)
df <- read.delim("~/matrix_SS_virulence_factors.txt", stringsAsFactors = FALSE)
rownames(df) <- make.unique(paste(df$Category, df$abb, sep = "_"))
df$Category <- NULL
df$abb <- NULL
df[df > 0] <- 1
mat_f <- t(df)
metadata <- read.delim("D:/THESE_Julien/Papier_Rickettsia_genomic_evolution/Secretion_systems/stats/metadata.txt", stringsAsFactors = FALSE)
metadata <- metadata[match(rownames(mat_f), metadata$Acro), ]
stopifnot(all(rownames(mat_f) == metadata$Acro))

# Calculate Bray–Curtis dissimilarities
dist_bray <- vegdist(mat_f, method = "bray")

# Perform principal coordinate analysis
pcoa_res <- pcoa(dist_bray)
eig <- pcoa_res$values$Relative_eig
eig <- eig[eig > 0]
pcoa_df <- data.frame(Axis1 = pcoa_res$vectors[,1], Axis2 = pcoa_res$vectors[,2], Phylogenetic_group = metadata$Phylogenetic_group, Host_category2 = metadata$Host_category2)
```

### Phylogenetic groups

```r
####R####
# Perform PERMANOVA
adonis2(dist_jac ~ Phylogenetic_group, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2    F Pr(>F)    
Model    12  0.33809 0.46326 5.61  0.001 ***
Residual 78  0.39172 0.53674                
Total    90  0.72981 1.00000                
```

Visualization:

```r
####R####
# Define phylogenetic group colors
colors_phylo <- c("SFG" = "#000000",  "buchneri" = "#99CC33",  "helvetica" = "#000099",  "transitional" = "#FF9999", "typhus" = "#990066",  "canadensis" = "#CC0000",  "adalia" = "#00FFFF",  "belli" = "#006600",  "meloidae" = "#006666",
                  "rhyzobius" = "darkorange",  "limoniae" = "#6600CC",  "leech" = "#CC99FF",  "other_tisiphia" = "#CC9999")
# Visualize PCoA results
ggplot(pcoa_df, aes(Axis1, Axis2, color = Phylogenetic_group)) + geom_point(size = 5, alpha = 0.80, shape=15) + scale_color_manual(values = colors_phylo) + theme_classic(),  labs(color = "Phylogenetic group")
```

### Isolation sources

```r
####R####
# Perform PERMANOVA
adonis2(dist_jac ~ Host_category2, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2      F Pr(>F)    
Model     2  0.18832 0.25804 15.303  0.001 ***
Residual 88  0.54149 0.74196                  
Total    90  0.72981 1.00000                  
```

Visualization:

```r
####R####
colors_host <- c("vertebrate" = "#CC0000","Hematophageous" = "#000000", "Non_Hematophageous" = "#00FFFF")
ggplot(pcoa_df, aes(Axis1, Axis2, color = Host_category2)) + geom_point(size = 5, alpha = 0.80, shape=15) + scale_color_manual(values = colors_host) +  theme_classic() + labs(color = "Host category")
```

#### 3.3. Comparison of mobile genetic element repertoires

Here, we used the `MGE_symbiotic_genes_stats.txt` file, which includes the number of each MGE categories (plasmids, RAGE, RAGE-like islands, IS-associated transposases and putative prophages) for each genome (see sections [06](../06-Target_gene_analysis), [07](../07-RAGE), [08](../08-Phages_%26_defense) and [09](../09-Transposases%20and%20MGE%20length%20estimation).

```r
####R####
library(ape)
library(vegan)
library(ggplot2)
df <- read.delim("~/MGE_symbiotic_genes_stats.txt", dec=",", stringsAsFactors = FALSE)
metadata <- read.delim("~/metadata.txt", stringsAsFactors = FALSE)
# keep only MGE categories
cols_keep <- c("nb_plasmids", "nb_RAGE", "nb_RAGE_island", "nb_Trp", "predicted_number_phage_PHASTEST")
df <- df[, c("Acro", cols_keep)]
metadata <- metadata[match(df$Acro, metadata$Acro), ]
stopifnot(all(df$Acro == metadata$Acro))
mat_f <- df[, cols_keep]
rownames(mat_f) <- df$Acro
# Transform MGE counts and calculate Bray–Curtis dissimilarities
mat_log <- log1p(mat_f)
dist_bc <- vegdist(mat_log, method = "bray")
# Perform principal coordinate analysis
pcoa_res <- pcoa(dist_bc)
eig <- pcoa_res$values$Relative_eig
eig <- eig[eig > 0]
pcoa_df <- data.frame(Axis1 = pcoa_res$vectors[,1], Axis2 = pcoa_res$vectors[,2], Phylogenetic_group = metadata$Phylogenetic_group, Host_category2 = metadata$Host_category2)
```

### Phylogenetic groups

```r
####R####
# Perform PERMANOVA
adonis2(dist_bc ~ Phylogenetic_group, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2      F Pr(>F)    
Model    12   4.5397 0.48394 6.0954  0.001 ***
Residual 78   4.8410 0.51606                  
Total    90   9.3806 1.00000   
```

Visualization:

```r
####R####
colors_phylo <- c("SFG" = "#000000", "buchneri" = "#99CC33", "helvetica" = "#000099", "transitional" = "#FF9999", "typhus" = "#990066", "canadensis" = "#CC0000", "adalia" = "#00FFFF", "belli" = "#006600", "meloidae" = "#006666",
                  "rhyzobius" = "darkorange", "limoniae" = "#6600CC", "leech" = "#CC99FF", "other_tisiphia" = "#CC9999")
ggplot(pcoa_df, aes(Axis1, Axis2, color = Phylogenetic_group)) + geom_point(size = 5, alpha = 0.80, shape=15) + scale_color_manual(values = colors_phylo) + theme_classic() + labs(x = paste0("PCoA1 (", round(eig[1]*100,1), "%)"), y = paste0("PCoA2 (", round(eig[2]*100,1), "%)"), color = "Phylogenetic group")
```

### Isolation sources

```r
####R####
# Perform PERMANOVA
adonis2(dist_bc ~ Host_category2, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2      F Pr(>F)    
Model     2   2.4487 0.26104 15.543  0.001 ***
Residual 88   6.9319 0.73896                  
Total    90   9.3806 1.00000                  
```

Visualization:

```r
####R####
colors_host <- c("vertebrate" = "#CC0000", "Hematophageous" = "#000000", "Non_Hematophageous" = "#00FFFF")
ggplot(pcoa_df, aes(Axis1, Axis2, color = Host_category2)) + geom_point(size = 5, alpha = 0.80, shape=15) + scale_color_manual(values = colors_host) + theme_classic() + labs(x = paste0("PCoA1 (", round(eig[1]*100,1), "%)"), y = paste0("PCoA2 (", round(eig[2]*100,1), "%)"), color = "Host category")
```

#### 3.4. Comparison of putative symbiosis-associated gene repertoires

Here, we used the `MGE_symbiotic_genes_stats.txt` file, which includes counts of putative symbiosis-associated genes and gene clusters for each genome (CIF, OTU, Ulp1, ANK, LRR, TPR, Undecim, RiPP and NRPS). Counts were log1p-transformed before calculating Bray–Curtis dissimilarities.

```r
####R####
library(ape)
library(vegan)
library(ggplot2)
df <- read.delim("~/MGE_symbiotic_genes_stats.txt", dec=",", stringsAsFactors = FALSE)
metadata <- read.delim("~/metadata.txt", stringsAsFactors = FALSE)

cols_keep <- c("CIF", "OTU_ORF", "Ulp1_ORF", "ANK_ORF", "LRR_ORF", "TPR_ORF", "Undecim_cluster", "RiPP", "NRPS")
df <- df[, c("Acro", cols_keep)]
metadata <- metadata[match(df$Acro, metadata$Acro), ]
stopifnot(all(df$Acro == metadata$Acro))
mat_f <- df[, cols_keep]
rownames(mat_f) <- df$Acro

# Transform counts and calculate Bray–Curtis dissimilarities
mat_log <- log1p(mat_f)
dist_bc <- vegdist(mat_log, method = "bray")

# Perform principal coordinate analysis
pcoa_res <- pcoa(dist_bc)
eig <- pcoa_res$values$Relative_eig
eig <- eig[eig > 0]
pcoa_df <- data.frame(Axis1 = pcoa_res$vectors[,1], Axis2 = pcoa_res$vectors[,2], Phylogenetic_group = metadata$Phylogenetic_group, Host_category2 = metadata$Host_category2)
```

### Phylogenetic groups

```r
####R####
# Perform PERMANOVA
adonis2(dist_bc ~ Phylogenetic_group, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2      F Pr(>F)    
Model    12   1.8910 0.62763 10.956  0.001 ***
Residual 78   1.1219 0.37237                  
Total    90   3.0129 1.00000                  
```

Visualization:

```r
####R####
colors_phylo <- c("SFG" = "#000000", "buchneri" = "#99CC33", "helvetica" = "#000099", "transitional" = "#FF9999", "typhus" = "#990066", "canadensis" = "#CC0000", "adalia" = "#00FFFF", "belli" = "#006600", "meloidae" = "#006666",
                  "rhyzobius" = "darkorange", "limoniae" = "#6600CC", "leech" = "#CC99FF", "other_tisiphia" = "#CC9999")
ggplot(pcoa_df, aes(Axis1, Axis2, color = Phylogenetic_group)) + geom_point(size = 5, alpha = 0.80, shape=15) + scale_color_manual(values = colors_phylo) + theme_classic() + labs(x = paste0("PCoA1 (", round(eig[1]*100,1), "%)"), y = paste0("PCoA2 (", round(eig[2]*100,1), "%)"), color = "Phylogenetic group")
```

### Isolation sources

```r
####R####
# Perform PERMANOVA
adonis2(dist_bc ~ Host_category2, data = metadata, permutations = 999)
```
```
         Df SumOfSqs      R2      F Pr(>F)    
Model     2  0.80458 0.26705 16.031  0.001 ***
Residual 88  2.20830 0.73295                  
Total    90  3.01288 1.00000                  
```

Visualization:

```r
####R####
colors_host <- c("vertebrate" = "#CC0000", "Hematophageous" = "#000000", "Non_Hematophageous" = "#00FFFF")
ggplot(pcoa_df, aes(Axis1, Axis2, color = Host_category2)) + geom_point(size = 5, alpha = 0.80, shape=15) + scale_color_manual(values = colors_host) + theme_classic() + labs(x = paste0("PCoA1 (", round(eig[1]*100,1), "%)"), y = paste0("PCoA2 (", round(eig[2]*100,1), "%)"), color = "Host category")
```

## 4. Other statistical analyses

Other statistical analyses performed in this study are described in their respective sections:

- `Pangenome`-related statistical analyses: section [03](../03-Pangenome%20and%20phylogenies).
- `Mantel` test: section [07](../07-RAGE).
- `Spearman correlation` analysis: section [08](../08-Phages_%26_defense).

