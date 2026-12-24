# Statistical analyses

## 1. Genomic descriptions and simple correlations

#### Relationships between genome length, MGE content, number of coding genes and GC content 

We used the `global_statsG.txt` file which contains all general genomic metrics and metadata, to performed simple linear regression analyses between total genome length and selected genomic characteristics. We also investigated whether the genomic fractions occupied by specific MGE categories were associated with the overall genomic fraction occupied by MGEs.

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
global_stats <- read.delim("~/global_stats.txt", dec = ",",stringsAsFactors = FALSE, check.names = FALSE)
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

We performed a simple linear regression to determine whether DNA repair gene copy number was associated with the genomic fraction occupied by MGEs:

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

To determine whether `DAM` abundance was associated with overall `MGE` accumulation or specific `MGE` categories (RAGEs, transposases and putative prophages), we performed four independent simple linear regressions:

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

## 2. PcoA

## 3. Phylogenetic generalized least squares (PGLS) and Phylogenetic logistic mixed models (GMMAT)

## 4. Other tests

Pangenome associated statistical analyses -> section 03

Mantel test -> section 07

Spearman correlation -> section 08

