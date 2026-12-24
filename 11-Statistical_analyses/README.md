# Statistical analyses

## 1. Genomic descriptions and simple correlations

#### Relationships between genome length, MGE content, number of coding genes and GC content 

We used the `global_statsG.txt` file to performed simple linear regression analyses between total genome length and selected genomic characteristics. We also investigated whether the genomic fractions occupied by specific MGE categories were associated with the overall genomic fraction occupied by MGEs.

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

#### MGE and DNA repair repertoire

## 2. PcoA

## 3. Phylogenetic generalized least squares (PGLS) and Phylogenetic logistic mixed models (GMMAT)

## 4. Other tests

Pangenome associated statistical analyses -> section 03

Mantel test -> section 07

Spearman correlation -> section 08

