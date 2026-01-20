# Rickettsia_Evolution

# 0. Librairies
```{r, warning=FALSE, message=FALSE}

```


# 1. Bash code
```
# in local
conda activate ezaai

# produce the db for each genome (in a loop)
for f in ./Genomes_EZAAI_Rick/*.faa; do
name="$(basename "${f%.faa}")"
ezaai convert -i "$f" -s prot -o "./db_EZAAI_Rick/${name}_db"
done

# calculations
ezaai calculate -i db_EZAAI_Rick/ -j db_EZAAI_Rick/ -o EZAAI_Rick_matrix_v1.txt -t 4
```

# 2. R code
```{r}
library(tidyr)
library(dplyr)
library(heatmaply)
aai_data <- read.table("EZAAI_Rick_matrix_v1_racc.txt", header=T,fill=T,sep="\t",dec=",")
colnames(aai_data) <- c("Label_1", "Label_2", "AAI")
aai_matrix <- aai_data %>% pivot_wider(names_from = Label_2, values_from = AAI)
write.table(aai_matrix, "EZAAI_Rick_matrix_v1_matrix.txt", col.names = TRUE,row.names = FALSE, sep = "\t")

ezaai_data <- read.table("EZAAI_Rick_matrix_v1_matrix.txt",  header=T, fill=T, sep="\t", dec=",", row.names = 1)
my_palette <- colorRampPalette(c("grey40", "white","#4a6ad2"))
ezaai_mat <- as.matrix(sapply(ezaai_data, as.numeric))
heatmaply(ezaai_mat, colors = my_palette(100))
```
