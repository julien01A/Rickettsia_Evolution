# Rickettsia_Evolution

### Determining the ANI and AAI

To determine the ANI of genomes, we perform an "all-vs-all" genome comparison using `fastANI (v.1.33)` (<https://github.com/ParBLiSS/FastANI>). For each genus, all the genomes in `.fna` format were placed in the same folder named `Rick_genomes/`. The script is as follow:

```
#### bash ####
# create a list of the genomes
ls /Rick_genomes/*.fna > Rick_genomes_list.txt
# run fastANI on this list
fastANI --ql Rick_genomes_list.txt --rl Rick_genomes_list.txt -o Rick_genomes_result_ani.txt -t 4
```

ezaai (v.1.2.4) (doi: <https://doi.org/10.1007/s12275-021-1154-0>, <https://github.com/endixk/ezaai>)
```
#### bash ####
# produce the db for each genome (in a loop)
for f in ./Genomes_EZAAI_Rick/*.faa; do
name="$(basename "${f%.faa}")"
ezaai convert -i "$f" -s prot -o "./db_EZAAI_Rick/${name}_db"
done
# calculations
ezaai calculate -i db_EZAAI_Rick/ -j db_EZAAI_Rick/ -o EZAAI_Rick_matrix_v1.txt -t 4
```
