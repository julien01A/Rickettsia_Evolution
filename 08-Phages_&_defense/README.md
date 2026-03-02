# Putative prophages: phage-related regions

### Prediction, gene content and structural characterization

Putative prophage content were assessed using the `PHAge Search Tool Enhanced Release`, so-called `PHASTER v.march2026` (Arndt et al. (2016), <https://doi.org/10.1093/nar/gkw387>, <https://phaster.ca/>). The `.fna` files of each genomes were submitted on `PHASTER`: Number of predicted prophage regions, completeness (Intact, Questionnable or Incomplete) and positions were retained.

For further investigations, we then subselected the "Intact" and "Questionnable" prophages from complete, or nearly complete, circularized *Rickettsia* and *Tisiphia* genomes. Putative prophage `.fna` sequences were retrieved and annotated using `prokka v1.14.6` (Seemann (2014), <https://doi.org/10.1093/bioinformatics/btu153>) using the `--kingdom Viruses` option followed by a comparison with the `Virus Remote Homologous Groups database (PHROGS)` (Terzian et al. (2021), <https://doi.org/10.1093/nargab/lqab067>, <https://phrogs.lmge.uca.fr/>):

```
####bash####
# download the PHROG database (https://phrogs.lmge.uca.fr/), decompress it, and combine all the proteins into a single file.
tar -xvzf FAA_phrog.tar.gz
cat FAA_phrog/*.faa > phrog_all.faa
# use diamond (v.2.0.9) to create the database
diamond makedb --in phrog_all.faa -d phrog_all
# annotate with prokka
for f in *.fna; do
    sample=$(basename "$f" .fna)
    echo "=== PROKKA : $sample ==="
    prokka --kingdom Viruses --outdir prokka_${sample} --prefix ${sample} $f
done
```

Hypothetical proteins or genes with unknown functions were compared using `BLASTp` (<https://blast.ncbi.nlm.nih.gov/Blast.cgi>) against the `NCBI database` to complete the annotation. 

Once the annotation of each putative prophage sequence was achieved, we found that most of these sequences encoded a `Major head protein`. This protein was then used to screen complete or nearly complete circularized *Rickettsia* and *Tisiphia* genomes using `OrthoFinder v2.5.4` (Emms & Kelly (2019), <https://doi.org/10.1186/s13059-019-1832-y>, <https://github.com/davidemms/OrthoFinder>) to check for potential "miss" from PHASTER:

```
####bash####
orthofinder -f ./genomes_faa/ -t 10 -S diamond

# genomes_faa/ contains the .faa files of the genomes, as well as Major_head_queries.fasta.
# Major_head_queries.fasta is provided in this GitHub folder.
```

Positive matches were then further investigated by retrieving the 50,000-nt nucleotide regions upstream and downstream of the newly identified Major head proteins in their respective genomes. The retrieved regions were subsequently annotated using the method described above.

