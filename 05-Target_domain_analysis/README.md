# Identification of putative proteins containing specific domains

To identify putative proteins potentially involved in host–symbiont interactions and host modulation, we screened the predicted proteomes for specific protein domains using profile hidden Markov models (HMMs).

HMM searches were performed using `HMMER (v3.4)` (Eddy, 2011, <https://doi.org/10.1371/journal.pcbi.1002195>, <https://github.com/EddyRivasLab/hmmer>) against selected Pfam protein families available through the [InterPro resource](https://www.ebi.ac.uk/interpro/entry/pfam/). Depending on the domain architecture, either the best hit per protein or all detected hits were retained.

The following protein domains were investigated:

| Protein domain | Pfam accession |
|---|---|
| Ankyrin repeats (ANK) | PF00023 |
| Tetratricopeptide repeats (TPR) | PF00515, PF07719 |
| Leucine-rich repeats (LRR) | PF00560, PF07723, PF07725, PF12799, PF13306, PF13516, PF13855 |
| OTU-like cysteine protease (OTU) | PF02338 |
| Ulp1 protease (Peptidase C48) | PF02902 |
| High-mobility group (HMG) | PF00505, PF09011, PF14887 |
| Ribosome-inactivating protein (RIP) | Custom HMM profile (RIP_db.fa)|

## 1. Identification of proteins containing non-repeated domains

First, to identify putative proteins containing specific non-repeated domains, we screened the predicted proteomes using previously downloaded HMM profiles. For each protein, the best hit was retained based on its E-value, and the domain coordinates and total protein length were retrieved.

This approach was used for domains such as OTU-like cysteine proteases, Ulp1 proteases and HMG.

```bash
####bash####
# Here is the example for Ulp1

# Define the database and output names
DATABASE="Ulp1db"
Final_name="Ulp1matches"
db_number=PF02902

# Prepare the protein FASTA file and perform HMM searches
cat *.faa > All_proteins.faa

hmmsearch --tblout "${Final_name}"_All_proteins_resultats.tbl "${db_number}".hmm All_proteins.faa
hmmsearch --domtblout Work_"${Final_name}"_All_proteins_resultats.domtbl "${db_number}".hmm All_proteins.faa

# Extract the best hit per protein based on the E-value
awk '
  !/^#/ {
    prot = $1;
    evalue = $7;
    start = $20;
    end = $21;
    if (!(prot in best) || evalue+0 < best[prot]+0) {
      best[prot] = evalue;
      s[prot] = start;
      e[prot] = end;
    }
  }
  END {
    print "ProteinID\tEvalue\tStart\tEnd";
    for (p in best) {
      print p"\t"best[p]"\t"s[p]"\t"e[p];
    }
  }
' Work_"${Final_name}"_All_proteins_resultats.domtbl > Work_best_hits.tsv

# Retrieve the total length of each protein from the FASTA file
awk '/^>/ {
  if (seq) {
    print id "\t" length(seq);
  }
  id = substr($1, 2); seq = "";
  next;
}
{
  seq = seq $0;
}
END {
  if (seq) {
    print id "\t" length(seq);
  }
}' All_proteins.faa > Work_protein_lengths.tsv

# Combine HMM search results with protein lengths
sort -k1,1 Work_best_hits.tsv > Work_best_hits.sorted.tsv
sort -k1,1 Work_protein_lengths.tsv > Work_protein_lengths.sorted.tsv
join -t $'\t' -1 1 -2 1 Work_best_hits.sorted.tsv Work_protein_lengths.sorted.tsv > final_results.tmp
(echo -e "ProteinID\tEvalue\tStart\tEnd\tLength"; cat final_results.tmp) > "${Final_name}"_final_results.tsv
rm final_results.tmp

# Organize final results and intermediate files
mkdir results
mv "${Final_name}"_* results/
mkdir Work
mv Work* Work/
```
