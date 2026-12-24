# Identification of putative proteins containing specific domains

To identify putative proteins potentially involved in host–symbiont interactions and host modulation, we screened the predicted proteomes for specific protein domains using profile hidden Markov models (HMMs).

HMM searches were performed using `HMMER (v3.4)` (Eddy, 2011, <https://doi.org/10.1371/journal.pcbi.1002195>, <https://github.com/EddyRivasLab/hmmer>) against selected `Pfam` protein families available through the `InterPro resource` (<https://www.ebi.ac.uk/interpro/entry/pfam/>). Depending on the domain architecture, either the best hit or all detected hits per protein were extracted and compiled into preliminary tables for subsequent filtering (threshold: e-value<0.99) and analysis.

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

For protein domain families represented by multiple `Pfam` entries, such as `tetratricopeptide repeats (TPR)`, `leucine-rich repeats (LRR)`, and `high-mobility group (HMG)` domains, the different HMM profiles were concatenated into a single HMM file per domain family:

```bash
####bash####
# Combine Pfam HMM profiles associated with LRR domains
cat PF00560.hmm PF07723.hmm PF07725.hmm PF12799.hmm PF13306.hmm PF13516.hmm PF13855.hmm > LRR.hmm
```

All the `.hmm` files used for the analyses are deposited in this GitHub repository.

## 1. Identification of proteins containing non-repeated domains

First, to identify putative proteins containing specific non-repeated domains, we screened the predicted proteomes using previously downloaded HMM profiles. For each protein, the best hit was retained based on its E-value, and the domain coordinates and total protein length were retrieved. This approach was used for `OTU-like cysteine proteases`, `Ulp1 proteases` and `HMG` domains:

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

Note that no `HMG` domain-containing proteins were ultimately detected, suggesting their absence in *Rickettsia* and *Tisiphia*.

## 2. Identification of proteins containing repeated domains

Then, to identify putative proteins containing repeated domains, we retained all detected hits for each protein. The coordinates and length of each detected domain, as well as the total protein length, were retrieved. This approach was used for `ankyrin repeats (ANK)`, `tetratricopeptide repeats (TPR)`, and `leucine-rich repeats (LRR)`:

```bash
####bash####
# Here is the example for Ankyrins (ANK)

# Define the database and output names
DATABASE="ANKdb"
Final_name="ANKmatches"
db_number=PF00023

# Prepare the protein FASTA file and perform HMM searches
cat *.faa > All_proteins.faa
hmmsearch --tblout "${Final_name}"_All_proteins_resultats.tbl "${db_number}".hmm All_proteins.faa
hmmsearch --domtblout Work_"${Final_name}"_All_proteins_resultats.domtbl "${db_number}".hmm All_proteins.faa

# Retrieve the total length of each protein from the FASTA file
awk '/^>/ {
  if (seq) {
    print id "\t" length(seq);
  }
  id = substr($1, 2);
  gsub(/ .*/, "", id);
  seq = "";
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

# Extract all detected domain hits and calculate their lengths
awk '
  !/^#/ {
    prot = $1;
    evalue = $7;
    start = $20 + 0;
    end = $21 + 0;
    len = (end > start) ? end - start + 1 : start - end + 1;
    print prot "\t" evalue "\t" start "\t" end "\t" len;
  }
' Work_"${Final_name}"_All_proteins_resultats.domtbl > Work_all_hits.tsv

# Combine domain-level results with total protein lengths
sort -k1,1 Work_protein_lengths.tsv > Work_protein_lengths.sorted.tsv
sort -k1,1 Work_all_hits.tsv > Work_all_hits.sorted.tsv
join -t $'\t' -1 1 -2 1 Work_all_hits.sorted.tsv Work_protein_lengths.sorted.tsv > final_results.tmp
(echo -e "ProteinID\tEvalue\tStart\tEnd\tMatchLength\tProteinLength"; cat final_results.tmp) > "${Final_name}"_final_results.tsv
rm final_results.tmp

# Organize final results and intermediate files
mkdir results
mv "${Final_name}"_* results/
mkdir Work
mv Work* Work/
```

## 3. Identification of proteins containing specific domain combinations

To identify putative proteins exhibiting domain architectures similar to previously described host-modulating proteins, we investigated the co-occurrence of specific protein domains within the same protein sequence. The results of independent HMM searches were compared to identify proteins containing both ankyrin repeats and a specific protease domain. Proteins containing `ANK` and `Ulp1` domains were considered putative Oscar-like candidates (Katsuma et al. 2022, <https://doi.org/10.1038/s41467-022-34488-y>), whereas proteins containing `ANK` and `OTU` domains were considered putative Spaid-like candidates (Harumoto & Lemaitre, 2018, <https://doi.org/10.1038/s41586-018-0086-2>).

#### i. Identification of putative Oscar-like proteins (Ulp1 + ANK)

```bash
####bash####
# Define input files and output name
DOMAIN1="ANKmatches_final_results.tsv"
DOMAIN2="Ulp1matches_final_results.tsv"
OUTPUT="Ulp1_ANKmatches.tsv"

# Identify proteins containing both ANK and Ulp1 domains
echo -e "ProteinID\tDomaine\tEvalue\tStart\tEnd\tLength" > "$OUTPUT"
tail -n +2 "$DOMAIN1" | cut -f1 | sort > ids_DOMAIN1.txt
tail -n +2 "$DOMAIN2" | cut -f1 | sort > ids_DOMAIN2.txt
comm -12 ids_DOMAIN1.txt ids_DOMAIN2.txt > common_ids.txt

# Retrieve domain coordinates and associated E-values
grep -Ff common_ids.txt "$DOMAIN1" | awk -v domain="ANK" '{print $1"\t"domain"\t"$2"\t"$3"\t"$4"\t"$5}' >> "$OUTPUT"
grep -Ff common_ids.txt "$DOMAIN2" | awk -v domain="Ulp1" '{print $1"\t"domain"\t"$2"\t"$3"\t"$4"\t"$5}' >> "$OUTPUT"

# Sort results and remove intermediate files
sort -k1,1 "$OUTPUT" -o "$OUTPUT"
rm ids_DOMAIN1.txt ids_DOMAIN2.txt ANK_Ulp1_common_ids.txt
```

#### ii. Identification of putative Spaid-like proteins (OTU + ANK)

```bash
####bash####
# Define input files and output name
DOMAIN1="ANKmatches_final_results.tsv"
DOMAIN2="OTUmatches_final_results.tsv"
OUTPUT="OTU_ANKmatches.tsv"

# Identify proteins containing both ANK and OTU domains
echo -e "ProteinID\tDomaine\tEvalue\tStart\tEnd\tLength" > "$OUTPUT"
tail -n +2 "$DOMAIN1" | cut -f1 | sort > ids_DOMAIN1.txt
tail -n +2 "$DOMAIN2" | cut -f1 | sort > ids_DOMAIN2.txt
comm -12 ids_DOMAIN1.txt ids_DOMAIN2.txt > common_ids.txt

# Retrieve domain coordinates and associated E-values
grep -Ff common_ids.txt "$DOMAIN1" | awk -v domain="ANK" '{print $1"\t"domain"\t"$2"\t"$3"\t"$4"\t"$5}' >> "$OUTPUT"
grep -Ff common_ids.txt "$DOMAIN2" | awk -v domain="OTU" '{print $1"\t"domain"\t"$2"\t"$3"\t"$4"\t"$5}' >> "$OUTPUT"

# Sort results and remove intermediate files
sort -k1,1 "$OUTPUT" -o "$OUTPUT"
rm ids_DOMAIN1.txt ids_DOMAIN2.txt ANK_OTU_common_ids.txt
```

## 4. Identification of proteins using custom HMM profiles

To identify putative `ribosome-inactivating proteins (RIPs)`, we constructed a custom HMM profile from a reference sequence dataset (Moore & Ballinger, 2025, <https://doi.org/10.1093/ismejo/wraf174>). To this end, reference sequences were aligned using `MAFFT (v7.505)` implemented within `UGENE (v52.0)` (<https://ugene.net/>, <https://doi.org/10.1093/bioinformatics/bts091>) to create a `RIP_db.fa` file. The custom HMM profile was subsequently used to screen the predicted proteomes, retaining the best hit per protein and retrieving the associated E-value, domain coordinates, and total protein length:

```bash
####bash####
# Define the custom reference database and output name
DATABASE="RIP_db"
Final_name="RIPmatches"

# Generate a multiple sequence alignment and build a custom HMM profile
mafft "${DATABASE}.fa" > "${DATABASE}_alignement.fasta"
hmmbuild "${DATABASE}_domaine.hmm" "${DATABASE}_alignement.fasta"

# Combine predicted proteomes and perform HMM searches
cat *.faa > All_proteins.faa
hmmsearch --tblout "${Final_name}"_All_proteins_resultats.tbl "${DATABASE}"_domaine.hmm All_proteins.faa
hmmsearch --domtblout Work_"${Final_name}"_All_proteins_resultats.domtbl "${DATABASE}"_domaine.hmm All_proteins.faa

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

# Organize sequence files, final results, intermediate files, and reference database
mkdir fna
mv *.fna fna/
mkdir faa
mv *.faa faa/
mkdir results
mv "${Final_name}"_* results/
mkdir Work
mv Work* Work/
mkdir db
mv "${DATABASE}"* db/
```

Note that no putative `RIP` domains were detected in only three *Rickettsia* genomes belonging to the canadensis group and in one *Tisiphia* genome. However, the relatively high E-values (ranging from 0.016 to 0.29) suggest that these detections remain uncertain and that `RIP` domains are likely largely absent across *Rickettsia* and *Tisiphia*.

## 5. Further characterization of protein domain architecture

Finally, once candidate domain-containing proteins have been identified, we further investigated their protein domain architecture to identify additional conserved domains and refine their putative functional annotation using the `HHpred` web server (<https://toolkit.tuebingen.mpg.de/tools/hhpred>, <https://doi.org/10.1093/nar/gki408>) with default parameters, querying the following databases: `SCOPe70 (v2.08)`, `Pfam-A (v37.0)`, `SMART (v6.0)` and `COG/KOG (v1.0)`.

