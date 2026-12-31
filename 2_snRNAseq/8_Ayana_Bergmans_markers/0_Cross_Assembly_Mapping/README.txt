
# 2026-07-24

#### create comparison table for the assembly we used and the Mazzetto to compare strain specific genes

# get protein sequences from NCBI for killifish 2015 assembly
https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/465/895/GCF_001465895.1_Nfu_20140520/

# get file from https://nfingb.leibniz-fli.de/ for Mazzetto gene definitions

# reverse blast
## makeblastdb -in GCF_001465895.1_Nfu_20140520_protein.faa -out Nfu_20140520_protein -dbtype prot -title "Killi 2015 Database"
blastp -query Nfu_20150522.genes_20150922.proteins.fa  -db /Volumes/BB_HQ_3/Brain_aging_Simons/scRNAseq/snRNAseq_Brain_Aging_Meta/Zebrafish_alignment/Nfu_20140520_protein -evalue 1e-10 -out 2026-07-25_Killifish_NCBI_FLI_BLAST_results.txt -best_hit_score_edge 0.05 -best_hit_overhang 0.25 -outfmt 6 -max_target_seqs 1
