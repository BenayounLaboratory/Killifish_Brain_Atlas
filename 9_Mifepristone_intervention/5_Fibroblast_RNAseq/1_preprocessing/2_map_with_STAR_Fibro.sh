KREF='/Volumes/BB_HQ_3/Brain_aging_Simons/PUBLIC/Bulk_Brain/STAR/GCF_001465895.1_MASKED_withFishTEDB_NR'


#### Cohort 1 (11/17/2026)
# map with STAR
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GR_Mif1_S9218_0001_0010_R1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_GR_Mif1_S9218_0001_0010_R2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GR_Mif1_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GR_Mif2_S9218_0001_0011_R1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_GR_Mif2_S9218_0001_0011_R2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GR_Mif2_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GR_Mif3_S9218_0001_0012_R1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_GR_Mif3_S9218_0001_0012_R2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GR_Mif3_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GR_Veh1_S9218_0001_0004_R1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_GR_Veh1_S9218_0001_0004_R2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GR_Veh1_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GR_Veh2_S9218_0001_0005_R1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_GR_Veh2_S9218_0001_0005_R2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GR_Veh2_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GR_Veh3_S9218_0001_0006_R1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_GR_Veh3_S9218_0001_0006_R2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GR_Veh3_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GFP_Mif1_S9218_0001_0007_R1_val_1.fq.gz   ../FASTQ_HardTrim/Killi_Fibro_GFP_Mif1_S9218_0001_0007_R2_val_2.fq.gz  --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GFP_Mif1_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GFP_Mif2_S9218_0001_0008_R1_val_1.fq.gz   ../FASTQ_HardTrim/Killi_Fibro_GFP_Mif2_S9218_0001_0008_R2_val_2.fq.gz  --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GFP_Mif2_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GFP_Mif3_S9218_0001_0009_R1_val_1.fq.gz   ../FASTQ_HardTrim/Killi_Fibro_GFP_Mif3_S9218_0001_0009_R2_val_2.fq.gz  --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GFP_Mif3_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GFP_Veh1_S9218_0001_0001_R1_val_1.fq.gz   ../FASTQ_HardTrim/Killi_Fibro_GFP_Veh1_S9218_0001_0001_R2_val_2.fq.gz  --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GFP_Veh1_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GFP_Veh2_S9218_0001_0002_R1_val_1.fq.gz   ../FASTQ_HardTrim/Killi_Fibro_GFP_Veh2_S9218_0001_0002_R2_val_2.fq.gz  --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GFP_Veh2_STAR_  
#STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_GFP_Veh3_S9218_0001_0003_R1_val_1.fq.gz   ../FASTQ_HardTrim/Killi_Fibro_GFP_Veh3_S9218_0001_0003_R2_val_2.fq.gz  --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_GFP_Veh3_STAR_  


# # count over genes/TE (include fractional counts for multimappers: -M --fraction)
# featureCounts -t exon -D 1500 -p -M --fraction -T 3 -s 0 -a /Volumes/BB_HQ_3/Brain_aging_Simons/PUBLIC/Bulk_Brain/STAR/2021-12-02_GCF_001465895.1_MASKED_withFishTEDB_NR.gtf -o 2026-11-17_Killifish_Fibro_GR_Mif_RNAseq_counts.txt \
#      Killi_Fibro_GFP_Veh1_STAR_Aligned.sortedByCoord.out.bam  \
#      Killi_Fibro_GFP_Veh2_STAR_Aligned.sortedByCoord.out.bam  \
#      Killi_Fibro_GFP_Veh3_STAR_Aligned.sortedByCoord.out.bam  \
#      Killi_Fibro_GR_Veh1_STAR_Aligned.sortedByCoord.out.bam   \
#      Killi_Fibro_GR_Veh2_STAR_Aligned.sortedByCoord.out.bam   \
#      Killi_Fibro_GR_Veh3_STAR_Aligned.sortedByCoord.out.bam   \
#      Killi_Fibro_GFP_Mif1_STAR_Aligned.sortedByCoord.out.bam  \
#      Killi_Fibro_GFP_Mif2_STAR_Aligned.sortedByCoord.out.bam  \
#      Killi_Fibro_GFP_Mif3_STAR_Aligned.sortedByCoord.out.bam  \
#      Killi_Fibro_GR_Mif1_STAR_Aligned.sortedByCoord.out.bam   \
#      Killi_Fibro_GR_Mif2_STAR_Aligned.sortedByCoord.out.bam   \
#      Killi_Fibro_GR_Mif3_STAR_Aligned.sortedByCoord.out.bam

#### Cohort 2 (12/24/2026)
# # map with STAR
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Mif1_1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Mif1_2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GFP_Mif1_  
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Mif2_1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Mif2_2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GFP_Mif2_  
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Mif3_1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Mif3_2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GFP_Mif3_  
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Veh1_1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Veh1_2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GFP_Veh1_  
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Veh2_1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Veh2_2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GFP_Veh2_  
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Veh3_1_val_1.fq.gz    ../FASTQ_HardTrim/Killi_Fibro_cohort2_GFP_Veh3_2_val_2.fq.gz   --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GFP_Veh3_  
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Mif1_1_val_1.fq.gz     ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Mif1_2_val_2.fq.gz    --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GR_Mif1_ 
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Mif2_1_val_1.fq.gz     ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Mif2_2_val_2.fq.gz    --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GR_Mif2_ 
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Mif3_1_val_1.fq.gz     ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Mif3_2_val_2.fq.gz    --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GR_Mif3_ 
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Veh1_1_val_1.fq.gz     ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Veh1_2_val_2.fq.gz    --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GR_Veh1_ 
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Veh2_1_val_1.fq.gz     ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Veh2_2_val_2.fq.gz    --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GR_Veh2_ 
# STAR --genomeDir $KREF --readFilesIn ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Veh3_1_val_1.fq.gz     ../FASTQ_HardTrim/Killi_Fibro_cohort2_GR_Veh3_2_val_2.fq.gz    --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4 --readFilesCommand gzcat --runThreadN 1 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate  --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix Killi_Fibro_cohort2_GR_Veh3_ 


## count over genes/TE (include fractional counts for multimappers: -M --fraction)
#featureCounts -t exon -D 1500 -p -M --fraction -T 3 -s 0 -a /Volumes/BB_HQ_3/Brain_aging_Simons/PUBLIC/Bulk_Brain/STAR/2021-12-02_GCF_001465895.1_MASKED_withFishTEDB_NR.gtf -o 2026-12-24_Killifish_Fibro_GR_Mif_Cohort2_RNAseq_counts.txt \
#     Killi_Fibro_cohort2_GFP_Veh1_Aligned.sortedByCoord.out.bam \
#     Killi_Fibro_cohort2_GFP_Veh2_Aligned.sortedByCoord.out.bam \
#     Killi_Fibro_cohort2_GFP_Veh3_Aligned.sortedByCoord.out.bam \
#     Killi_Fibro_cohort2_GR_Veh1_Aligned.sortedByCoord.out.bam  \
#     Killi_Fibro_cohort2_GR_Veh2_Aligned.sortedByCoord.out.bam  \
#     Killi_Fibro_cohort2_GR_Veh3_Aligned.sortedByCoord.out.bam  \
#     Killi_Fibro_cohort2_GFP_Mif1_Aligned.sortedByCoord.out.bam \
#     Killi_Fibro_cohort2_GFP_Mif2_Aligned.sortedByCoord.out.bam \
#     Killi_Fibro_cohort2_GFP_Mif3_Aligned.sortedByCoord.out.bam \
#     Killi_Fibro_cohort2_GR_Mif1_Aligned.sortedByCoord.out.bam  \
#     Killi_Fibro_cohort2_GR_Mif2_Aligned.sortedByCoord.out.bam  \
#     Killi_Fibro_cohort2_GR_Mif3_Aligned.sortedByCoord.out.bam  


# put both cohorts in 1 file for combined analysis
featureCounts -t exon -D 1500 -p -M --fraction -T 3 -s 0 -a /Volumes/BB_HQ_3/Brain_aging_Simons/PUBLIC/Bulk_Brain/STAR/2021-12-02_GCF_001465895.1_MASKED_withFishTEDB_NR.gtf -o 2026-12-24_Killifish_Fibro_GR_Mif_2cohorts_RNAseq_counts.txt \
      Killi_Fibro_GFP_Veh1_STAR_Aligned.sortedByCoord.out.bam         \
      Killi_Fibro_GFP_Veh2_STAR_Aligned.sortedByCoord.out.bam         \
      Killi_Fibro_GFP_Veh3_STAR_Aligned.sortedByCoord.out.bam         \
      Killi_Fibro_cohort2_GFP_Veh1_Aligned.sortedByCoord.out.bam \
      Killi_Fibro_cohort2_GFP_Veh2_Aligned.sortedByCoord.out.bam \
      Killi_Fibro_cohort2_GFP_Veh3_Aligned.sortedByCoord.out.bam \
      Killi_Fibro_GR_Veh1_STAR_Aligned.sortedByCoord.out.bam          \
      Killi_Fibro_GR_Veh2_STAR_Aligned.sortedByCoord.out.bam          \
      Killi_Fibro_GR_Veh3_STAR_Aligned.sortedByCoord.out.bam          \
      Killi_Fibro_cohort2_GR_Veh1_Aligned.sortedByCoord.out.bam  \
      Killi_Fibro_cohort2_GR_Veh2_Aligned.sortedByCoord.out.bam  \
      Killi_Fibro_cohort2_GR_Veh3_Aligned.sortedByCoord.out.bam  \
      Killi_Fibro_GFP_Mif1_STAR_Aligned.sortedByCoord.out.bam         \
      Killi_Fibro_GFP_Mif2_STAR_Aligned.sortedByCoord.out.bam         \
      Killi_Fibro_GFP_Mif3_STAR_Aligned.sortedByCoord.out.bam         \
      Killi_Fibro_cohort2_GFP_Mif1_Aligned.sortedByCoord.out.bam \
      Killi_Fibro_cohort2_GFP_Mif2_Aligned.sortedByCoord.out.bam \
      Killi_Fibro_cohort2_GFP_Mif3_Aligned.sortedByCoord.out.bam \
      Killi_Fibro_GR_Mif1_STAR_Aligned.sortedByCoord.out.bam          \
      Killi_Fibro_GR_Mif2_STAR_Aligned.sortedByCoord.out.bam          \
      Killi_Fibro_GR_Mif3_STAR_Aligned.sortedByCoord.out.bam          \
      Killi_Fibro_cohort2_GR_Mif1_Aligned.sortedByCoord.out.bam  \
      Killi_Fibro_cohort2_GR_Mif2_Aligned.sortedByCoord.out.bam  \
      Killi_Fibro_cohort2_GR_Mif3_Aligned.sortedByCoord.out.bam  
     

