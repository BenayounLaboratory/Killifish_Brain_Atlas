# ### use trimgalore to recapitulate the behavior of fastx_trimmer (doesn't run on newer macos)

# ### cut 9 based on bias
### Cohort 1
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GFP_Mif1_S9218_0001_0007_R1.fastq.gz   ../FASTQ/Killi_Fibro_GFP_Mif1_S9218_0001_0007_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GFP_Mif2_S9218_0001_0008_R1.fastq.gz   ../FASTQ/Killi_Fibro_GFP_Mif2_S9218_0001_0008_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GFP_Mif3_S9218_0001_0009_R1.fastq.gz   ../FASTQ/Killi_Fibro_GFP_Mif3_S9218_0001_0009_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GFP_Veh1_S9218_0001_0001_R1.fastq.gz   ../FASTQ/Killi_Fibro_GFP_Veh1_S9218_0001_0001_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GFP_Veh2_S9218_0001_0002_R1.fastq.gz   ../FASTQ/Killi_Fibro_GFP_Veh2_S9218_0001_0002_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GFP_Veh3_S9218_0001_0003_R1.fastq.gz   ../FASTQ/Killi_Fibro_GFP_Veh3_S9218_0001_0003_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GR_Mif1_S9218_0001_0010_R1.fastq.gz    ../FASTQ/Killi_Fibro_GR_Mif1_S9218_0001_0010_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GR_Mif2_S9218_0001_0011_R1.fastq.gz    ../FASTQ/Killi_Fibro_GR_Mif2_S9218_0001_0011_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GR_Mif3_S9218_0001_0012_R1.fastq.gz    ../FASTQ/Killi_Fibro_GR_Mif3_S9218_0001_0012_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GR_Veh1_S9218_0001_0004_R1.fastq.gz    ../FASTQ/Killi_Fibro_GR_Veh1_S9218_0001_0004_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GR_Veh2_S9218_0001_0005_R1.fastq.gz    ../FASTQ/Killi_Fibro_GR_Veh2_S9218_0001_0005_R2.fastq.gz
# trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Killi_Fibro_GR_Veh3_S9218_0001_0006_R1.fastq.gz    ../FASTQ/Killi_Fibro_GR_Veh3_S9218_0001_0006_R2.fastq.gz



### Cohort 2
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Mif1_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Mif1_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Mif2_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Mif2_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Mif3_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Mif3_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Veh1_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Veh1_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Veh2_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Veh2_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Veh3_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GFP_Veh3_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Mif1_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Mif1_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Mif2_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Mif2_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Mif3_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Mif3_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Veh1_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Veh1_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Veh2_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Veh2_2.fastq.gz
trim_galore --stringency 15 --clip_R1 9 --clip_R2 9 --paired ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Veh3_1.fastq.gz   ../FASTQ/Cohort2/Killi_Fibro_cohort2_GR_Veh3_2.fastq.gz