setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/PUBLIC/Bulk_Brain/DESeq2')
options(stringsAsFactors = F)

source('bulk_brain_DESeq2_function.R')

library("DESeq2")        #
library("sva")           #
library("limma")         #
library("pheatmap")      #


# 2026-08-05
# Run all public bulk aging RNAseq brain datasets

# 2026-08-10
# use sex as covariate for datasets with both sexes (and sufficient age coverage in both sexes)

# 2026-08-18
# run additional bulk brain aging datasets

###################################################################################################################
# 1. Read and clean up count matrices

#### Xu et al, 2023
xu.grz.F.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_GRZ_FEMALES_Xu2023_RNAseq_counts.txt", sep = "\t", header = TRUE)
xu.grz.F.cts <- xu.grz.F.cts[,-(2:6)] # remove superfluous annotation columns

xu.grz.M.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_GRZ_MALES_Xu2023_RNAseq_counts.txt", sep = "\t", header = TRUE)
xu.grz.M.cts <- xu.grz.M.cts[,-(2:6)] # remove superfluous annotation columns

#### Baumgart et al, 2014
baum14.mzm0410.M.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_MZM0410_MALES_Baumgart2014_RNAseq_counts.txt", sep = "\t", header = TRUE)
baum14.mzm0410.M.cts <- baum14.mzm0410.M.cts[,-(2:6)] # remove superfluous annotation columns

#### Baumgart et al, 2016
baum16.mzm0410.M.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_MZM0410_MALES_Baumgart2016_RNAseq_counts.txt", sep = "\t", header = TRUE)
baum16.mzm0410.M.cts <- baum16.mzm0410.M.cts[,-(2:6)] # remove superfluous annotation columns

#### Mazzetto et al, 2022
mazz22.mzma41.F.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_MZMA41_FEMALES_Mazzetto2022_RNAseq_counts.txt", sep = "\t", header = TRUE)
mazz22.mzma41.F.cts <- mazz22.mzma41.F.cts[,-(2:6)] # remove superfluous annotation columns

mazz22.mzma41.M.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_MZMA41_MALES_Mazzetto2022_RNAseq_counts.txt", sep = "\t", header = TRUE)
mazz22.mzma41.M.cts <- mazz22.mzma41.M.cts[,-(2:6)] # remove superfluous annotation columns

#### Bergmans et al, 2024
berg24.grz.F.cts <- read.table("../STAR/2026-07-23_Killifish_NeuralRetina_Aging_GRZ_FEMALES_Bergmans2024_RNAseq_counts.txt", sep = "\t", header = TRUE)
berg24.grz.F.cts <- berg24.grz.F.cts[,-(2:6)] # remove superfluous annotation columns

#### Mazzetto et al, 2025
mazz25.mczs0403.M.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_MZCS0403_MALES_Mazzetto2025_RNAseq_counts.txt", sep = "\t", header = TRUE)
mazz25.mczs0403.M.cts <- mazz25.mczs0403.M.cts[,-(2:6)] # remove superfluous annotation columns

mazz25.mczs0403.F.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_MZCS0403_FEMALES_Mazzetto2025_RNAseq_counts.txt", sep = "\t", header = TRUE)
mazz25.mczs0403.F.cts <- mazz25.mczs0403.F.cts[,-(2:6)] # remove superfluous annotation columns

mazz25.mzm0403.M.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_MZM0403_MALES_Mazzetto2025_RNAseq_counts.txt", sep = "\t", header = TRUE)
mazz25.mzm0403.M.cts <- mazz25.mzm0403.M.cts[,-(2:6)] # remove superfluous annotation columns

mazz25.grz.M.cts    <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_GRZ_MALES_Mazzetto2025_RNAseq_counts.txt", sep = "\t", header = TRUE)
mazz25.grz.M.cts    <- mazz25.grz.M.cts[,-(2:6)] # remove superfluous annotation columns

#### Costa et al, 2026
costa26.grz.F.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_GRZ_FEMALES_Costa2026_RNAseq_counts.txt", sep = "\t", header = TRUE)
costa26.grz.F.cts <- costa26.grz.F.cts[,-(2:6)] # remove superfluous annotation columns

costa26.grz.M.cts <- read.table("../STAR/2026-07-23_Killifish_Brain_Aging_GRZ_MALES_Costa2026_RNAseq_counts.txt", sep = "\t", header = TRUE)
costa26.grz.M.cts <- costa26.grz.M.cts[,-(2:6)] # remove superfluous annotation columns


#########################

#### Sacramento et al, 2020
sacr26.mzm0410.M.cts <- read.table("../STAR/2026-08-06_Killifish_Brain_Aging_MZM0410_MALES_Sacramento2020_RNAseq_counts.txt", sep = "\t", header = TRUE)
sacr26.mzm0410.M.cts <- sacr26.mzm0410.M.cts[,-(2:6)] # remove superfluous annotation columns


#### Metge et al, 2019
metge19.grz.M.cts <- read.table("../STAR/2026-08-12_Killifish_Brain_Aging_GRZ_MALES_Metge2019_RNAseq_counts.txt", sep = "\t", header = TRUE)
metge19.grz.M.cts <- metge19.grz.M.cts[,-(2:6)] # remove superfluous annotation columns


#### DiFraia et al, 2026 (Set 1)
S1DiFra26.mzm0410.M.cts <- read.table("../STAR/2026-08-12_Killifish_Brain_Aging_MZM0410_MALES_DiFraia2026_SET1_RNAseq_counts.txt", sep = "\t", header = TRUE)
S1DiFra26.mzm0410.M.cts <- S1DiFra26.mzm0410.M.cts[,-(2:6)] # remove superfluous annotation columns

#### DiFraia et al, 2026 (Set 2)
S2DiFra26.mzm0410.F.cts <- read.table("../STAR/2026-08-12_Killifish_Brain_Aging_MZM0410_FEMALES_DiFraia2026_SET2_RNAseq_counts.txt", sep = "\t", header = TRUE)
S2DiFra26.mzm0410.F.cts <- S2DiFra26.mzm0410.F.cts[,-(2:6)] # remove superfluous annotation columns

S2DiFra26.mzm0410.M.cts <- read.table("../STAR/2026-08-12_Killifish_Brain_Aging_MZM0410_MALES_DiFraia2026_SET2_RNAseq_counts.txt", sep = "\t", header = TRUE)
S2DiFra26.mzm0410.M.cts <- S2DiFra26.mzm0410.M.cts[,-(2:6)] # remove superfluous annotation columns
###################################################################################################################

###################################################################################################################
# 2.Run DESeq2


###################################################
##########    Datasets with both sexes   ##########


#### Xu et al, 2023
xu.grz.combined <- cbind(xu.grz.F.cts, xu.grz.M.cts[,-1])

process_brain_bulk_with_sex( cts.mat    = xu.grz.combined, 
                             data.name  = "Xu23_GRZ_FM", 
                             my.sexes   = c(rep("F",ncol(xu.grz.F.cts)-1),rep("M",ncol(xu.grz.M.cts)-1)), 
                             age.days   = as.numeric(gsub("w","",unlist(lapply(strsplit(colnames(xu.grz.combined   )[-1],"_"),"[[",3))))*7)


#### Mazzetto et al, 2022
mazz22.mzma41.combined <- cbind(mazz22.mzma41.F.cts, mazz22.mzma41.M.cts[,-1])

process_brain_bulk_with_sex( cts.mat    = mazz22.mzma41.combined, 
                             data.name  = "Mazzetto2022_MZMA41_FM", 
                             my.sexes   = c(rep("F",ncol(mazz22.mzma41.F.cts)-1),rep("M",ncol(mazz22.mzma41.M.cts)-1)), 
                             age.days   = as.numeric(gsub("dph","",unlist(lapply(strsplit(colnames(mazz22.mzma41.combined   )[-1],"_"),"[[",4)))) )

#### Mazzetto et al, 2025
mazz25.mczs0403.combined <- cbind(mazz25.mczs0403.F.cts, mazz25.mczs0403.M.cts[,-1])

process_brain_bulk_with_sex( cts.mat    = mazz25.mczs0403.combined, 
                             data.name  = "Mazzetto2025_MCZS0403_FM", 
                             my.sexes   = c(rep("F",ncol(mazz25.mczs0403.F.cts)-1),rep("M",ncol(mazz25.mczs0403.M.cts)-1)), 
                             age.days   = as.numeric(gsub("d","",unlist(lapply(strsplit(colnames(mazz25.mczs0403.combined   )[-1],"_"),"[[",3)))) )


#### Costa et al, 2026
costa26.grz.combined <- cbind(costa26.grz.F.cts, costa26.grz.M.cts[,-1])

process_brain_bulk_with_sex( cts.mat    = costa26.grz.combined, 
                             data.name  = "Costa2026_GRZ_FM", 
                             my.sexes   = c(rep("F",ncol(costa26.grz.F.cts)-1),rep("M",ncol(costa26.grz.M.cts)-1)), 
                             age.days   = as.numeric(gsub("d","",unlist(lapply(strsplit(colnames(costa26.grz.combined   )[-1],"_"),"[[",4)))))



#### DiFraia et al, 2026 (Set 2)
S2DiFra26.mzm0410.combined <- cbind(S2DiFra26.mzm0410.F.cts, S2DiFra26.mzm0410.M.cts[,-1])

process_brain_bulk_with_sex( cts.mat    = S2DiFra26.mzm0410.combined, 
                             data.name  = "DiFraia2026_MZM0410_FM", 
                             my.sexes   = c(rep("F",ncol(S2DiFra26.mzm0410.F.cts)-1),rep("M",ncol(S2DiFra26.mzm0410.M.cts)-1)), 
                             age.days   = as.numeric(gsub("wph","",unlist(lapply(strsplit(colnames(S2DiFra26.mzm0410.combined   )[-1],"_"),"[[",3))))*7 )


###################################################
##########   Datasets with one sex only  ##########

#### Baumgart et al, 2014
process_brain_bulk( cts.mat    = baum14.mzm0410.M.cts, 
                    data.name  = "Baumgart2014_MZM0410_M", 
                    my.sex     = "M", 
                    age.days   = as.numeric(gsub("weeks","",unlist(lapply(strsplit(colnames(baum14.mzm0410.M.cts   )[-1],"_"),"[[",4))))*7)


#### Baumgart et al, 2016
process_brain_bulk( cts.mat    = baum16.mzm0410.M.cts, 
                    data.name  = "Baumgart2016_MZM0410_M", 
                    my.sex     = "M", 
                    age.days   = as.numeric(gsub("weeks","",unlist(lapply(strsplit(colnames(baum16.mzm0410.M.cts   )[-1],"_"),"[[",5))))*7)


#### Bergmans et al, 2024
process_brain_bulk( cts.mat    = berg24.grz.F.cts, 
                    data.name  = "Bergmans2024_GRZ_F", 
                    my.sex     = "F", 
                    age.days   = as.numeric(gsub("weeks","",unlist(lapply(strsplit(colnames(berg24.grz.F.cts   )[-1],"_"),"[[",3))))*7 )


#### Mazzetto et al, 2025
process_brain_bulk( cts.mat    = mazz25.mzm0403.M.cts, 
                    data.name  = "Mazzetto2025_MZM0403_M", 
                    my.sex     = "M", 
                    age.days   = as.numeric(gsub("d","",unlist(lapply(strsplit(colnames(mazz25.mzm0403.M.cts   )[-1],"_"),"[[",3)))) )

process_brain_bulk( cts.mat    = mazz25.grz.M.cts,
                    data.name  = "Mazzetto2025_GRZ_M",
                    my.sex     = "M",
                    age.days   = as.numeric(gsub("d","",unlist(lapply(strsplit(colnames(mazz25.grz.M.cts   )[-1],"_"),"[[",3)))) )




#### Sacramento et al, 2020
process_brain_bulk( cts.mat    = sacr26.mzm0410.M.cts, 
                    data.name  = "Sacramento2020_MZM0410_M", 
                    my.sex     = "M", 
                    age.days   = as.numeric(gsub("weeks","",unlist(lapply(strsplit(colnames(sacr26.mzm0410.M.cts   )[-1],"_"),"[[",3))))*7 )

#### Metge et al, 2019
process_brain_bulk( cts.mat    = metge19.grz.M.cts, 
                    data.name  = "Metge2019_GRZ_M", 
                    my.sex     = "M", 
                    age.days   = as.numeric(gsub("weeks","",unlist(lapply(strsplit(colnames(metge19.grz.M.cts   )[-1],"_"),"[[",3))))*7 )

#### DiFraia et al, 2026 (Set 1)
process_brain_bulk( cts.mat    = S1DiFra26.mzm0410.M.cts, 
                    data.name  = "DiFraia2026_1_M", 
                    my.sex     = "M", 
                    age.days   = as.numeric(gsub("wph","",unlist(lapply(strsplit(colnames(S1DiFra26.mzm0410.M.cts   )[-1],"_"),"[[",3))))*7 )

#####################################################################################################################

#######################
sink(file = paste(Sys.Date(),"_DEseq2_killi_BrainAging_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()
