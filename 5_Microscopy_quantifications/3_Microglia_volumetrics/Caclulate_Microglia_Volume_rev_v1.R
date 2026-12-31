setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/Miscroscopy/Revision/Microglia_Volumes')

library(readxl)

library(outliers)
library(scales)


# 2026-11-30
# redid the analysis for the revision
#    - reran volume analysis on Apoeb RNAscope, but removing the border regions (suggestion of Rev 1)
#    - ran a new L-plastin IF analysis as a complementary analysis
### plot these new numbers
# note that ages are more loose for lcp1 due to fish availability


####################################################################
## 0. read and preprocess data

### read read data into tibbles
### Rapheal already extracted averages for each image/animal
apoeb.grz <- read_xlsx('2026-11-30_Microglia_Volume_CLEAN.xlsx', sheet = "GRZ_apoeb_Volume")
apoeb.zmz <- read_xlsx('2026-11-30_Microglia_Volume_CLEAN.xlsx', sheet = "ZMZ_apoeb_Volume")

lcp1.grz  <- read_xlsx('2026-11-30_Microglia_Volume_CLEAN.xlsx', sheet = "GRZ_Lplastin_Volume")
lcp1.zmz  <- read_xlsx('2026-11-30_Microglia_Volume_CLEAN.xlsx', sheet = "ZMZ_Lplastin_Volume")

# make factor to set order
apoeb.grz$Group <- factor(apoeb.grz$Group , levels = c("GRZ_YF","GRZ_OF","GRZ_YM","GRZ_OM"))
apoeb.zmz$Group <- factor(apoeb.zmz$Group , levels = c("ZMZ_YF","ZMZ_OF","ZMZ_GF","ZMZ_YM","ZMZ_OM","ZMZ_GM"))

lcp1.grz$Group <- factor(lcp1.grz$Group , levels = c("GRZ_YF","GRZ_OF","GRZ_YM","GRZ_OM"))
lcp1.zmz$Group <- factor(lcp1.zmz$Group , levels =  c("ZMZ_YF","ZMZ_OF","ZMZ_GF","ZMZ_YM","ZMZ_OM","ZMZ_GM"))

####################################################################


####################################################################
## 1. Basic plotting by batch

#### APOEB
pdf(paste0(Sys.Date(),"_GRZ_microglia_Volumes_APOEB_NoBatch.pdf"))
boxplot(Average_Volume ~ Group + Cohort, data = apoeb.grz,
        col = c("deeppink"     ,
                "deeppink4"    ,
                "deepskyblue"  ,
                "deepskyblue4" ),
        las = 2,
        ylab = "Average Apoeb surface u^3 (A.U.)", 
        ylim = c(0,500))
beeswarm::beeswarm(Average_Volume ~ Group + Cohort, data = apoeb.grz, add = T, pch = 16)
abline(v = 4.5, col = "grey")
dev.off()  



pdf(paste0(Sys.Date(),"_ZMZ_microglia_Volumes_APOEB_NoBatch.pdf"))
boxplot(Average_Volume ~ Group + Cohort, data = apoeb.zmz,
        col = c( "deeppink"     ,
                 "deeppink4"    ,
                 "magenta4"    ,
                 "deepskyblue"  ,
                 "deepskyblue4" ,
                 "royalblue4" 
        ),
        las = 2,
        ylab = "Median Apoeb surface u^3 (A.U.)", 
        ylim = c(0,500))
beeswarm::beeswarm(Average_Volume ~ Group + Cohort, data = apoeb.zmz, add = T, pch = 16)
abline(v = 6.5, col = "grey")
dev.off()  


#### L-plastin
pdf(paste0(Sys.Date(),"_GRZ_microglia_Volumes_LCP_NoBatch.pdf"))
boxplot(Average_Volume ~ Group + Cohort, data = lcp1.grz,
        col = c("deeppink"     ,
                "deeppink4"    ,
                "deepskyblue"  ,
                "deepskyblue4" ),
        las = 2,
        ylab = "Average lcp1 surface u^3 (A.U.)", 
        ylim = c(0,500))
beeswarm::beeswarm(Average_Volume ~ Group + Cohort, data = lcp1.grz, add = T, pch = 16)
abline(v = 4.5, col = "grey")
dev.off()  



pdf(paste0(Sys.Date(),"_ZMZ_microglia_Volumes_LCP_NoBatch.pdf"))
boxplot(Average_Volume ~ Group + Cohort, data = lcp1.zmz,
        col = c( "deeppink"     ,
                 "deeppink4"    ,
                 "magenta4"    ,
                 "deepskyblue"  ,
                 "deepskyblue4" ,
                 "royalblue4" 
        ),
        las = 2,
        ylab = "Median lcp1 surface u^3 (A.U.)", 
        ylim = c(0,500))
beeswarm::beeswarm(Average_Volume ~ Group + Cohort, data = lcp1.zmz, add = T, pch = 16)
abline(v = 4.5, col = "grey")
dev.off()  

####################################################################



####################################################################
## 2. Normalize to staining/imaging batch


############ GRZ APOEB  ############
pdf(paste0(Sys.Date(),"_GRZ_microglia_Volumes_APOEB_MEAN_BATCH_NORM.pdf"), width = 3.5, height = 5)
boxplot(Average_Volume_batch ~ Group, data = apoeb.grz,
        col = c("deeppink"     ,
                "deeppink4"    ,
                "deepskyblue"  ,
                "deepskyblue4" ),
        las = 2,
        ylab = "Mean Apoeb surface (A.U.)", 
        ylim = c(0,2), outline = F, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group , data = apoeb.grz, add = T, pch = 16)
dev.off()  


grz.aov <- summary(aov(Average_Volume_batch ~ Sex + Age, data = apoeb.grz))
#             Df Sum Sq Mean Sq F value  Pr(>F)   
# Sex          1 0.0521  0.0521   1.086 0.30739   
# Age          1 0.4098  0.4098   8.532 0.00729 **
# Residuals   25 1.2008  0.0480                   
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(Average_Volume_batch ~ Sex + Age, data = apoeb.grz)$residuals)
# Shapiro-Wilk normality test
# data:  aov(Average_Volume_batch ~ Sex + Age, data = apoeb.grz)$residuals
# W = 0.93576, p-value = 0.08624
###### Normality is not violated

pdf(paste0(Sys.Date(),"_GRZ_microglia_Volumes_APOEB_MEAN_BATCH_NORM_withPval.pdf"), width = 3.5, height = 5)
boxplot(Average_Volume_batch ~ Group, data = apoeb.grz,
        col = c("deeppink"     ,
                "deeppink4"    ,
                "deepskyblue"  ,
                "deepskyblue4" ),
        las = 2,
        ylab = "Normalized mean Apoeb surface (A.U.)", 
        ylim = c(0,2), outline = T, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group, data = apoeb.grz, add = T, pch = 16)
text(0.5, 2  , paste("Age p = ", scientific(grz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)
text(0.5, 1.9, paste("Sex p = ", scientific(grz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
dev.off()  




############ ZMZ APOEB  ############

pdf(paste0(Sys.Date(),"_ZMZ_microglia_Volumes_APOEB_MEAN_BATCH_NORM.pdf"), width = 4.25, height = 5)
boxplot(Average_Volume_batch ~ Group, data = apoeb.zmz,
        col = c( "deeppink"     ,
                 "deeppink4"    ,
                 "magenta4"    ,
                 "deepskyblue"  ,
                 "deepskyblue4" ,
                 "royalblue4" 
        ),
        las = 2,
        ylab = "Mean Apoeb surface (A.U.)", 
        ylim = c(0,2), outline = F, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group , data = apoeb.zmz, add = T, pch = 16)
dev.off()  


ZMZ.aov <- summary(aov(Average_Volume_batch ~ Sex + Age, data = apoeb.zmz))
#             Df Sum Sq Mean Sq F value   Pr(>F)    
# Sex          1 0.0037  0.0037    0.09    0.767    
# Age          2 1.9153  0.9577   23.24 1.63e-06 ***
# Residuals   26 1.0715  0.0412                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(Average_Volume_batch ~ Sex + Age, data = apoeb.zmz)$residuals)
# Shapiro-Wilk normality test
# data:  aov(Average_Volume_batch ~ Sex + Age, data = apoeb.zmz)$residuals
# W = 0.94936, p-value = 0.1625
###### Normality is not violated

pdf(paste0(Sys.Date(),"_ZMZ_microglia_Volumes_APOEB_MEAN_BATCH_NORM_withPval.pdf"), width = 4.25, height = 5)
boxplot(Average_Volume_batch ~ Group, data = apoeb.zmz,
        col = c( "deeppink"     ,
                 "deeppink4"    ,
                 "magenta4"    ,
                 "deepskyblue"  ,
                 "deepskyblue4" ,
                 "royalblue4" 
        ),
        las = 2,
        ylab = "Normalized mean Apoeb surface (A.U.)", 
        ylim = c(0,2), outline = T, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group, data = apoeb.zmz, add = T, pch = 16)
text(0.5, 2  , paste("Age p = ", scientific(ZMZ.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)
text(0.5, 1.9, paste("Sex p = ", scientific(ZMZ.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
dev.off()  


###########


############ GRZ Lplastin  ############
pdf(paste0(Sys.Date(),"_GRZ_microglia_Volumes_Lplastin_MEAN_BATCH_NORM.pdf"), width = 3.5, height = 5)
boxplot(Average_Volume_batch ~ Group, data = lcp1.grz,
        col = c("deeppink"     ,
                "deeppink4"    ,
                "deepskyblue"  ,
                "deepskyblue4" ),
        las = 2,
        ylab = "Mean L-plastin surface (A.U.)", 
        ylim = c(0,2), outline = F, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group , data = lcp1.grz, add = T, pch = 16)
dev.off()  


grz.aov <- summary(aov(Average_Volume_batch ~ Sex + Age, data = lcp1.grz))
#             Df Sum Sq Mean Sq F value   Pr(>F)    
# Sex          1 0.0267  0.0267   0.889 0.357504    
# Age          1 0.5596  0.5596  18.613 0.000374 ***
# Residuals   19 0.5712  0.0301                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


shapiro.test(aov(Average_Volume_batch ~ Sex + Age, data = lcp1.grz)$residuals)
# Shapiro-Wilk normality test
# data:  aov(Average_Volume_batch ~ Sex + Age, data = lcp1.grz)$residuals
# W = 0.95295, p-value = 0.3609
###### Normality is not violated

pdf(paste0(Sys.Date(),"_GRZ_microglia_Volumes_Lplastin_MEAN_BATCH_NORM_withPval.pdf"), width = 3.5, height = 5)
boxplot(Average_Volume_batch ~ Group, data = lcp1.grz,
        col = c("deeppink"     ,
                "deeppink4"    ,
                "deepskyblue"  ,
                "deepskyblue4" ),
        las = 2,
        ylab = "Normalized mean Lplastin surface (A.U.)", 
        ylim = c(0,2), outline = T, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group, data = lcp1.grz, add = T, pch = 16)
text(0.5, 2  , paste("Age p = ", scientific(grz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)
text(0.5, 1.9, paste("Sex p = ", scientific(grz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
dev.off()  




############ ZMZ Lplastin  ############

pdf(paste0(Sys.Date(),"_ZMZ_microglia_Volumes_Lplastin_MEAN_BATCH_NORM.pdf"), width = 3.5, height = 5)
boxplot(Average_Volume_batch ~ Group, data = lcp1.zmz,
        col = c("deeppink",
                "deeppink4",
                "magenta4",
                "deepskyblue",
                "deepskyblue4",
                "royalblue4"),
        las = 2,
        ylab = "Mean Lplastin surface (A.U.)",
        ylim = c(0,2), outline = F, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group , data = lcp1.zmz, add = T, pch = 16)
dev.off()


ZMZ.aov <- summary(aov(Average_Volume_batch ~ Sex + Age, data = lcp1.zmz))
#             Df Sum Sq Mean Sq F value   Pr(>F)    
# Sex          1 0.0010 0.00102   0.045 0.834453    
# Age          2 0.4404 0.22020   9.590 0.000869 ***
# Residuals   24 0.5511 0.02296                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(Average_Volume_batch ~ Sex + Age, data = lcp1.zmz)$residuals)
# Shapiro-Wilk normality test
# data:  aov(Average_Volume_batch ~ Sex + Age, data = lcp1.zmz)$residuals
# W = 0.97239, p-value = 0.6459
###### Normality is not violated

pdf(paste0(Sys.Date(),"_ZMZ_microglia_Volumes_Lplastin_MEAN_BATCH_NORM_withPval.pdf"), width = 4.25, height = 5)
boxplot(Average_Volume_batch ~ Group, data = lcp1.zmz,
        col = c("deeppink",
                "deeppink4",
                "magenta4",
                "deepskyblue",
                "deepskyblue4",
                "royalblue4"),
        las = 2,
        ylab = "Normalized mean Lplastin surface (A.U.)",
        ylim = c(0,2), outline = T, xlab = "")
beeswarm::beeswarm(Average_Volume_batch ~ Group, data = lcp1.zmz, add = T, pch = 16)
text(0.5, 2  , paste("Age p = ", scientific(ZMZ.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)
text(0.5, 1.9, paste("Sex p = ", scientific(ZMZ.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
dev.off()



#############################################################################################


#######################
sink(file = paste0(Sys.Date(),"_Microglia_Volume_analysis_session_Info.txt"))
sessionInfo()
sink()


