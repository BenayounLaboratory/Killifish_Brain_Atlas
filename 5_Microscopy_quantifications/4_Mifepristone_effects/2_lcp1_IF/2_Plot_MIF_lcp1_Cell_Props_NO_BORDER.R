setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/Miscroscopy/Revision/L-plastin_counts/')

library(readxl)
library(beeswarm)
library(outliers)
library(ARTool)
library(scales)

# 2026-12-03
# Plot cell abundances from RNAscope in the mif supplementation experiment
# Use QPath data from Rapheal with border removed

####################################################################
## 0. read and preprocess data

# read data into tibbles
my.data.mif <- read_xlsx('2026_lcp1_qupath_prop.xlsx', sheet = "Mif_lcp1")

my.data.mif$Group        <- factor(my.data.mif$Group, levels = c("YF", "OFC", "OFM", "YM","OMC","OMM"))
my.data.mif$Group_no_sex <- factor(my.data.mif$Group_no_sex, levels = c("Young", "Old", "Mifepristone"))

### for ART_ANOVA
my.data.mif$Age <- factor(my.data.mif$Age)
my.data.mif$Sex <- factor(my.data.mif$Sex)
####################################################################


####################################################################
## 1. Plot data

summary(my.data.mif)

#### L-plastin
boxplot( lcp1_av_prop ~ Group,
         data = my.data.mif,
         ylim = c(0,20),
         ylab = "% lcp1 cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "Microglia percentage")
beeswarm(lcp1_av_prop ~ Group, data = my.data.mif, add = T, pch = 16)

lcp1.grz.aov <- summary(aov(lcp1_av_prop ~ Group_no_sex + Sex, data = my.data.mif))
lcp1.grz.aov
#              Df Sum Sq Mean Sq F value   Pr(>F)    
# Group_no_sex  2 306.11  153.05  15.606 0.000174 ***
# Sex           1   2.59    2.59   0.264 0.614169    
# Residuals    16 156.92    9.81                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(lcp1_av_prop ~ Group_no_sex + Sex, data = my.data.mif)$residuals)
# W = 0.9838, p-value = 0.9733 ### Normality is not violated

# post hoc test
posthoc.grz <- TukeyHSD(aov(lcp1_av_prop ~ Group_no_sex + Sex, data = my.data.mif), which = "Group_no_sex")
posthoc.grz
#   Tukey multiple comparisons of means
#     95% family-wise confidence level
# 
# Fit: aov(formula = lcp1_av_prop ~ Group_no_sex + Sex, data = my.data.mif)
# 
# $Group_no_sex
#                         diff       lwr        upr     p adj
# Old-Young          10.080427  5.415017 14.7458363 0.0001175
# Mifepristone-Young  5.553148  1.189057  9.9172387 0.0122894
# Mifepristone-Old   -4.527279 -8.891370 -0.1631881 0.0414774

pdf(paste0(Sys.Date(),"_GRZ_LCP1_CellProportions_MIFEPRISTONE_NO_BORDER.pdf"), height = 5, width = 5.5)
boxplot( lcp1_av_prop ~ Group,
         data = my.data.mif,
         ylim = c(0,20),
         ylab = "% lcp1 cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "Microglia percentage")
beeswarm(lcp1_av_prop ~ Group, data = my.data.mif, add = T, pch = 16)
text(0.25,20  , paste("Treatment p = ", scientific(lcp1.grz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.25,19  , paste("Sex p = ", scientific(lcp1.grz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

text(4,20  , paste("Y-O p = ", scientific(posthoc.grz$Group_no_sex[,4][1],2)), pos = 4)
text(4,19  , paste("C-Mif p = ", scientific(posthoc.grz$Group_no_sex[,4][3],2)), pos = 4)
dev.off()
####################################################################



##################
sink(paste0(Sys.Date(),"_MIF_cell_abundance_plotting_sessionInfo.txt"))
sessionInfo()
sink()