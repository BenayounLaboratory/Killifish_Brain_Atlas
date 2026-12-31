setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/Miscroscopy/Mifepristone_Cell_types')

library(readxl)
library(beeswarm)
library(outliers)
library(ARTool)
library(scales)

# 2026-03-24
# Plot cell abundances from RNAscope in the mif supplementation experiment
# Use QPath data from Rapheal


# 2026-09-02
# plot on quantifications with border removed

####################################################################
## 0. read and preprocess data

# read data into tibbles
my.data.mif <- read_xlsx('2026-08-27_Mifepristone_GRZ_Cell_Proportion_BordersRemoved.xlsx', sheet = "ForR")

my.data.mif$Group        <- factor(my.data.mif$Group, levels = c("YF", "OFC", "OFM", "YM","OMC","OMM"))
my.data.mif$Group_no_sex <- factor(my.data.mif$Group_no_sex, levels = c("Young", "Old", "Mifepristone"))

### for ART_ANOVA
my.data.mif$Age <- factor(my.data.mif$Age)
my.data.mif$Sex <- factor(my.data.mif$Sex)
####################################################################


####################################################################
## 1. Plot data

summary(my.data.mif)

#### Apoeb
boxplot( apoeb_av_perc ~ Group,
         data = my.data.mif,
         ylim = c(0,12),
         ylab = "% apoeb cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "Microglia percentage")
beeswarm(apoeb_av_perc ~ Group, data = my.data.mif, add = T, pch = 16)


apoeb.grz.aov <- summary(aov(apoeb_av_perc ~ Group_no_sex + Sex, data = my.data.mif))
apoeb.grz.aov
#              Df Sum Sq Mean Sq F value   Pr(>F)    
# Group_no_sex  2  68.28   34.14  15.701 0.000168 ***
# Sex           1   0.55    0.55   0.255 0.620407    
# Residuals    16  34.79    2.17                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(apoeb_av_perc ~ Group_no_sex + Sex, data = my.data.mif)$residuals)
# W = 0.96503, p-value = 0.6484 ### Normality is not violated

# post hoc test
posthoc.grz <- TukeyHSD(aov(apoeb_av_perc ~ Group_no_sex + Sex, data = my.data.mif), which = "Group_no_sex")
posthoc.grz
#   Tukey multiple comparisons of means
#     95% family-wise confidence level
# 
# Fit: aov(formula = apoeb_av_perc ~ Group_no_sex + Sex, data = my.data.mif)
# 
# $Group_no_sex
#                         diff        lwr        upr     p adj
# Old-Young           4.761765  2.5650829  6.9584478 0.0001135
# Mifepristone-Young  2.610495  0.5556869  4.6653034 0.0124219
# Mifepristone-Old   -2.151270 -4.2060784 -0.0964619 0.0395295

pdf(paste0(Sys.Date(),"_GRZ_RNAscope_CellProportions_MIFEPRISTONE_NO_BORDER.pdf"), height = 5, width = 5.5)
boxplot( apoeb_av_perc ~ Group,
         data = my.data.mif,
         ylim = c(0,12),
         ylab = "% apoeb cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "Microglia percentage")
beeswarm(apoeb_av_perc ~ Group, data = my.data.mif, add = T, pch = 16)
text(0.25,12  , paste("Treatment p = ", scientific(apoeb.grz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.25,11.5, paste("Sex p = ", scientific(apoeb.grz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

text(4,12  , paste("Y-O p = ", scientific(posthoc.grz$Group_no_sex[,4][1],2)), pos = 4)
text(4,11.5, paste("C-Mif p = ", scientific(posthoc.grz$Group_no_sex[,4][3],2)), pos = 4)
dev.off()
####################################################################



##################
sink(paste0(Sys.Date(),"_MIF_cell_abundance_plotting_sessionInfo.txt"))
sessionInfo()
sink()