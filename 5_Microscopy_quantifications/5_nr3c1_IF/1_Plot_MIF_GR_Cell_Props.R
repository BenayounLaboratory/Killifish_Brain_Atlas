setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/Miscroscopy/Revision/GR_IF//')

library(readxl)
library(beeswarm)
library(outliers)
library(ARTool)
library(scales)

# 2026-12-03
# Plot cell abundances from GR IF in the mif supplementation experiment
# Use QPath data from Rapheal, averages across z-planes

####################################################################
## 0. read and preprocess data

# read data into tibbles
my.data.mif.wb  <- read_xlsx('2026-12-03_GR_IF_quant.xlsx', sheet = "WB"   )
my.data.mif.opt <- read_xlsx('2026-12-03_GR_IF_quant.xlsx', sheet = "Optic")
my.data.mif.teg <- read_xlsx('2026-12-03_GR_IF_quant.xlsx', sheet = "Vent" )
my.data.mif.hyp <- read_xlsx('2026-12-03_GR_IF_quant.xlsx', sheet = "Hypo" )

gr.mif.list    <- list("WB"   = my.data.mif.wb ,
                       "Optic"= my.data.mif.opt,
                       "Vent" = my.data.mif.teg,
                       "Hypo" = my.data.mif.hyp)

# prep data for plotting and stats
for (i in 1:length(gr.mif.list)) {

  # create factors
  gr.mif.list[[i]]$Group        <- factor(gr.mif.list[[i]]$Group, levels = c("YF", "OFC", "OFM", "YM","OMC","OMM"))
  gr.mif.list[[i]]$Group_no_sex <- factor(gr.mif.list[[i]]$Group_no_sex, levels = c("Young", "Old", "Mifepristone"))
  
  
  ### for ART_ANOVA
  gr.mif.list[[i]]$Age <- factor(gr.mif.list[[i]]$Age)
  gr.mif.list[[i]]$Sex <- factor(gr.mif.list[[i]]$Sex)
}


####################################################################


####################################################################
## 1. Plot data

#### Whole Brain
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$WB,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Whole Brain)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$WB, add = T, pch = 16)

wb.gr.aov <- summary(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$WB))
wb.gr.aov
#              Df Sum Sq Mean Sq F value   Pr(>F)    
# Group_no_sex  2  686.1   343.0  11.876 0.000689 ***
# Sex           1  119.4   119.4   4.134 0.058974 .  
# Residuals    16  462.2    28.9                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$WB)$residuals)
# W = 0.94971, p-value = 0.36273 ### Normality is not violated

# post hoc test
posthoc.grz <- TukeyHSD(aov(GR_av_perc ~ Group_no_sex + Sex, data =  gr.mif.list$WB), which = "Group_no_sex")
posthoc.grz
# $Group_no_sex
#                          diff        lwr       upr     p adj
# Old-Young           11.884533   3.877784 19.891283 0.0039805
# Mifepristone-Young  -1.450851  -8.940480  6.038777 0.8724088
# Mifepristone-Old   -13.335384 -20.825013 -5.845756 0.0008261

pdf(paste0(Sys.Date(),"_GRZ_GRHi_Whole_brain_CellProportions_MIFEPRISTONE.pdf"), height = 5, width = 5.5)
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$WB,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Whole Brain)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$WB, add = T, pch = 16)
text(0.25,100  , paste("Treatment p = ", scientific(wb.gr.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.25,90   , paste("Sex p = ", scientific(wb.gr.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

text(4,100  , paste("Y-O p = ", scientific(posthoc.grz$Group_no_sex[,4][1],2)), pos = 4)
text(4,90  , paste("C-Mif p = ", scientific(posthoc.grz$Group_no_sex[,4][3],2)), pos = 4)
dev.off()



#### Optic
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$Optic,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Optic Tectum)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$Optic, add = T, pch = 16)

Optic.gr.aov <- summary(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$Optic))
Optic.gr.aov
#              Df Sum Sq Mean Sq F value Pr(>F)  
# Group_no_sex  2 1264.7   632.4   4.279 0.0325 *
# Sex           1  249.5   249.5   1.689 0.2122  
# Residuals    16 2364.4   147.8                 
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$Optic)$residuals)
# W = 0.97452, p-value = 0.8459 ### Normality is not violated

# post hoc test
posthoc.grz <- TukeyHSD(aov(GR_av_perc ~ Group_no_sex + Sex, data =  gr.mif.list$Optic), which = "Group_no_sex")
posthoc.grz
# $Group_no_sex
#                         diff        lwr       upr     p adj
# Old-Young           19.15702   1.047048 37.266988 0.0374168
# Mifepristone-Young   3.73754 -13.202786 20.677866 0.8381248
# Mifepristone-Old   -15.41948 -32.359804  1.520848 0.0774668

pdf(paste0(Sys.Date(),"_GRZ_GRHi_Optic_Tectum_CellProportions_MIFEPRISTONE.pdf"), height = 5, width = 5.5)
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$Optic,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Optic Tectum)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$Optic, add = T, pch = 16)
text(0.25,100  , paste("Treatment p = ", scientific(Optic.gr.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.25,90   , paste("Sex p = ", scientific(Optic.gr.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

text(4,100  , paste("Y-O p = ", scientific(posthoc.grz$Group_no_sex[,4][1],2)), pos = 4)
text(4,90  , paste("C-Mif p = ", scientific(posthoc.grz$Group_no_sex[,4][3],2)), pos = 4)
dev.off()


#### Vent
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$Vent,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Ventricle)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$Vent, add = T, pch = 16)

Vent.gr.aov <- summary(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$Vent))
Vent.gr.aov
#              Df Sum Sq Mean Sq F value Pr(>F)
# Group_no_sex  2    984   492.2   2.128  0.152
# Sex           1     39    39.3   0.170  0.686
# Residuals    16   3700   231.3   


shapiro.test(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$Vent)$residuals)
#W = 0.96944, p-value = 0.743 ### Normality is not violated

# post hoc test
posthoc.grz <- TukeyHSD(aov(GR_av_perc ~ Group_no_sex + Sex, data =  gr.mif.list$Vent), which = "Group_no_sex")
posthoc.grz
#                          diff        lwr       upr     p adj
# Old-Young           16.261916  -6.393819 38.917651 0.1848884
# Mifepristone-Young   1.823385 -19.369114 23.015885 0.9732398
# Mifepristone-Old   -14.438531 -35.631031  6.753968 0.2151315


pdf(paste0(Sys.Date(),"_GRZ_GRHi_Ventricle_CellProportions_MIFEPRISTONE.pdf"), height = 5, width = 5.5)
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$Vent,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Ventricle)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$Vent, add = T, pch = 16)
text(0.25,100  , paste("Treatment p = ", scientific(Vent.gr.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.25,90   , paste("Sex p = ", scientific(Vent.gr.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

text(4,100  , paste("Y-O p = ", scientific(posthoc.grz$Group_no_sex[,4][1],2)), pos = 4)
text(4,90  , paste("C-Mif p = ", scientific(posthoc.grz$Group_no_sex[,4][3],2)), pos = 4)
dev.off()




#### Hypo
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$Hypo,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Hypo)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$Hypo, add = T, pch = 16)

Hypo.gr.aov <- summary(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$Hypo))
Hypo.gr.aov
#              Df Sum Sq Mean Sq F value Pr(>F)
# Group_no_sex  2    151    75.4    0.35  0.710
# Sex           1      0     0.1    0.00  0.983
# Residuals    16   3451   215.7               


shapiro.test(aov(GR_av_perc ~ Group_no_sex + Sex, data = gr.mif.list$Hypo)$residuals)
# W = 0.94137, p-value = 0.2545 ### Normality is not violated

# post hoc test
posthoc.grz <- TukeyHSD(aov(GR_av_perc ~ Group_no_sex + Sex, data =  gr.mif.list$Hypo), which = "Group_no_sex")
posthoc.grz
# $Group_no_sex
#                         diff       lwr      upr     p adj
# Old-Young          -7.013712 -28.89163 14.86421 0.6920587
# Mifepristone-Young -2.686903 -23.15182 17.77802 0.9389331
# Mifepristone-Old    4.326810 -16.13811 24.79173 0.8501717

pdf(paste0(Sys.Date(),"_GRZ_GRHi_Hypothalamus_CellProportions_MIFEPRISTONE.pdf"), height = 5, width = 5.5)
boxplot( GR_av_perc ~ Group,
         data = gr.mif.list$Hypo,
         ylim = c(0,100),
         ylab = "% GR hi cells",
         las = 1,
         col = c("deeppink","deeppink3","deeppink4","deepskyblue" ,"deepskyblue3","deepskyblue4"),
         main = "GR high % (Hypothalamus)")
beeswarm(GR_av_perc ~ Group, data = gr.mif.list$Hypo, add = T, pch = 16)
text(0.25,100  , paste("Treatment p = ", scientific(Hypo.gr.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.25,90   , paste("Sex p = ", scientific(Hypo.gr.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

text(4,100  , paste("Y-O p = ", scientific(posthoc.grz$Group_no_sex[,4][1],2)), pos = 4)
text(4,90  , paste("C-Mif p = ", scientific(posthoc.grz$Group_no_sex[,4][3],2)), pos = 4)
dev.off()

####################################################################



##################
sink(paste0(Sys.Date(),"_MIF_cell_abundance_plotting_sessionInfo.txt"))
sessionInfo()
sink()