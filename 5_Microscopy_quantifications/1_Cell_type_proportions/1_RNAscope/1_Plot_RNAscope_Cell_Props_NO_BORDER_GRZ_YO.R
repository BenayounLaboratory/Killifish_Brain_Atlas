setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/Miscroscopy/Cell_Type_abundances')

library(readxl)
library(beeswarm)
library(outliers)
library(ARTool)
library(scales)

# 2025-07-18
# Plot cell abundances from RNAscope
# use the average values of 3 Z stacks per animal computed
# by Rapheal

# 2026-09-02
# plot on quantifications with border removed

# 2026-11-30
# simplify GRZ groups

####################################################################
## 0. read and preprocess data

# read data into tibbles
my.data.grz <- read_xlsx('2026-08-27-cell_abundances_aging_brain_summary_BORDER_REMOVED_v2.xlsx', sheet = "GRZ")
my.data.zmz <- read_xlsx('2026-08-27-cell_abundances_aging_brain_summary_BORDER_REMOVED_v2.xlsx', sheet = "ZMZ")

my.data.grz$Group <- factor(my.data.grz$Group, levels = c("YF", "OF", "YM","OM"))
my.data.zmz$Group <- factor(my.data.zmz$Group, levels = c("YF", "OF", "GF", "YM","OM","GM"))

### for ART_ANOVA
my.data.grz$Age <- factor(my.data.grz$Age)
my.data.grz$Sex <- factor(my.data.grz$Sex)

my.data.zmz$Age <- factor(my.data.zmz$Age)
my.data.zmz$Sex <- factor(my.data.zmz$Sex)
####################################################################


####################################################################
## 1. Plot GRZ data

summary(my.data.grz)

#### Apoeb
boxplot( apoeb_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,25),
         ylab = "% apoeb cells",
         las = 1,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Microglia percentage (GRZ)")
beeswarm(apoeb_av_perc ~ Group, data = my.data.grz, add = T, pch = 16)

apoeb.grz.aov <- summary(aov(apoeb_av_perc ~ Age + Sex, data = my.data.grz))
#             Df Sum Sq Mean Sq F value  Pr(>F)    
# Age          1 247.88  247.88  31.179 8.3e-06 ***
# Sex          1  30.44   30.44   3.829  0.0616 .  
# Residuals   25 198.75    7.95                    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(apoeb_av_perc ~ Age + Sex, data = my.data.grz)$residuals)
# W = 0.98116, p-value = 0.8771 ### Normality is not violated


#### Map2
boxplot( map2_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,70),
         ylab = "% map2 cells",
         las = 1,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Neuron percentage (GRZ)")
beeswarm(map2_av_perc ~ Group, data = my.data.grz, add = T, pch = 16)

map2.grz.aov <- summary(aov(map2_av_perc ~ Age + Sex, data = my.data.grz))
#             Df Sum Sq Mean Sq F value Pr(>F)
# Age          1     39   38.57   0.251  0.621
# Sex          1    313  312.96   2.038  0.166
# Residuals   25   3840  153.59  

shapiro.test(aov(map2_av_perc ~ Age + Sex, data = my.data.grz)$residuals)
#W = 0.97497, p-value = 0.7177### Normality is not violated


#### s100b
boxplot( s100b_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,60),
         ylab = "% s100b cells",
         las = 1,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Astrocyte percentage (GRZ)")
beeswarm(s100b_av_perc ~ Group, data = my.data.grz, add = T, pch = 16)

s100b.grz.aov <- summary(aov(s100b_av_perc ~ Age + Sex, data = my.data.grz))
#             Df Sum Sq Mean Sq F value Pr(>F)  
# Age          1    796   796.4   5.248 0.0307 *
# Sex          1    467   466.7   3.075 0.0917 .
# Residuals   25   3794   151.7                 
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(s100b_av_perc ~ Age + Sex, data = my.data.grz)$residuals)
# W = 0.95493, p-value = 0.2629 ### Normality is not violated


#### mpz
boxplot( mpz_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,60),
         ylab = "% mpz cells",
         las = 1,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Oligodendrocyte percentage (GRZ)")
beeswarm(mpz_av_perc ~ Group, data = my.data.grz, add = T, pch = 16)

mpz.grz.aov <- summary(aov(mpz_av_perc ~ Age + Sex, data = my.data.grz))
#             Df Sum Sq Mean Sq F value Pr(>F)
# Age          1  138.5  138.48   1.675  0.207
# Sex          1  125.2  125.20   1.515  0.230
# Residuals   25 2066.5   82.66   

shapiro.test(aov(mpz_av_perc ~ Age + Sex, data = my.data.grz)$residuals)
# W = 0.88762, p-value = 0.00594 ### Normality IS violated

# Transform the data to ranks and compute ART ANOVA
mpz.tr.dat  <- art(mpz_av_perc ~ Age*Sex , data=my.data.grz)
mpz.aov.res <- anova(mpz.tr.dat)
mpz.aov.res
#           Df Df.res F value  Pr(>F)   
# 1 Age      1     24 1.16012 0.29215   
# 2 Sex      1     24 1.62263 0.21492   
# 3 Age:Sex  1     24 0.26442 0.61181   
# ---
# Signif. codes:   0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1 


pdf(paste0(Sys.Date(),"_GRZ_RNAscope_CellProportions_NO_BORDER_nomiddle.pdf"), height = 4.5, width = 12)
par(mfrow = c(1,4))
boxplot( apoeb_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,100),
         ylab = "% apoeb cells",
         las = 2,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Microglia (GRZ)")
beeswarm(apoeb_av_perc ~ Group, data = my.data.grz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(apoeb.grz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(apoeb.grz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

boxplot( map2_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,100),
         ylab = "% map2 cells",
         las = 2,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Neuron (GRZ)")
beeswarm(map2_av_perc ~ Group, data = my.data.grz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(map2.grz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(map2.grz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

boxplot( s100b_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,100),
         ylab = "% s100b cells",
         las = 2,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Astrocyte (GRZ)")
beeswarm(s100b_av_perc ~ Group, data = my.data.grz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(s100b.grz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(s100b.grz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

boxplot( mpz_av_perc ~ Group,
         data = my.data.grz,
         ylim = c(0,100),
         ylab = "% mpz cells",
         las = 2,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Oligodendrocyte (GRZ)")
beeswarm(mpz_av_perc ~ Group, data = my.data.grz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(mpz.aov.res$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(mpz.aov.res$`Pr(>F)`[2],2)), pos = 4)
par(mfrow = c(1,1))
dev.off()
####################################################################



####################################################################
## 2. Plot ZMZ data

summary(my.data.zmz)

#### Apoeb
boxplot( apoeb_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,25),
         ylab = "% apoeb cells",
         las = 1,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Microglia percentage (zmz)")
beeswarm(apoeb_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16)

apoeb.zmz.aov <- summary(aov(apoeb_av_perc ~ Age + Sex, data = my.data.zmz))
#             Df Sum Sq Mean Sq F value   Pr(>F)    
# Age          2  490.1  245.06  23.652 1.41e-06 ***
# Sex          1   12.8   12.76   1.231    0.277    
# Residuals   26  269.4   10.36      
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(apoeb_av_perc ~ Age + Sex, data = my.data.zmz)$residuals)
# W = 0.87797, p-value = 0.002533  ### Normality IS violated

# Transform the data to ranks and compute ART ANOVA
apoeb.tr.dat  <- art(apoeb_av_perc ~ Age*Sex , data=my.data.zmz)
apoeb.aov.res <- anova(apoeb.tr.dat)
apoeb.aov.res
#           Df Df.res   F value     Pr(>F)    
# 1 Age      2     24 27.660777 5.8863e-07 ***
# 2 Sex      1     24  1.306393    0.26432    
# 3 Age:Sex  2     24  0.089165    0.91500    


#### Map2
boxplot( map2_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,70),
         ylab = "% map2 cells",
         las = 1,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Neuron percentage (zmz)")
beeswarm(map2_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16)

map2.zmz.aov <- summary(aov(map2_av_perc ~ Age + Sex, data = my.data.zmz))
#             Df Sum Sq Mean Sq F value Pr(>F)  
# Age          2  913.7   456.9   4.084 0.0287 *
# Sex          1   19.4    19.4   0.173 0.6806  
# Residuals   26 2908.5   111.9              
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(map2_av_perc ~ Age + Sex, data = my.data.zmz)$residuals)
# W = 0.95644, p-value = 0.2506 ### Normality is not violated


#### s100b
boxplot( s100b_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,60),
         ylab = "% s100b cells",
         las = 1,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Astrocyte percentage (zmz)")
beeswarm(s100b_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16)

s100b.zmz.aov <- summary(aov(s100b_av_perc ~ Age + Sex, data = my.data.zmz))
#             Df Sum Sq Mean Sq F value Pr(>F)
# Age          2  296.0  147.98   2.408  0.110
# Sex          1    8.4    8.43   0.137  0.714
# Residuals   26 1597.5   61.44  

shapiro.test(aov(s100b_av_perc ~ Age + Sex, data = my.data.zmz)$residuals)
# W = 0.93256, p-value = 0.05744 ### Normality is not violated


#### mpz
boxplot( mpz_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,60),
         ylab = "% mpz cells",
         las = 1,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Oligodendrocyte percentage (zmz)")
beeswarm(mpz_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16)


mpz.zmz.aov <- summary(aov(mpz_av_perc ~ Age + Sex, data = my.data.zmz))
#             Df Sum Sq Mean Sq F value Pr(>F)  
# Age          2  170.2   85.12   3.507 0.0448 *
# Sex          1    0.5    0.55   0.023 0.8819  
# Residuals   26  631.0   24.27                 
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(mpz_av_perc ~ Age + Sex, data = my.data.zmz)$residuals)
# W = 0.97938, p-value = 0.8087  ### Normality is not violated


pdf(paste0(Sys.Date(),"_ZMZ1001_RNAscope_CellProportions_BORDER_REMOVED.pdf"), height = 4.5, width = 12)
par(mfrow = c(1,4))
boxplot( apoeb_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,100),
         ylab = "% apoeb cells",
         las = 2,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Microglia (zmz)")
beeswarm(apoeb_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(apoeb.aov.res$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(apoeb.aov.res$`Pr(>F)`[2],2)), pos = 4)

boxplot( map2_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,100),
         ylab = "% map2 cells",
         las = 2,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Neuron (zmz)")
beeswarm(map2_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(map2.zmz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(map2.zmz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

boxplot( s100b_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,100),
         ylab = "% s100b cells",
         las = 2,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Astrocyte (zmz)")
beeswarm(s100b_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(s100b.zmz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(s100b.zmz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)

boxplot( mpz_av_perc ~ Group,
         data = my.data.zmz,
         ylim = c(0,100),
         ylab = "% mpz cells",
         las = 2,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Oligodendrocyte (zmz)")
beeswarm(mpz_av_perc ~ Group, data = my.data.zmz, add = T, pch = 16, cex = 1.5)
text(0.5,100, paste("Age p = ", scientific(mpz.zmz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.5,90, paste("Sex p = ", scientific(mpz.zmz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)
par(mfrow = c(1,1))
dev.off()
##########################################################################################

##################
sink(paste0(Sys.Date(),"_cell_abundance_plotting_sessionInfo.txt"))
sessionInfo()
sink()