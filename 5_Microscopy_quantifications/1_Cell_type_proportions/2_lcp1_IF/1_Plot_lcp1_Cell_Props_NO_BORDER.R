setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/Miscroscopy/Revision/L-plastin_counts/')

library(readxl)
library(beeswarm)
library(outliers)
library(ARTool)
library(scales)

# 2026-12-03
# Plot cell abundances from IF from Rapheal

####################################################################
## 0. read and preprocess data

# read data into tibbles
my.data.grz <- read_xlsx('2026_lcp1_qupath_prop.xlsx', sheet = "GRZ_lcp1")
my.data.zmz <- read_xlsx('2026_lcp1_qupath_prop.xlsx', sheet = "ZMZ_lcp1")

my.data.grz$Group <- factor(my.data.grz$Group, levels = c("YF", "OF", "YM","OM"))
my.data.zmz$Group <- factor(my.data.zmz$Group, levels = c("YF", "OF", "AF", "YM","OM","AM"))

### for ART_ANOVA
my.data.grz$Age <- factor(my.data.grz$Age)
my.data.grz$Sex <- factor(my.data.grz$Sex)

my.data.zmz$Age <- factor(my.data.zmz$Age)
my.data.zmz$Sex <- factor(my.data.zmz$Sex)
####################################################################


####################################################################
## 1. Plot GRZ data

summary(my.data.grz)

boxplot( lcp1_av_prop ~ Group,
         data = my.data.grz,
         ylim = c(0,25),
         ylab = "% l-plastin cells",
         las = 1,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Microglia percentage (GRZ)", outline = F)
beeswarm(lcp1_av_prop ~ Group, data = my.data.grz, add = T, pch = 16)

lpc1.grz.aov <- summary(aov(lcp1_av_prop ~ Age + Sex, data = my.data.grz))
#             Df Sum Sq Mean Sq F value   Pr(>F)    
# Age          1  427.7   427.7  21.241 0.000192 ***
# Sex          1    0.7     0.7   0.035 0.853568    
# Residuals   19  382.6    20.1                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(lcp1_av_prop ~ Age + Sex, data = my.data.grz)$residuals)
# W = 0.89885, p-value = 0.02819 ### Normality is violated


# Transform the data to ranks and compute ART ANOVA
lpc1.tr.dat  <- art(lcp1_av_prop ~ Age*Sex , data=my.data.grz)
lpc1.aov.res <- anova(lpc1.tr.dat)
lpc1.aov.res
#           Df Df.res F value     Pr(>F)    
# 1 Age      1     18 25.7233 7.9498e-05 ***
# 2 Sex      1     18  1.5997    0.22208    
# 3 Age:Sex  1     18  1.7257    0.20545   

pdf(paste0(Sys.Date(),"_GRZ_LCP1_CellProportions_NO_BORDER.pdf"), height = 4.5, width = 3.5)
boxplot( lcp1_av_prop ~ Group,
         data = my.data.grz,
         ylim = c(0,30),
         ylab = "% l-plastin cells",
         las = 1,
         col = c("deeppink","deeppink4","deepskyblue" ,"deepskyblue4"),
         main = "Microglia percentage (GRZ)", outline = F)
beeswarm(lcp1_av_prop ~ Group, data = my.data.grz, add = T, pch = 16)
text(0.5,30, paste("Age p = ", scientific(lpc1.aov.res$`Pr(>F)`[1],2)), pos = 4)
text(0.5,28, paste("Sex p = ", scientific(lpc1.aov.res$`Pr(>F)`[2],2)), pos = 4)
dev.off()
####################################################################


####################################################################
## 2. Plot ZMZ data

summary(my.data.zmz)

#### lpc1
boxplot( lcp1_av_prop ~ Group,
         data = my.data.zmz,
         ylim = c(0,25),
         ylab = "% lpc1 cells",
         las = 1,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Microglia percentage (zmz)")
beeswarm(lcp1_av_prop ~ Group, data = my.data.zmz, add = T, pch = 16)

lpc1.zmz.aov <- summary(aov(lcp1_av_prop ~ Age + Sex, data = my.data.zmz))
#             Df Sum Sq Mean Sq F value   Pr(>F)    
# Age          2    392  196.01   12.35 0.000205 ***
# Sex          1      0    0.00    0.00 0.989832    
# Residuals   24    381   15.87                     
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

shapiro.test(aov(lcp1_av_prop ~ Age + Sex, data = my.data.zmz)$residuals)
# W = 0.96263, p-value = 0.4017  ### Normality is not violated


pdf(paste0(Sys.Date(),"_ZMZ1001_LCP1_CellProportions_NO_BORDER.pdf"), height = 4.5, width = 4.5)
boxplot( lcp1_av_prop ~ Group,
         data = my.data.zmz,
         ylim = c(0,30),
         ylab = "% lpc1 cells",
         las = 2,
         col = c("deeppink","deeppink4","magenta4","deepskyblue" ,"deepskyblue4","royalblue4"),
         main = "Microglia (zmz)")
beeswarm(lcp1_av_prop ~ Group, data = my.data.zmz, add = T, pch = 16)
text(0.5,30, paste("Age p = ", scientific(lpc1.zmz.aov[[1]]$`Pr(>F)`[1],2)), pos = 4)
text(0.5,28, paste("Sex p = " , scientific(lpc1.zmz.aov[[1]]$`Pr(>F)`[2],2)), pos = 4)
dev.off()
##########################################################################################

##################
sink(paste0(Sys.Date(),"_lcp1_cell_abundance_plotting_sessionInfo.txt"))
sessionInfo()
sink()