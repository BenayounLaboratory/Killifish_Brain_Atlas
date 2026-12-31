setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/scRNAseq/snRNAseq_Brain_Aging_Meta/Downstream_Analyses/Differential_Expression_Age/DGE_Analysis')
options(stringsAsFactors = F)

library(ggplot2)          # 
library(scales)           # 
library(ComplexHeatmap)   #
library(circlize)         #

# 2026-07-28
# make DEG per cell type barplot

###############################################################################################
# 0. Load muscat PBs

deg.nums <- data.frame(row.names = c("Astrocytes_Radial_Glia", "GABAergic_neurons", "Granule_Excitatory", "Microglia", "NSPCs", "Oligodendrocytes", "OPCs", "PV_interneurons"),
                       "GRZ"     = c(156,  0, 229, 2456,  44, 217,  427, 150),
                       "ZMZ"     = c(909, 64, 654, 1004, 160, 700, 1496, 337))

par(oma = c(0.5, 5, 0.5, 0.5))
barplot(t(as.matrix(deg.nums))[2:1,8:1],
        beside = T, horiz = T, las = 1, 
        col = c("darkgreen","gold"), xlab = "DEGs at FDR < 5%",
        xlim = c(0,2500))
box()

# get ranks
deg.nums$GRZ_rank <- 9 - rank(deg.nums$GRZ) # rank from most DEGs to least
deg.nums$ZMZ_rank <- 9 - rank(deg.nums$ZMZ) # rank from most DEGs to least

deg.nums
#                         GRZ  ZMZ GRZ_rank ZMZ_rank
# Astrocytes_Radial_Glia  156  909        5        3
# GABAergic_neurons         0   64        8        8
# Granule_Excitatory      229  654        3        5
# Microglia              2456 1004        1        2
# NSPCs                    44  160        7        7
# Oligodendrocytes        217  700        4        4
# OPCs                    427 1496        2        1
# PV_interneurons         150  337        6        6

# for plotting consistently with AUGUR
deg.nums$GRZ_rank <- rank(deg.nums$GRZ) # rank from least DEGs to most
deg.nums$ZMZ_rank <- rank(deg.nums$ZMZ) # rank from least DEGs to most

pdf(paste0(Sys.Date(),"_DEG_number_Ranks_GRZ_ZMZ_snRNA_DESeq2.pdf"), width = 10, height = 5)
Heatmap(as.matrix(deg.nums[,c("GRZ_rank","ZMZ_rank")]), 
        col = colorRamp2(c(0, 4,  8), c("darkgreen", "white", "darkorchid"), transparency = 0, space = "LAB"),
        heatmap_legend_param = list(title = "Rank", at = c(0, 4, 8), labels = c("Low", "middle", "High")),
        border = T, rect_gp = gpar(col = "grey", lwd = 0.5) ,
        cluster_rows = F,
        cluster_columns = F,
        column_title = "DEG # ranks",
        width  = 2*unit(7, "mm"),
        height = 8*unit(7, "mm") )
dev.off()

###########################################################################

#######################
sink(file = paste(Sys.Date(),"_MICROGLIA_REDO_MuscatDEseq2_PB_DESeq2_GSEA_scRNAseq_BrainAtlas_session_Info.txt", sep =""))
sessionInfo()
sink()