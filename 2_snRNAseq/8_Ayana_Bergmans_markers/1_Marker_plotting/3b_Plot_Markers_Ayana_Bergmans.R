setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/scRNAseq/snRNAseq_Brain_Aging_Meta/Atlas_Analysis')
options(stringsAsFactors = F)
options (future.globals.maxSize = 32000 * 1024^2)

# Load packages
library('Seurat')    # 
library(sctransform) # 
library(clustree)    # 
library(scales)      # 
library(dplyr)       # 
library(readxl)
library(Polychrome)

library(readxl)

#####################################################################################################################
# 2026-07-20
# Plot marker expression from Ayana/Bergmans
#
#####################################################################################################################

#####################################################################################################################
#### 1. Load Cleaned up annotated Seurat Object

# Import final annotation
load('/Volumes/BB_HQ_3/Brain_aging_Simons/scRNAseq/snRNAseq_Brain_Aging_Meta/Atlas_Analysis/2023-08-23_Seurat_object_with_Manual_annotation_FINAL.RData')
killi.brain.clean
# An object of class Seurat
# 21160 features across 209939 samples within 1 assay
# Active assay: RNA (21160 features, 5000 variable features)
# 3 dimensional reductions calculated: pca, umap, harmony

# read Ayana/Bergmans markers
ayana.mk    <- read_xls('../Bergmans_Ayana_marker_mapping.xls', sheet = "Ayana"   , na = 'NA')
bergmans.mk <- read_xls('../Bergmans_Ayana_marker_mapping.xls', sheet = "Bergmans", na = 'NA')


###### Plot marker genes - mix of previously known and from the marker calculation above
pdf(paste(Sys.Date(),"Killifish_Brain_Dotplot_Ayana_GENERAL_markers_by_ManualAnnotation.pdf", sep = "_"), height = 8, width = 12)
DotPlot(killi.brain.clean,
        features = ayana.mk$`most likely NCBI match`[1:27],
        group.by = "Cell_Identity") + RotatedAxis()
dev.off()
# The following requested variables were not found: NA, LOC107382529 

pdf(paste(Sys.Date(),"Killifish_Brain_Dotplot_Ayana_NEURON_markers_by_ManualAnnotation.pdf", sep = "_"), height = 8, width = 9)
DotPlot(killi.brain.clean,
        features = ayana.mk$`most likely NCBI match`[28:45],
        group.by = "Cell_Identity") + RotatedAxis()
dev.off()
# The following requested variables were not found: NA

pdf(paste(Sys.Date(),"Killifish_Brain_Dotplot_Bergmans_GENERAL_markers_by_ManualAnnotation.pdf", sep = "_"), height = 8, width = 13)
DotPlot(killi.brain.clean,
        features = bergmans.mk$`most likely NCBI match`,
        group.by = "Cell_Identity") + RotatedAxis()
dev.off()
The following requested variables were not found: NA, LOC107387708, LOC107390790, pde6b, LOC107385205, LOC107393411 
###############################################################################################################################################################

###############################################################################################################################################################
sink(file = paste(Sys.Date(),"_Killi_Brain_Atlas_Ayana_Bergmans_MarkerPlotting_Seurat_session_Info.txt", sep =""))
sessionInfo()
sink()

