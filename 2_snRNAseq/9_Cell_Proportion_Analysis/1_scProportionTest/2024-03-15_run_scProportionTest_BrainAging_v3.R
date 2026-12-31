setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/scRNAseq/snRNAseq_Brain_Aging_Meta/Downstream_Analyses/scProportionTest/')
options(stringsAsFactors = F)

library(Seurat)
library(scProportionTest)
library(ggplot2)

# 2024-02-16
# Run scProportionTest on each subset of data

# 2024-03-18
# rerun since male old microglia did not print

# 2024-11-01
# Run after filtering cells with too few examples
# based on feedback at foundation

######################################################################
# load annotated and split Seurat Objects

load('../Hooke/2023-11-30_Seurat_objects_SPLIT_PER_STRAIN_and_SEX_with_Manual_annotation_FINAL.RData')

killi.brain.grz.f
# An object of class Seurat 
# 21160 features across 52003 samples within 1 assay 
# Active assay: RNA (21160 features, 5000 variable features)
# 3 dimensional reductions calculated: pca, umap, harmony

killi.brain.grz.m
# An object of class Seurat 
# 21160 features across 52662 samples within 1 assay 
# Active assay: RNA (21160 features, 5000 variable features)
# 3 dimensional reductions calculated: pca, umap, harmony

killi.brain.zmz.f
# An object of class Seurat 
# 21160 features across 51399 samples within 1 assay 
# Active assay: RNA (21160 features, 5000 variable features)
# 3 dimensional reductions calculated: pca, umap, harmony

killi.brain.zmz.m
# An object of class Seurat 
# 21160 features across 53875 samples within 1 assay 
# Active assay: RNA (21160 features, 5000 variable features)
# 3 dimensional reductions calculated: pca, umap, harmony

# update to include sample ID
killi.brain.grz.f@meta.data$SampleID <- paste0(killi.brain.grz.f@meta.data$Group,"_",killi.brain.grz.f@meta.data$Batch)
killi.brain.grz.m@meta.data$SampleID <- paste0(killi.brain.grz.m@meta.data$Group,"_",killi.brain.grz.m@meta.data$Batch)
killi.brain.zmz.f@meta.data$SampleID <- paste0(killi.brain.zmz.f@meta.data$Group,"_",killi.brain.zmz.f@meta.data$Batch)
killi.brain.zmz.m@meta.data$SampleID <- paste0(killi.brain.zmz.m@meta.data$Group,"_",killi.brain.zmz.m@meta.data$Batch)

table(killi.brain.grz.f$SampleID, killi.brain.grz.f$Cell_Identity)
table(killi.brain.grz.m$SampleID, killi.brain.grz.m$Cell_Identity)
table(killi.brain.zmz.f$SampleID, killi.brain.zmz.f$Cell_Identity)
table(killi.brain.zmz.m$SampleID, killi.brain.zmz.m$Cell_Identity)

# Keep only cells robustly found across samples
get_qc_cells <- function (my.seurat) {
  # Number of cells in each sample and cell type
  cell.per.samp.tab <- table(my.seurat$SampleID, my.seurat$Cell_Identity)
  # cell types with at least 10 cells in each sample
  celltype.qc <- colnames(cell.per.samp.tab)[colSums(cell.per.samp.tab  >= 10) == nrow(cell.per.samp.tab)]
  celltype.qc
}

grz.f.qc <- get_qc_cells(killi.brain.grz.f)
grz.m.qc <- get_qc_cells(killi.brain.grz.m)
zmz.f.qc <- get_qc_cells(killi.brain.zmz.f)
zmz.m.qc <- get_qc_cells(killi.brain.zmz.m)

data.celltype.qc <- intersect(intersect(grz.f.qc,grz.m.qc), intersect(zmz.f.qc,zmz.m.qc))
data.celltype.qc

# remove erythrocytes (not relevant to brain, makes FDR worse)
killi.brain.grz.f.cl <- subset(killi.brain.grz.f, subset = Cell_Identity %in% data.celltype.qc)
killi.brain.grz.m.cl <- subset(killi.brain.grz.m, subset = Cell_Identity %in% data.celltype.qc)
killi.brain.zmz.f.cl <- subset(killi.brain.zmz.f, subset = Cell_Identity %in% data.celltype.qc)
killi.brain.zmz.m.cl <- subset(killi.brain.zmz.m, subset = Cell_Identity %in% data.celltype.qc)


###################################################################
# create prop test objects
killi.brain.grz.f.prop_test <- sc_utils(killi.brain.grz.f.cl)
killi.brain.grz.m.prop_test <- sc_utils(killi.brain.grz.m.cl)
killi.brain.zmz.f.prop_test <- sc_utils(killi.brain.zmz.f.cl)
killi.brain.zmz.m.prop_test <- sc_utils(killi.brain.zmz.m.cl)

# Once the object is created, the permutation testing and bootstrapping can be run.

set.seed(1234567890)

### GRZ females
grz.f.prop_test.mid <- permutation_test(killi.brain.grz.f.prop_test,
                                        cluster_identity = "Cell_Identity",
                                        sample_1 = "GRZ_Y_F",
                                        sample_2 = "GRZ_M_F",
                                        sample_identity = "Group")
grz.f.prop_test.old <- permutation_test(killi.brain.grz.f.prop_test,
                                        cluster_identity = "Cell_Identity",
                                        sample_1 = "GRZ_Y_F",
                                        sample_2 = "GRZ_O_F",
                                        sample_identity = "Group")

### GRZ males
grz.m.prop_test.mid <- permutation_test(killi.brain.grz.m.prop_test,
                                    cluster_identity = "Cell_Identity",
                                    sample_1 = "GRZ_Y_M",
                                    sample_2 = "GRZ_M_M",
                                    sample_identity = "Group")

grz.m.prop_test.old <- permutation_test(killi.brain.grz.m.prop_test,
                                    cluster_identity = "Cell_Identity",
                                    sample_1 = "GRZ_Y_M",
                                    sample_2 = "GRZ_O_M",
                                    sample_identity = "Group")

### ZMZ females
zmz.f.prop_test.mid <- permutation_test(killi.brain.zmz.f.prop_test,
                                        cluster_identity = "Cell_Identity",
                                        sample_1 = "ZMZ_Y_F",
                                        sample_2 = "ZMZ_M_F",
                                        sample_identity = "Group")
zmz.f.prop_test.old <- permutation_test(killi.brain.zmz.f.prop_test,
                                        cluster_identity = "Cell_Identity",
                                        sample_1 = "ZMZ_Y_F",
                                        sample_2 = "ZMZ_O_F",
                                        sample_identity = "Group")
zmz.f.prop_test.ger <- permutation_test(killi.brain.zmz.f.prop_test,
                                        cluster_identity = "Cell_Identity",
                                        sample_1 = "ZMZ_Y_F",
                                        sample_2 = "ZMZ_G_F",
                                        sample_identity = "Group")
### ZMZ males
zmz.m.prop_test.mid <- permutation_test(killi.brain.zmz.m.prop_test,
                                    cluster_identity = "Cell_Identity",
                                    sample_1 = "ZMZ_Y_M",
                                    sample_2 = "ZMZ_M_M",
                                    sample_identity = "Group")

zmz.m.prop_test.old <- permutation_test(killi.brain.zmz.m.prop_test,
                                    cluster_identity = "Cell_Identity",
                                    sample_1 = "ZMZ_Y_M",
                                    sample_2 = "ZMZ_O_M",
                                    sample_identity = "Group")
zmz.m.prop_test.ger <- permutation_test(killi.brain.zmz.m.prop_test,
                                    cluster_identity = "Cell_Identity",
                                    sample_1 = "ZMZ_Y_M",
                                    sample_2 = "ZMZ_O_M",
                                    sample_identity = "Group")

### Parse and Plot

#############################################
## Modify function
permutation_plot_mod <- function (ym.data, yo.data, FDR_threshold = 0.05, cols_vals = c("deeppink", "deeppink4","grey"), my.title) {
  
  # parse data
  plot_data.ym <-ym.data@results$permutation
  plot_data.yo <-yo.data@results$permutation
  
  # add category
  plot_data.ym$age_range <- "YM"
  plot_data.yo$age_range <- "YO"
  
  # merge data from comparisons
  colnames(plot_data.ym) <- colnames(plot_data.yo)
  plot_data <- rbind(plot_data.ym,
                     plot_data.yo)
  
  # fix order alphabetically
  plot_data$clusters <- factor(plot_data$clusters, levels = rev(plot_data.ym$clusters))

  # fix plotting order
  plot_data$age_range <- factor(plot_data$age_range, levels = c("YM","YO"))
  
  # get significance and color scale
  plot_data$significance <- "n.s."
  plot_data$significance[plot_data$FDR < FDR_threshold & plot_data$boot_mean_log2FD > 0] <- paste("FDR <", FDR_threshold, "(Increased)")
  plot_data$significance[plot_data$FDR < FDR_threshold & plot_data$boot_mean_log2FD < 0] <- paste("FDR <", FDR_threshold, "(Decreased)")
  plot_data$significance <- factor(plot_data$significance, levels = c(paste("FDR <", FDR_threshold, "(Decreased)"), paste("FDR <", FDR_threshold, "(Increased)"),  "n.s."))

  # fix range for symmetry
  max_range <- 3

  # plot
  p <- ggplot(plot_data, aes(x = clusters, y = obs_log2FD)) +   theme_bw() +
    geom_pointrange(aes(ymin = boot_CI_2.5, ymax = boot_CI_97.5, color = significance, shape = age_range),position = position_dodge(width = -1)) +
    geom_hline(yintercept = 0) + scale_color_manual(values = cols_vals) + ylim(c(-max_range,max_range)) +
    coord_flip() + ggtitle(my.title)
  # p
  return(p)
}

## Modify function
permutation_plot_mod.3ages <- function (ym.data, yo.data, yg.data, FDR_threshold = 0.05, cols_vals = c("deeppink", "deeppink4","grey"), my.title) {
  
  # parse data
  plot_data.ym <- ym.data@results$permutation
  plot_data.yo <- yo.data@results$permutation
  plot_data.yg <- yg.data@results$permutation
  
  # add category
  plot_data.ym$age_range <- "YM"
  plot_data.yo$age_range <- "YO"
  plot_data.yg$age_range <- "YG"
  
  # merge data from comparisons
  colnames(plot_data.ym) <- colnames(plot_data.yo)
  colnames(plot_data.yg) <- colnames(plot_data.yo)
  plot_data <- rbind(plot_data.ym,
                     plot_data.yo,
                     plot_data.yg)
  
  # fix order alphabetically
  plot_data$clusters <- factor(plot_data$clusters, levels = rev(plot_data.ym$clusters))
  
  # fix plotting order
  plot_data$age_range <- factor(plot_data$age_range, levels = c("YM","YO", "YG"))
  
  # get significance and color scale
  plot_data$significance <- "n.s."
  plot_data$significance[plot_data$FDR < FDR_threshold & plot_data$boot_mean_log2FD > 0] <- paste("FDR <", FDR_threshold, "(Increased)")
  plot_data$significance[plot_data$FDR < FDR_threshold & plot_data$boot_mean_log2FD < 0] <- paste("FDR <", FDR_threshold, "(Decreased)")
  plot_data$significance <- factor(plot_data$significance, levels = c(paste("FDR <", FDR_threshold, "(Decreased)"), paste("FDR <", FDR_threshold, "(Increased)"),  "n.s."))
  
  # fix range for symmetry
  max_range <- 3
  
  # plot
  p <- ggplot(plot_data, aes(x = clusters, y = obs_log2FD)) +   theme_bw() +
    geom_pointrange(aes(ymin = boot_CI_2.5, ymax = boot_CI_97.5, color = significance, shape = age_range),position = position_dodge(width = -1)) +
    geom_hline(yintercept = 0) + scale_color_manual(values = cols_vals) + ylim(c(-max_range,max_range)) +
    coord_flip() + ggtitle(my.title)
  # p
  return(p)
}
#############################################

# A point-range plot of the results can then be created.
perm.grz.f <- permutation_plot_mod(grz.f.prop_test.mid, grz.f.prop_test.old, cols_vals = c("deeppink"   , "deeppink4","grey") , my.title = "Female Brain Aging (GRZ)")
perm.grz.m <- permutation_plot_mod(grz.m.prop_test.mid, grz.m.prop_test.old,  cols_vals = c("deepskyblue", "deepskyblue4","grey"), my.title = "Male Brain Aging (GRZ)")
perm.zmz.f <- permutation_plot_mod.3ages(zmz.f.prop_test.mid, zmz.f.prop_test.old, zmz.f.prop_test.ger, cols_vals = c("deeppink"   , "deeppink4","grey")   , my.title = "Female Brain Aging (ZMZ)")
perm.zmz.m <- permutation_plot_mod.3ages(zmz.m.prop_test.mid, zmz.m.prop_test.old, zmz.m.prop_test.ger, cols_vals = c("deepskyblue", "deepskyblue4","grey"), my.title = "Male Brain Aging (ZMZ)")

pdf(paste(Sys.Date(),"scProportionTest_BrainAging.pdf",sep = "_"), height = 6.5, width = 25)
gridExtra::grid.arrange(perm.grz.f, perm.grz.m, perm.zmz.f, perm.zmz.m, nrow = 1)
dev.off()
# ############################################################################################################

#######################
sink(file = paste(Sys.Date(),"_scProportionTest_BrainAging_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()
