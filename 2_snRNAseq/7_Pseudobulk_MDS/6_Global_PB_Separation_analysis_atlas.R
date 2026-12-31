setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/scRNAseq/snRNAseq_Brain_Aging_Meta/Atlas_Analysis')
options(stringsAsFactors = F)
options (future.globals.maxSize = 32000 * 1024^2)

# Load packages
library('Seurat')         # 
library("singleCellTK")   # 

library('muscat')         # 
library('DESeq2')         # 
library('sva')            # 
library('limma')          # 


#####################################################################################################################
# 2026-07-24
# Plot MDS/PCA
#
# 2026-08-03
# clean analysis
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

killi.brain.clean$Sample_ID <- paste0(killi.brain.clean$Group,"_",killi.brain.clean$Batch)

# convert to SingleCellExperiment
# https://satijalab.org/seurat/archive/v3.1/conversion_vignette.html
killi.brain.clean.sce <- as.SingleCellExperiment(killi.brain.clean)
#####################################################################################################################


#####################################################################################################################
# 2. pseudobulk with muscat

# prep sce
brain.sce.cl <- prepSCE(killi.brain.clean.sce, 
                        kid    = "orig.ident",  # population assignments
                        gid    = "Sex"          ,  # group IDs (ctrl/stim)
                        sid    = "Sample_ID"     ,  # sample IDs (ctrl/stim.1234)
                        drop   = TRUE           )  # drop all other colData columns

# Aggregation of single-cell to pseudobulk data
atlas.pb    <- aggregateData(brain.sce.cl, assay = "counts", fun = "sum", by = c("cluster_id", "sample_id"))
atlas.pb.cl <- atlas.pb@assays@data$SeuratProject

# keep only genes expressed in all samples
my.good <- which(apply(atlas.pb.cl, 1, sum) >= ncol(atlas.pb.cl) ) # see deseq2 vignette, need to remove too low genes
atlas.pb.cl <- atlas.pb.cl[my.good,]

dim(atlas.pb.cl)
# [1] 21160    44


### get data design
my.meta           <- unique(killi.brain.clean@meta.data[,c("Sample_ID","Sex","Age_weeks","Batch","Strain","Group")])
rownames(my.meta) <- my.meta$Sample_ID
my.meta           <- my.meta[colnames(atlas.pb.cl),] # sort


###################################
#######       Run SVA       #######
# build design matrix
sva.dataDesign = data.frame( row.names = my.meta$Sample_ID            , 
                             group     = my.meta$Group                ,
                             batch     = my.meta$Batch                ,
                             age       = as.numeric(my.meta$Age_weeks),
                             sex       = my.meta$Sex                  ,
                             strain    = my.meta$Strain               )

# Set null and alternative models (ignore batch)
mod1    = model.matrix(~ group + batch, data = sva.dataDesign)
n.sv.be = num.sv(atlas.pb.cl, mod1, method="be") # Global is 2

# apply SVAseq algortihm
my.svseq = svaseq(as.matrix(atlas.pb.cl), mod1, n.sv=n.sv.be, constant = 0.1)

# remove RIN and SV, preserve age and sex
my.clean <- removeBatchEffect(log2(atlas.pb.cl + 0.1), 
                              batch      = my.meta$Batch, 
                              covariates = cbind(my.svseq$sv),
                              design     = mod1[,1:14])

# delog and round data for DEseq2 processing
my.filtered.sva <- round(2^my.clean-0.1)


# get matrix using age as a modeling covariate
dds <- DESeqDataSetFromMatrix(countData = my.filtered.sva,
                              colData   = sva.dataDesign,
                              design    = ~ strain + sex + age)

# run DESeq normalizations and export results
dds.deseq <- DESeq(dds)

# get DESeq2 normalized expression value
vst.cts <- getVarianceStabilizedData(dds.deseq)


# legend
my.pch  <- rep(NA,nrow(my.meta))
my.pch[my.meta$Strain %in% "GRZ"] <- 16
my.pch[my.meta$Strain %in% "ZMZ"] <- 15


# get colors for age
my.cols <- rep(NA,ncol(atlas.pb.cl))
my.cols[grepl("Y_F",colnames(atlas.pb.cl))] <- adjustcolor("deeppink"     , alpha.f = 0.67)
my.cols[grepl("M_F",colnames(atlas.pb.cl))] <- adjustcolor("deeppink3"    , alpha.f = 0.67)
my.cols[grepl("O_F",colnames(atlas.pb.cl))] <- adjustcolor("deeppink4"    , alpha.f = 0.67)
my.cols[grepl("G_F",colnames(atlas.pb.cl))] <- adjustcolor("magenta4"     , alpha.f = 0.67)
my.cols[grepl("Y_M",colnames(atlas.pb.cl))] <- adjustcolor("deepskyblue"  , alpha.f = 0.67)
my.cols[grepl("M_M",colnames(atlas.pb.cl))] <- adjustcolor("deepskyblue3" , alpha.f = 0.67)
my.cols[grepl("O_M",colnames(atlas.pb.cl))] <- adjustcolor("deepskyblue4" , alpha.f = 0.67)
my.cols[grepl("G_M",colnames(atlas.pb.cl))] <- adjustcolor("royalblue4"   , alpha.f = 0.67)

# strain
my.pch2  <- rep(NA,nrow(my.meta))
my.pch2[my.meta$Strain %in% "GRZ"] <- 1
my.pch2[my.meta$Strain %in% "ZMZ"] <- 0

my.cols2 <- rep(NA,ncol(atlas.pb.cl))
my.cols2[my.meta$Strain %in% "GRZ"] <- "gold"
my.cols2[my.meta$Strain %in% "ZMZ"] <- "darkgreen"

##################################################
# MDS analysis
mds.result <- cmdscale(1-cor(vst.cts,method="spearman"), k = 2, eig = FALSE, add = FALSE, x.ret = FALSE)
x <- mds.result[, 1]
y <- mds.result[, 2]


pdf(paste0(Sys.Date(),"_Global_snRNAseq_MDS_plot_Both_Strains.pdf"))
plot(x, y,
     xlab     = "MDS dimension 1", 
     ylab     = "MDS dimension 2",
     main     = "Brain UMI counts (MDS)",
     cex      = 3,
     xlim     = c(-0.03,0.03),
     ylim     = c(-0.03,0.02),
     col      = my.cols, 
     pch      = my.pch,
     cex.lab  = 1.25,
     cex.axis = 1.25,
     las      = 1   )

points(x, y,
       col      = my.cols2, 
       pch      = my.pch2,
       cex      = 3)
dev.off()

##################################################
# PCA analysis
my.pos.var <- apply(vst.cts,1,var) > 0
my.pca <- prcomp(t(vst.cts[my.pos.var,]),scale = TRUE)
x <- my.pca$x[,1]
y <- my.pca$x[,2]

my.summary <- summary(my.pca)

pdf(paste0(Sys.Date(),"_Global_snRNAseq_PCA_plot_Both_Strains.pdf"))
plot(x,y, 
     cex=3,
     xlab = paste('PC1 (', round(100*my.summary$importance[,1][2],1),"%)", sep=""),
     ylab = paste('PC2 (', round(100*my.summary$importance[,2][2],1),"%)", sep=""),
     col      = my.cols, 
     pch      = my.pch,
     xlim     = c(-100,100),
     ylim     = c(-75,75),
     cex.lab  = 1.25,
     cex.axis = 1.25,
     las      = 1   ) 

points(x, y,
       col      = my.cols2, 
       pch      = my.pch2,
       cex      = 3)
dev.off()
##########################################################################################################################

##########################################################################################################################
sink(file = paste(Sys.Date(),"_Killi_Brain_Atlas_Global_MDS_PCA_Seurat_session_Info.txt", sep =""))
sessionInfo()
sink()
