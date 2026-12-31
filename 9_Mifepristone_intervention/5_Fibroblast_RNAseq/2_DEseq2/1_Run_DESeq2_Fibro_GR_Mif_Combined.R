setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/GR_signaling/Revision/Fibro_RNAseq/DESeq2')
options(stringsAsFactors = F)

library("DESeq2")        #
library("pheatmap")      #
library("bitops")      #
library(phenoTest)
library(beeswarm) 
library(pheatmap) 
library(vioplot)

library('sva')
library('limma')

library(ggplot2) 
library(scales) 
theme_set(theme_bw())


# 2026-12-26
# Analyze mRNAseq dataset of Fibroblasts +/- GR +/- Mifepristone treatment
# Use 2 experimental cohorts 

###################################################################################################################
# 1. Read and clean up count matrix

#### YM (cohort 1) and YF (cohort 2) fibroblasts
fib.cts            <- read.table("../STAR/2026-12-24_Killifish_Fibro_GR_Mif_2cohorts_RNAseq_counts.txt", sep = "\t", header = TRUE)
fib.cts            <- fib.cts[,-(2:6)] # remove superfluous annotation columns
fib.cts$Geneid     <- gsub("gene-","", fib.cts$Geneid,fixed = TRUE)
rownames(fib.cts)  <- fib.cts$Geneid
colnames(fib.cts)  <- gsub("_Aligned.sortedByCoord.out.bam","",colnames(fib.cts))
colnames(fib.cts)  <- gsub("_STAR","",colnames(fib.cts))

head(fib.cts)
###################################################################################################################

###################################################################################################################
# 2. Run analyses

# remove column with gene names since it was put in rownames
fib.cts <- fib.cts[,-1]

# get outprefix
my.outprefix <- paste0(Sys.Date(),"_DEseq2_Fibro_2Cohorts_GR_Mif_")

##################################################################################################
# $$$$$$$$$$$$$$$$$$$ a. create covariates matrix for analysis
# learn from column names
my.group                                  <- rep(NA, ncol(fib.cts))
my.group[grep("GFP_Veh",colnames(fib.cts))] <- "GFP_Veh"
my.group[grep("GR_Veh",colnames(fib.cts))]  <- "GR_Veh"
my.group[grep("GFP_Mif",colnames(fib.cts))] <- "GFP_Mif"
my.group[grep("GR_Mif",colnames(fib.cts))]  <- "GR_Mif"

my.oe                                  <- rep(NA, ncol(fib.cts))
my.oe[grep("GFP",colnames(fib.cts))] <- "GFP"
my.oe[grep("GR",colnames(fib.cts))]  <- "kGR"

my.treat                                  <- rep(NA, ncol(fib.cts))
my.treat[grep("Veh",colnames(fib.cts))]   <- "Veh"
my.treat[grep("Mif",colnames(fib.cts))]   <- "Mif"

my.batch                                      <- rep("C1", ncol(fib.cts))
my.batch[grep("cohort2",colnames(fib.cts))]   <- "C2"


## make data frame of covariates
mif.meta <- data.frame("OE"        = as.factor(my.oe   ),
                       "Treat"     = as.factor(my.treat),
                       "Group"     = as.factor(my.group),
                       "Batch"     = as.factor(my.batch))

rownames(mif.meta) <- colnames(fib.cts)

# see deseq2 vignette, remove genes without consistent expression (at least half samples)
my.keep <- apply(fib.cts > 0, 1, sum) >= 12

# Now pull out the null/low expressed genes
# Round values since multimapping was allowed
my.flt.cts           <- round(fib.cts[my.keep,]) ## 21210



##################################################################################################
# $$$$$$$$$$$$$$$$$$$ b. correct technical noise with SVA

# Set null and alternative models 
mod1    = model.matrix(~ OE + Treat + Batch, data = mif.meta)
n.sv.be = num.sv(my.flt.cts, mod1, method="be") # 1

# apply SVAseq algortihm
my.svseq = svaseq(as.matrix(my.flt.cts), mod1, n.sv=n.sv.be, constant = 0.1)

# remove RIN and SV, preserve age and sex
my.clean <- removeBatchEffect(log2(my.flt.cts + 0.1), 
                              covariates = cbind(my.svseq$sv),
                              batch      = my.batch,
                              design     = mod1[,1:3])

# delog and round data for DEseq2 processing
my.filtered.sva <- round(2^my.clean-0.1)

# output corrected counts
write.table(my.filtered.sva, file = paste0(my.outprefix,"_SVA_corrected_counts_matrix.txt") , sep = "\t" , row.names = T, quote = F)



##################################################################################################
# $$$$$$$$$$$$$$$$$$$ c. Run DEseq2


# get matrix using age as a modeling covariate
dds <- DESeqDataSetFromMatrix(countData = my.filtered.sva,
                              colData   = mif.meta,
                              design    = ~ Group)

# run DESeq normalizations and export results
dds.deseq <- DESeq(dds)

# plot dispersion
pdf(paste0(my.outprefix,"_dispersion_plot.pdf"))
plotDispEsts(dds.deseq)
dev.off()

# get DESeq2 normalized expression value
vst.cts.mif <- getVarianceStabilizedData(dds.deseq)

# output counts
my.out.ct.mat <- paste0(my.outprefix,"_VST_log2_counts_matrix.txt")
write.table(vst.cts.mif, file = my.out.ct.mat , sep = "\t" , row.names = T, quote = F)

##### get color legend
my.colors <- rep(NA, ncol(fib.cts))

my.colors[my.group %in% "GFP_Veh"]  <- "goldenrod3"
my.colors[my.group %in% "GR_Veh" ]  <- "darkgreen"
my.colors[my.group %in% "GFP_Mif"]  <- "gold"
my.colors[my.group %in% "GR_Mif" ]  <- "lightgreen"

sex.cols <- rep(c(rep("deepskyblue",3),rep("deeppink",3)),4)

# plot expression
pdf(paste0(my.outprefix,"_expression_boxplot.pdf"))
boxplot(vst.cts.mif, las = 2,col = my.colors)
dev.off()

# do MDS analysis
mds.result <- cmdscale(1-cor(vst.cts.mif,method="spearman"), k = 2, eig = FALSE, add = FALSE, x.ret = FALSE)
x <- mds.result[, 1]
y <- mds.result[, 2]

pdf(paste0(my.outprefix,"_MDS_plot.pdf"), width = 5, height = 5)
plot(x, y,
     xlab = "MDS dimension 1", ylab = "MDS dimension 2",
     main= "Killi Fibro mRNAseq",
     cex=2, pch = 16, col = my.colors,
     las =1)
points(x, y, cex = 2, pch = 1, col = sex.cols)
legend("topleft",c("GFP_Veh","GR_Veh","GFP_Mif","GR_Mif"), col = unique(my.colors), pch = 16, cex = 0.75, bty = 'n')
dev.off()


# PCA analysis
my.pos.var <- apply(vst.cts.mif,1,var) > 0
my.pca <- prcomp(t(vst.cts.mif[my.pos.var,]),scale = TRUE)
x <- my.pca$x[,1]
y <- my.pca$x[,2]

my.summary <- summary(my.pca)

pdf(paste0(my.outprefix,"_PCA_plot.pdf"), width = 5, height = 5)
plot(x,y,
     cex=2, pch = 16, col = my.colors,
     xlab = paste('PC1 (', round(100*my.summary$importance[,1][2],1),"%)", sep=""),
     ylab = paste('PC2 (', round(100*my.summary$importance[,2][2],1),"%)", sep=""))
points(x, y, cex = 2, pch = 1, col = sex.cols)
legend("topleft",c("GFP_Veh","GR_Veh","GFP_Mif","GR_Mif"), col = unique(my.colors), pch = 16, cex = 0.75, bty = 'n')
dev.off()

# extract gene significance by DEseq2
res.gr    <- results(dds.deseq, contrast = c("Group","GR_Veh","GFP_Veh")) 
res.mif   <- results(dds.deseq, contrast = c("Group","GFP_Mif","GFP_Veh")) 

res.gr.m  <- results(dds.deseq, contrast = c("Group","GR_Mif","GFP_Mif")) 
res.mif.g <- results(dds.deseq, contrast = c("Group","GR_Mif","GR_Veh")) 

# exclude genes with NA FDR value
res.gr    <- res.gr   [!is.na(res.gr   $padj),]
res.mif   <- res.mif  [!is.na(res.mif  $padj),]
res.gr.m  <- res.gr.m [!is.na(res.gr.m $padj),]
res.mif.g <- res.mif.g[!is.na(res.mif.g$padj),]




##################################################################################################
# $$$$$$$$$$$$$$$$$$$ d. get GR/Mif changes at FDR5
genes.gr     <- rownames(res.gr)[res.gr$padj < 0.05]
genes.mif    <- rownames(res.mif)[res.mif$padj < 0.05]
genes.mif.g  <- rownames(res.mif.g)[res.mif.g$padj < 0.05]

my.num.gr    <- length(genes.gr)    # 1385
my.num.mif   <- length(genes.mif)   # 1093
my.num.mif.g <- length(genes.mif.g) # 11


pdf(paste0(my.outprefix,"GR_Heatmap_FDR5_GENES.pdf"), onefile = F, height = 10, width = 10)
my.heatmap.title <- paste0("GR significant (FDR<5%), ", my.num.gr, " genes")
pheatmap(vst.cts.mif[genes.gr,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title,
         cellwidth = 15,
         border    = NA,
         cellheight = 0.15 )
dev.off()



pdf(paste0(my.outprefix,"mif_Heatmap_FDR5_GENES.pdf"), onefile = F, height = 10, width = 10)
my.heatmap.title <- paste0("GR significant (FDR<5%), ", my.num.mif, " genes")
pheatmap(vst.cts.mif[genes.mif,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title,
         cellwidth = 15,
         border    = NA,
         cellheight = 0.15 )
dev.off()


##################################################################################################
# $$$$$$$$$$$$$$$$$$$ e. plot NR3C1/LOC107375066
nr3c1.exp <- list("GFP_Veh" = vst.cts.mif["LOC107375066",1:6],
                  "GR_Veh"  = vst.cts.mif["LOC107375066",7:12],
                  "GFP_Mif" = vst.cts.mif["LOC107375066",13:18],
                  "GR_Mif"  = vst.cts.mif["LOC107375066",19:24])

pdf(paste0(my.outprefix,"_LOC107375066_boxplot.pdf"),height = 5, width = 3.5)
boxplot(nr3c1.exp, col = unique(my.colors), las = 2, ylim = c(9,16), ylab = "DEseq2 VST counts - nr3c1", outline = F)
beeswarm(nr3c1.exp, add = T, pch = 16, pwcol = sex.cols)
text(1.5,15, signif(res.gr["LOC107375066",6],2))
text(3.5,15, signif(res.gr.m["LOC107375066",6],2))
dev.off()



##################################################################################################
# $$$$$$$$$$$$$$$$$$$ f.  Look at the effect of mif in GR O/E cells

#### merge results
gr.mif.merge <- merge(data.frame(res.gr), data.frame(res.mif.g), by = "row.names", suffixes = c(".gr",".gr_m"))

my.spear.cor <- cor.test(gr.mif.merge$log2FoldChange.gr, gr.mif.merge$log2FoldChange.gr_m, method = "spearman") # -0.3416969 
my.rho       <- signif(my.spear.cor$estimate,3)


pdf(paste0(my.outprefix,"AGING_vs_MIG_FC_scatterplot.pdf"))
smoothScatter(gr.mif.merge$log2FoldChange.gr, gr.mif.merge$log2FoldChange.gr_m,
              xlim = c(-6,6), ylim = c(-6,6),
              xlab = paste("log2(FC) with GR O/E"),
              ylab = paste("log2(FC) with GR +/- Mif"  ),
              main = "Killifish Fibroblast")
abline(0,1, col = "grey", lty = "dashed")
abline(h = 0, col = "red", lty = "dashed")
abline(v = 0, col = "red", lty = "dashed")
text(-4.9, 5, paste("Rho = ",my.rho), pos = 4)
text(-4.9, 4.2, paste("p = ",signif(my.spear.cor$p.value,2)), pos = 4)
dev.off()

###
# restrict to GR regulated genes
gr.mif.merge.flt <- gr.mif.merge[gr.mif.merge$Row.names %in% genes.gr,]


my.spear.cor.flt <- cor.test(gr.mif.merge.flt$log2FoldChange.gr, gr.mif.merge.flt$log2FoldChange.gr_m, method = "spearman") #  p-value = 2.133e-12
my.rho.flt       <- signif(my.spear.cor.flt$estimate,3) # -0.725 

pdf(paste0(my.outprefix,"AGING_vs_MIG_FC_scatterplot_GR_Sig_only.pdf"))
plot(gr.mif.merge.flt$log2FoldChange.gr, gr.mif.merge.flt$log2FoldChange.gr_m,
     xlim = c(-6,6), ylim = c(-6,6),
     xlab = paste("log2(FC) with GR O/E"),
     ylab = paste("log2(FC) with GR +/- Mif"  ),
     main = "Killifish Fibroblast (GR FDR < 5% only)",
     col = adjustcolor("black", alpha.f = 0.25))
abline(0,1, col = "grey", lty = "dashed")
abline(h = 0, col = "red", lty = "dashed")
abline(v = 0, col = "red", lty = "dashed")
text(-4.9, 5, paste("Rho = ",my.rho.flt), pos = 4)
text(-4.9, 4.2, paste("p = ",signif(my.spear.cor.flt$p.value,2)), pos = 4)
dev.off()


### alternative analysis: Mif FC for GR regulated genes
gr.up <- gr.mif.merge.flt$Row.names[gr.mif.merge.flt$log2FoldChange.gr >0] # 839 genes
gr.dn <- gr.mif.merge.flt$Row.names[gr.mif.merge.flt$log2FoldChange.gr <0] # 546 genes


mif.logFC <- list("GR_up (839 genes)" = gr.mif.merge.flt$log2FoldChange.gr_m[gr.mif.merge.flt$Row.names %in% gr.up],
                  "GR_dn (546 genes)" = gr.mif.merge.flt$log2FoldChange.gr_m[gr.mif.merge.flt$Row.names %in% gr.dn])


# is the log2FC significantly different from 0?
mif.logFC.gr.up <- wilcox.test(mif.logFC$GR_up, mu = 0, alternative = "less"   ) # p = 1.11864e-89
mif.logFC.gr.dn <- wilcox.test(mif.logFC$GR_dn, mu = 0, alternative = "greater") # p = 9.80985e-39


pdf(paste0(my.outprefix,"_GRtarget_logFC_in_response_to_Mif_boxplot.pdf"),height = 5, width = 3)
boxplot(mif.logFC, outline = F, ylim = c(-1.5,1.5), las = 2, ylab = "DEseq2 log2FC with Mif")
abline(h = 0, col = "red", lty = "dashed")
text(1,1, signif(mif.logFC.gr.up$p.value,2))
text(2,1, signif(mif.logFC.gr.dn$p.value,2))
dev.off()

pdf(paste0(my.outprefix,"_GRtarget_logFC_in_response_to_Mif_violinplot.pdf"),height = 5, width = 3)
vioplot(mif.logFC, ylim = c(-5,5), las = 2, ylab = "DEseq2 log2FC with Mif", col = "lightgrey")
abline(h = 0, col = "red", lty = "dashed")
text(1,-2, signif(mif.logFC.gr.up$p.value,2))
text(2,-2, signif(mif.logFC.gr.dn$p.value,2))
dev.off()
#####################################################################################################################

#######################
sink(file = paste(Sys.Date(),"_DEseq2_GR_Mifepristone_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()
