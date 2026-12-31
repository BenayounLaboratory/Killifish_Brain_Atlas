######################################################################################################
# #### DEBUG
# cts.mat     <- xu.grz.combined
# my.sexes   = c(rep("F",ncol(xu.grz.F.cts)-1),rep("M",ncol(xu.grz.M.cts)-1))
# data.name   <- "Xu23_GRZ_FM"
# age.days    <-  as.numeric(gsub("w","",unlist(lapply(strsplit(colnames(xu.grz.combined   )[-1],"_"),"[[",3))))*7

process_brain_bulk_with_sex <- function( cts.mat, data.name, my.sexes, age.days) {
  
  # get outprefix
  my.outprefix <- paste0(Sys.Date(),"_DEseq2_Bulk_Brain_",data.name)
  
  ##################################################
  ##### 0. preprocess counts and meta data
  # clean up count matrix
  cts.mat$Geneid    <- gsub("gene-","", cts.mat$Geneid, fixed = TRUE)
  rownames(cts.mat) <- cts.mat$Geneid
  colnames(cts.mat) <- gsub("_STAR_Aligned.sortedByCoord.out.bam","",colnames(cts.mat))
  
  # populate meta data
  age.meta <- data.frame("Age_days" = age.days,
                         "Sex"      = my.sexes)
  rownames(age.meta) <- colnames(cts.mat)[-1]
  
  # remove genes without consistent expression (at least half samples)
  my.keep <- apply(cts.mat[,-1]> 0, 1, sum) >= ncol(cts.mat[,-1])
  
  # Now pull out the null/low expressed genes
  flt.matrix           <- round(cts.mat[my.keep,-1])
  rownames(flt.matrix) <- cts.mat[my.keep,1]
  
  ##################################################
  ##### 1. run SVA
  # Set null and alternative models 
  mod1    = model.matrix(~ Age_days + Sex, data = age.meta)
  n.sv.be = num.sv(flt.matrix, mod1, method="be") 
  
  # if there is a significant surrogate variable
  if (n.sv.be > 0) {
    # apply SVAseq algortihm
    my.svseq = svaseq(as.matrix(flt.matrix), mod1, n.sv=n.sv.be, constant = 0.1)
    
    # remove  SV, preserve age and sex
    my.clean <- removeBatchEffect(log2(flt.matrix + 0.1), batch=NULL, covariates=cbind(my.svseq$sv), design=mod1)
    
    # delog and round data for DEseq2 processing
    flt.matrix <- round(2^my.clean-0.1)
  }
  
  ##################################################
  ##### 2. run DESeq2
  # get matrix using age as a modeling covariate
  dds <- DESeqDataSetFromMatrix(countData = flt.matrix,
                                colData   = age.meta,
                                design    = ~ Age_days  + Sex)
  
  # run DESeq normalizations and export results
  dds.deseq <- DESeq(dds)
  
  # plot dispersion
  pdf(paste0(my.outprefix,"_dispersion_plot.pdf"))
  plotDispEsts(dds.deseq)
  dev.off()
  
  # get DESeq2 normalized expression value
  vst.cts <- getVarianceStabilizedData(dds.deseq)
  
  # plot expression
  pdf(paste0(my.outprefix,"_expression_boxplot.pdf"))
  boxplot(vst.cts, las = 2)
  dev.off()
  
  ##################################################
  ##### 3. run MDS analysis
  mds.result <- cmdscale(1-cor(vst.cts,method="spearman"), k = 2, eig = FALSE, add = FALSE, x.ret = FALSE)
  x <- mds.result[, 1]
  y <- mds.result[, 2]
  
  pdf(paste0(my.outprefix,"_MDS_plot.pdf"))
  plot(x, y,
       xlab     = "MDS dimension 1", 
       ylab     = "MDS dimension 2",
       main     = paste0(data.name, " (MDS)"),
       cex      = 3,
       pch      = 1,
       cex.lab  = 1.25,
       cex.axis = 1.25,
       las      = 1   )
  
  text(x, y, colnames(vst.cts), cex =  0.55, col = "grey")
  dev.off()
  
  ##################################################
  ##### 4. get DESeq2 DEGs
  # extract gene significance by DEseq2
  res.age <- results(dds.deseq, name = "Age_days") # FC per day
  
  # exclude genes with NA FDR value
  res.age <- res.age[!is.na(res.age$padj),]
  
  # restrict analysis to only genes, not TEs
  res.age.genes <- res.age[!grepl("NotFur", rownames(res.age)), ]
  
  ### get aging changes at FDR5
  genes.age <- rownames(res.age.genes)[res.age.genes$padj < 0.05]
  my.num.age <- length(genes.age) # 3687
  
  pdf(paste0(my.outprefix,"_AGING_Heatmap_FDR5_GENES.pdf"), onefile = F, height = 10, width = 10)
  my.heatmap.title <- paste0("Brain aging significant (FDR<5%), ", my.num.age, " genes")
  pheatmap::pheatmap(vst.cts[genes.age,],
                     cluster_cols = F,
                     cluster_rows = T,
                     colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
                     show_rownames = F, scale="row",
                     main = my.heatmap.title,
                     cellwidth = 15,
                     border    = NA,
                     cellheight = 0.1 )
  dev.off()
  
  
  # output result tables of combined analysis to text files
  my.out.ct.mat <- paste0(my.outprefix,"_VST_log2_counts_matrix.txt")
  write.table(vst.cts, file = my.out.ct.mat , sep = "\t" , row.names = T, quote = F)
  
  my.out.stats.age <- paste0(my.outprefix,"_AGING_all_genes_statistics.txt")
  write.table(res.age.genes, file = my.out.stats.age , sep = "\t" , row.names = T, quote = F)
  
  my.out.fdr5.age <- paste0(my.outprefix,"_AGING_FDR5_genes_statistics.txt")
  write.table(res.age.genes[genes.age,], file = my.out.fdr5.age, sep = "\t" , row.names = T, quote = F)
  
}


#############################################################
# #### DEBUG
# cts.mat     <- xu.grz.F.cts
# my.sex      <- "F"
# data.name   <- "Xu23_GRZ_F"
# age.days    <- as.numeric(gsub("w","",unlist(lapply(strsplit(colnames(xu.grz.F.cts   )[-1],"_"),"[[",3))))*7

process_brain_bulk <- function( cts.mat, data.name, my.sex = "F", age.days) {
  
  # get outprefix
  my.outprefix <- paste0(Sys.Date(),"_DEseq2_Bulk_Brain_",data.name)
  
  ##################################################
  ##### 0. preprocess counts and meta data
  # clean up count matrix
  cts.mat$Geneid    <- gsub("gene-","", cts.mat$Geneid, fixed = TRUE)
  rownames(cts.mat) <- cts.mat$Geneid
  colnames(cts.mat) <- gsub("_STAR_Aligned.sortedByCoord.out.bam","",colnames(cts.mat))
  
  # populate meta data
  age.meta <- data.frame("Age_days" = age.days,
                         "Sex"      = rep(my.sex,ncol(cts.mat)-1))
  rownames(age.meta) <- colnames(cts.mat)[-1]
  
  # remove genes without consistent expression (at least half samples)
  my.keep <- apply(cts.mat[,-1]> 0, 1, sum) >= ncol(cts.mat[,-1])
  
  # Now pull out the null/low expressed genes
  flt.matrix           <- round(cts.mat[my.keep,-1])
  rownames(flt.matrix) <- cts.mat[my.keep,1]
  
  ##################################################
  ##### 1. run SVA
  # Set null and alternative models (ignore batch)
  mod1    = model.matrix(~ Age_days, data = age.meta)
  n.sv.be = num.sv(flt.matrix, mod1, method="be") 
  
  # if there is a significant surrogate variable
  if (n.sv.be > 0) {
    # apply SVAseq algortihm
    my.svseq = svaseq(as.matrix(flt.matrix), mod1, n.sv=n.sv.be, constant = 0.1)
    
    # remove  SV, preserve age and sex
    my.clean <- removeBatchEffect(log2(flt.matrix + 0.1), batch=NULL, covariates=cbind(my.svseq$sv), design=mod1)
    
    # delog and round data for DEseq2 processing
    flt.matrix <- round(2^my.clean-0.1)
  }

  ##################################################
  ##### 2. run DESeq2
  # get matrix using age as a modeling covariate
  dds <- DESeqDataSetFromMatrix(countData = flt.matrix,
                                colData   = age.meta,
                                design    = ~ Age_days)
  
  # run DESeq normalizations and export results
  dds.deseq <- DESeq(dds)
  
  # plot dispersion
  pdf(paste0(my.outprefix,"_dispersion_plot.pdf"))
  plotDispEsts(dds.deseq)
  dev.off()
  
  # get DESeq2 normalized expression value
  vst.cts <- getVarianceStabilizedData(dds.deseq)
  
  # plot expression
  pdf(paste0(my.outprefix,"_expression_boxplot.pdf"))
  boxplot(vst.cts, las = 2)
  dev.off()
  
  ##################################################
  ##### 3. run MDS analysis
  mds.result <- cmdscale(1-cor(vst.cts,method="spearman"), k = 2, eig = FALSE, add = FALSE, x.ret = FALSE)
  x <- mds.result[, 1]
  y <- mds.result[, 2]
  
  pdf(paste0(my.outprefix,"_MDS_plot.pdf"))
  plot(x, y,
       xlab     = "MDS dimension 1", 
       ylab     = "MDS dimension 2",
       main     = paste0(data.name, " (MDS)"),
       cex      = 3,
       pch      = 1,
       cex.lab  = 1.25,
       cex.axis = 1.25,
       las      = 1   )
  
  text(x, y, colnames(vst.cts), cex =  0.55, col = "grey")
  dev.off()
  
  ##################################################
  ##### 4. get DESeq2 DEGs
  # extract gene significance by DEseq2
  res.age <- results(dds.deseq, name = "Age_days") # FC per day
  
  # exclude genes with NA FDR value
  res.age <- res.age[!is.na(res.age$padj),]
  
  # restrict analysis to only genes, not TEs
  res.age.genes <- res.age[!grepl("NotFur", rownames(res.age)), ]
  
  ### get aging changes at FDR5
  genes.age <- rownames(res.age.genes)[res.age.genes$padj < 0.05]
  my.num.age <- length(genes.age) # 3804
  
  pdf(paste0(my.outprefix,"_AGING_Heatmap_FDR5_GENES.pdf"), onefile = F, height = 10, width = 10)
  my.heatmap.title <- paste0("Brain aging significant (FDR<5%), ", my.num.age, " genes")
  pheatmap::pheatmap(vst.cts[genes.age,],
                     cluster_cols = F,
                     cluster_rows = T,
                     colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
                     show_rownames = F, scale="row",
                     main = my.heatmap.title,
                     cellwidth = 15,
                     border    = NA,
                     cellheight = 0.1 )
  dev.off()
  
  
  # output result tables of combined analysis to text files
  my.out.ct.mat <- paste0(my.outprefix,"_VST_log2_counts_matrix.txt")
  write.table(vst.cts, file = my.out.ct.mat , sep = "\t" , row.names = T, quote = F)
  
  my.out.stats.age <- paste0(my.outprefix,"_AGING_all_genes_statistics.txt")
  write.table(res.age.genes, file = my.out.stats.age , sep = "\t" , row.names = T, quote = F)
  
  my.out.fdr5.age <- paste0(my.outprefix,"_AGING_FDR5_genes_statistics.txt")
  write.table(res.age.genes[genes.age,], file = my.out.fdr5.age, sep = "\t" , row.names = T, quote = F)
  
}

