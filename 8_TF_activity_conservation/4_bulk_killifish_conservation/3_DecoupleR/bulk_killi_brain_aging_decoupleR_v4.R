setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/PUBLIC/Bulk_Brain/DecoupleR')
options(stringsAsFactors = F)

library("DESeq2")        #
library("sva")           #
library("limma")         #
library("decoupleR")     #
library("OmnipathR")     #

library(dplyr)
library(tibble)
library(ggplot2)
library(beeswarm)
library(ggrepel)

library(bitops)
library(ComplexHeatmap)
library(circlize)

theme_set(theme_bw())   

# 2026-08-05
# Use decoupleR bioconductor package (and mouse TF target DB)
# to infer differential TF activity in bulk brain aging data
# https://www.bioconductor.org/packages/release/bioc/vignettes/decoupleR/inst/doc/tf_sc.html
#
# 2026-08-10
# Where available, use sex as a covariate for increased statistical power
#
# 2026-08-18
# run additional bulk brain aging RNAseq datasets

#####################################################################################################################
#### 1. Import DEseq2 data

xu23.grz.FM        <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Xu23_GRZ_FM_AGING_all_genes_statistics.txt")
baum14.mzm0410.M   <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Baumgart2014_MZM0410_M_AGING_all_genes_statistics.txt")
baum16.mzm0410.M   <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Baumgart2016_MZM0410_M_AGING_all_genes_statistics.txt")
mazz22.mzma41.FM   <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Mazzetto2022_MZMA41_FM_AGING_all_genes_statistics.txt")
mazz25.mczs0403.FM <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Mazzetto2025_MCZS0403_FM_AGING_all_genes_statistics.txt")
mazz25.mzm0403.M   <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Mazzetto2025_MZM0403_M_AGING_all_genes_statistics.txt")
mazz25.grz.M       <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Mazzetto2025_GRZ_M_AGING_all_genes_statistics.txt")
costa26.grz.FM     <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Costa2026_GRZ_FM_AGING_all_genes_statistics.txt")
berg24.grz.F       <- read.table("../DESeq2/2026-08-10_DEseq2_Bulk_Brain_Bergmans2024_GRZ_F_AGING_all_genes_statistics.txt")

sacr20.mzm0410.M       <- read.table("../DESeq2/2026-08-18_DEseq2_Bulk_Brain_Sacramento2020_MZM0410_M_AGING_all_genes_statistics.txt")
metge19.grz.M          <- read.table("../DESeq2/2026-08-18_DEseq2_Bulk_Brain_Metge2019_GRZ_M_AGING_all_genes_statistics.txt")
S1DiFra26.mzm0410.M    <- read.table("../DESeq2/2026-08-18_DEseq2_Bulk_Brain_DiFraia2026_1_M_AGING_all_genes_statistics.txt")
S2DiFra26.mzm0410.FM   <- read.table("../DESeq2/2026-08-18_DEseq2_Bulk_Brain_DiFraia2026_MZM0410_FM_AGING_all_genes_statistics.txt")
#####################################################################################################################

#####################################################################################################################
#### 2. Calculate TF network data

load('../../../scRNAseq/snRNAseq_Brain_Aging_Meta/Downstream_Analyses/TF_activity_analysis/2024-03-08_killifish_omnipath_object.RData')

killi.net.cl
# # A tibble: 43,175 × 4
# source       target         mor chain                    
# <chr>        <chr>        <dbl> <chr>                    
#   1 myc          tert           1 myc_tert                 
# 2 LOC107381469 LOC107382206     1 LOC107381469_LOC107382206
# 3 LOC107388645 LOC107382206     1 LOC107388645_LOC107382206
# 4 smad3        LOC107396464     1 smad3_LOC107396464       
# 5 LOC107389156 LOC107396464     1 LOC107389156_LOC107396464

#####################################################################################################################

#####################################################################################################################
#### 2.   Activity inference   

n_tfs <- 10

# format data for analysis
my.deseq2.list         <- list( "Xu_2023"        = list("GRZ_FM"         =  xu23.grz.FM          ),
                                "Baumgart2014"   = list("MZM0410_M"      =  baum14.mzm0410.M     ),
                                "Baumgart2016"   = list("MZM0410_M"      =  baum16.mzm0410.M     ),
                                "Metge_2019"     = list("GRZ_M"          = metge19.grz.M         ),
                                "Sacramento2020" = list("MZM0410_M"      =  sacr20.mzm0410.M     ),
                                "Mazzetto2022"   = list("MZMA41_FM"      =  mazz22.mzma41.FM     ),
                                "Mazzetto2025"   = list("GRZ_M"          =  mazz25.grz.M         ,
                                                        "MCZS0403_FM"    =  mazz25.mczs0403.FM   ,
                                                        "MZM0403_M"      =  mazz25.mzm0403.M     ),
                                "Costa2026"      = list("GRZ_FM"         = costa26.grz.FM        ),
                                "DiFraia2026"    = list("MZM0410_M"      = S1DiFra26.mzm0410.M   ,
                                                        "MZM0410_FM_OT"  = S2DiFra26.mzm0410.FM  ),
                                "Bergmans2024"   = list("GRZ_F"          =  berg24.grz.F         ) ) # Neural Retina


Top_TFs_res.list        <- vector(mode = "list", length = length(my.deseq2.list))
names(Top_TFs_res.list) <- names(my.deseq2.list)

# Run decoupleR for each dataset
for (k in 1:length(my.deseq2.list)) {
  # infer pathway activities from the t-values of the DEGs with aging
  # for each dataset
  
  Top_TFs_res.list[[k]] <- data.frame(matrix(0,0,7))
  colnames(Top_TFs_res.list[[k]]) <- c("statistic", "source","condition","score","p_value","Reg_Rank","Subset")
  
  # Loop over DEseq2 results
  for (i in 1:length(my.deseq2.list[[k]])) {
    
    # Run fgsea scoring
    contrast_acts <- run_fgsea(mat     = my.deseq2.list[[k]][[i]][, 'stat', drop=FALSE],
                               net     = killi.net.cl                                  , 
                               minsize = 5                                             ,
                               seed    = 123456789)
    contrast_acts[contrast_acts$source %in% "LOC107375066",]
    
    # We select the norm_fgsea activities and then we show changes in activity with aging
    # Filter norm_fgsea
    tf.scores         <- contrast_acts[contrast_acts$statistic == 'norm_fgsea',]
    tf.sig            <- tf.scores[tf.scores$p_value < 0.1,]
    tf.sig$Reg_Rank   <- NA
    tf.sig$Subset     <- names(my.deseq2.list[[k]])[i]
    
    # Only keep TF regulons who TF is expressed in cell type
    tf.sig <- tf.sig[tf.sig$source %in% row.names(my.deseq2.list[[k]][[i]]),]
    
    # Add rank information
    msk <- tf.sig$score > 0
    tf.sig$Reg_Rank[msk ]  <- round(rank(-tf.sig[msk, 'score']))
    tf.sig$Reg_Rank[!msk]  <- round(rank(-abs(tf.sig[!msk, 'score'])))
    
    Top_TFs_res.list[[k]]  <- rbind(Top_TFs_res.list[[k]] ,tf.sig)
    
    # Filter top significant TFs in both signs
    tfs <- tf.sig %>%
      arrange(Reg_Rank) %>%
      head(n_tfs) %>%
      pull(source)
    
    f_contrast_acts <- tf.sig %>% filter(source %in% tfs)
    
    # Plot top each direction
    tf.reg.plot <- ggplot(f_contrast_acts, aes(x = reorder(source, score), y = score)) + geom_bar(aes(fill = score), stat = "identity") 
    tf.reg.plot <- tf.reg.plot + scale_fill_gradient2(low = "#333399", mid = "whitesmoke", high = "#CC3333", midpoint = 0, limits = c(-2.5,2.5)) 
    tf.reg.plot <- tf.reg.plot  + theme(axis.title = element_text(face = "bold", size = 12),
                                        axis.text.x = element_text(angle = 45, hjust = 1, size =10),
                                        axis.text.y = element_text(size =10, face= "bold"),
                                        panel.grid.major = element_blank(),
                                        panel.grid.minor = element_blank() ) 
    tf.reg.plot <- tf.reg.plot + xlab("Enriched TF regulons") + ylab("decoupleR score") + theme(plot.title = element_text(hjust = 0.5))
    tf.reg.plot <- tf.reg.plot + ylim(c(-2.5,2.5)) + ggtitle(paste(names(my.deseq2.list[[k]])[i],names(my.deseq2.list)[k])) + coord_flip()
    
    pdf(paste0(Sys.Date(),"_Barplot_decoupleR_fgsea_Top_", n_tfs , "_TF_regulons_", names(my.deseq2.list[[k]])[i], "_",names(my.deseq2.list)[k],"Aging_FDR10.pdf"), width = 4, height = 5)
    print(tf.reg.plot)
    dev.off()
    
  }
  
  write.table(Top_TFs_res.list[[k]], file = paste0(Sys.Date(),"_decoupleR_fgsea_TFregulons_by_CellType_", names(my.deseq2.list)[k], "_FDR10.txt"), sep = "\t", quote = F, row.names = F)
  
  Top_TFs_res.list[[k]]$sign <- sign(Top_TFs_res.list[[k]]$score)
  
}

save(Top_TFs_res.list, file = paste0(Sys.Date(),"_decoupleR_fgsea_TFregulons_by_Killifish_Bulk_Brain_Aging_FDR10.RData"))

#### Export results
options(java.parameters = "-Xmx16g" )
require(openxlsx)

write.xlsx(Top_TFs_res.list, rowNames = F, file = paste0(Sys.Date(),"_Killifish_Bulk_Brain_Aging__DecoupleR_Results_FDR10.xlsx"))
#####################################################################################################################

#####################################################################################################################
# 3. Report on top TFs of interest

# TFs of interest
# [1] "egr1" "irf7" "LOC107375066" "LOC107376749" "LOC107384049" "LOC107385678" "LOC107387991" "nfkb1" "nfya" "pax6" "sox2" "stat1" 
# my.rec.merged.clean$TF_regulon_NAME <- c("egr1","irf7","nr3c1", "rela","bhlhe40", "stat2", "irf3", "nfkb1","nfya","pax6","sox2","stat1") 

top.sc.killi.tfs <- c("LOC107375066","stat1", "LOC107376749", "LOC107384049","LOC107385678","LOC107387991","nfkb1", "nfya","egr1", "pax6", "sox2", "irf7" )
cl.names         <- c("nr3c1","stat1","rela","bhlhe40", "stat2","irf3","nfkb1","nfya","egr1","pax6","sox2","irf7") 

plot.list        <- vector(mode = "list",length(Top_TFs_res.list))
names(plot.list) <- names(Top_TFs_res.list)

for (i in 1:length(Top_TFs_res.list)) {
  
  # output data
  my.cell.types              <- sort(unique(Top_TFs_res.list[[i]]$Subset))
  my.plot.table.mm           <- data.frame(matrix(0,length(top.sc.killi.tfs),length(my.cell.types)))
  colnames(my.plot.table.mm) <- my.cell.types
  rownames(my.plot.table.mm) <- cl.names
  
  
  for (j in 1:length(top.sc.killi.tfs)) {
    
    my.cur.tf <- Top_TFs_res.list[[i]][Top_TFs_res.list[[i]]$source %in% top.sc.killi.tfs[j],]
    
    if(nrow(my.cur.tf) >0) {
      
      for (k in 1:nrow(my.cur.tf)) {
        # populate based on sign, significance and Cell Type
        
        if ( (my.cur.tf[k,]$sign > 0) && (my.cur.tf[k,]$p_value < 0.05)) {
          my.plot.table.mm[j,my.cur.tf[k,]$Subset] <- 1
        } else if ( (my.cur.tf[k,]$sign > 0) && (my.cur.tf[k,]$p_value < 0.1)) {
          my.plot.table.mm[j,my.cur.tf[k,]$Subset] <- 0.5
        } else if ( (my.cur.tf[k,]$sign < 0) && (my.cur.tf[k,]$p_value < 0.05)) {
          my.plot.table.mm[j,my.cur.tf[k,]$Subset] <- -1
        } else if ( (my.cur.tf[k,]$sign < 0) && (my.cur.tf[k,]$p_value < 0.1)) {
          my.plot.table.mm[j,my.cur.tf[k,]$Subset] <- -0.5
        }
        
      }
    }
  }
  
  pdf(paste0(Sys.Date(),"_KilliRecurrent_decoupleR_Regulons_byDataset_",names(Top_TFs_res.list)[i],"_FDR10.pdf"), width = 6, height = 8)
  cur.heat <- Heatmap(my.plot.table.mm, border = T, rect_gp = gpar(col = "grey65", lwd = 0.5),
                      cluster_rows = F, cluster_columns = F,
                      column_title = names(Top_TFs_res.list)[i],
                      width  = ncol(my.plot.table.mm)*unit(7, "mm"),
                      height = nrow(my.plot.table.mm)*unit(7, "mm"),
                      col = colorRamp2(c(-1, 0, 1), c("blue", "grey95", "red")),
                      column_names_rot = 45, column_title_rot = 45)
  print(cur.heat)
  dev.off()
  
  plot.list[[i]] <- cur.heat
}

my.plot <- plot.list[[1]] + plot.list[[2]]  + plot.list[[3]]  + plot.list[[4]]  + plot.list[[5]]  + plot.list[[6]]  + plot.list[[7]]   + plot.list[[8]] +  plot.list[[9]]  + plot.list[[10]] 

pdf(paste0(Sys.Date(),"_KilliRecurrent_decoupleR_Regulons_by_Bulk_Dataset_Killi_Brain_ALL_DATA_FDR10_color.pdf"), width = 20, height = 8)
print(my.plot)
dev.off()
#####################################################################################################################


#######################
sink(file = paste(Sys.Date(),"_DecoupleR_bulk_killi_BrainAging_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()

