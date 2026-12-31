setwd('/Volumes/BB_HQ_3/Brain_aging_Simons/scRNAseq/snRNAseq_Brain_Aging_Meta/Downstream_Analyses/Cell_Prop_Analyses/Propeller')
options(stringsAsFactors = F)

library(Seurat)
library(SingleCellExperiment)

# propeller
library(speckle)
library(limma)

# plotting
library(beeswarm)
library(ggplot2) 
library(scales) 

library(ComplexHeatmap)   #
library(circlize)         #

theme_set(theme_bw())


# 2026-07-17
# Calculate and test cell proportions using propeller
# https://phipsonlab.github.io/propeller-paper-analysis/RealDataAnalysis.html

# 2026-07-20
# add beeswarm plot

#############################################################################################
# 0. Load annotated and split strain SCE Objects

load('../../Differential_Expression_Age/DGE_Analysis/2024-02-16_SingleCellExperimnents_objects_PER_STRAIN.RData')

killi.brain.clean.GRZ.sce
# class: SingleCellExperiment 
# dim: 21160 104665 
# metadata(0):
#   assays(2): counts logcounts
# rownames(21160): LOC107382895 LOC107382813 ... NotFur1-Unknown-998-unclear NotFur1-Unknown-999-LTR-LTR
# rowData names(0):
#   colnames(104665): GRZ_Y_F_p_AAACCCACAGCGTAGA-1 GRZ_Y_F_p_AAACCCACAGGTATGG-1 ... GRZ_O_M_4_TTTGTTGGTTTAGAGA-1 GRZ_O_M_4_TTTGTTGTCGAAGTGG-1
# colData names(31): orig.ident nCount_RNA ... SampleID ident
# reducedDimNames(3): PCA UMAP HARMONY
# mainExpName: RNA
# altExpNames(0):


killi.brain.clean.ZMZ.sce
# class: SingleCellExperiment 
# dim: 21160 105274 
# metadata(0):
#   assays(2): counts logcounts
# rownames(21160): LOC107382895 LOC107382813 ... NotFur1-Unknown-998-unclear NotFur1-Unknown-999-LTR-LTR
# rowData names(0):
#   colnames(105274): ZMZ_Y_F_1_AAACCCACAGCTGGTC-1 ZMZ_Y_F_1_AAACCCACATGTAACC-1 ... ZMZ_G_M_3_TTTGTTGGTCGAACAG-1 ZMZ_G_M_3_TTTGTTGGTTAAGGGC-1
# colData names(31): orig.ident nCount_RNA ... SampleID ident
# reducedDimNames(3): PCA UMAP HARMONY
# mainExpName: RNA
# altExpNames(0):
#############################################################################################

#############################################################################################
# 1. Perform Propeller replicate-level cell proportion testing


# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     A. GRZ    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# calculate transformed proportions for statistical testing
props.grz   <- getTransformedProps(clusters  = killi.brain.clean.GRZ.sce$Cell_Identity,
                                   sample    = killi.brain.clean.GRZ.sce$SampleID     ,
                                   transform ="logit")

# calculate covariates
grz.age    <- ifelse(grepl("_Y_",colnames(props.grz$TransformedProps)), "Y", ifelse(grepl("_O_",colnames(props.grz$TransformedProps)), "O","M"))
grz.sex    <- ifelse(grepl("_F_",colnames(props.grz$TransformedProps)), "F", "M")

# overall design for ANOVA testing
grz.design <- model.matrix(~ 0 + grz.age + grz.sex)
grz.design

grz.aging  <- propeller.anova(prop.list=props.grz, design=grz.design, coef = c(1,2,3), robust=TRUE, trend=FALSE, sort=FALSE)
grz.aging
#                              PropMean.grz.ageM PropMean.grz.ageO PropMean.grz.ageY  Fstatistic      P.Value         FDR
# Astrocytes_Radial_Glia             0.057438566       0.046221514       0.036381767  0.55547545 0.5834499358 0.926548384
# Ependymal_cells                    0.017690853       0.014909646       0.014404298  0.69956276 0.5099830433 0.926548384
# Erythrocytes                       0.008806494       0.013353846       0.007458713  0.25882439 0.7748558165 0.926548384
# Microglia                          0.012921743       0.030908041       0.006732394 15.61441323 0.0001221134 0.001953814  *****
# NSPCs                              0.020310731       0.021835385       0.020564720  0.02506799 0.9752780358 0.975278036
# Oligodendrocytes                   0.060869749       0.064017795       0.059906815  0.14190198 0.8686801438 0.926592153
# OPCs                               0.017317802       0.018027998       0.024303010  3.03153849 0.0736696811 0.392904966
# Vascular_smooth_muscle_cells       0.010658719       0.007696726       0.008252521  0.21231851 0.8107298360 0.926548384
# GABAergic_neurons                  0.040655850       0.043508857       0.042896043  0.42373896 0.6610400017 0.926548384
# Granule_Excitatory_Neurons         0.172582885       0.208148177       0.189963362  0.29486439 0.7482072155 0.926548384
# Neurons_misc_1                     0.003430469       0.004893487       0.004229586  1.84798594 0.1865930131 0.746372052
# Neurons_misc_2                     0.101314939       0.077082551       0.049902508  1.33581998 0.2884145174 0.922926456
# Neurons_misc_3                     0.029191787       0.026194769       0.031148123  0.80035642 0.4647182982 0.926548384
# Neurons_misc_4                     0.394390207       0.380683238       0.461246690 11.40858832 0.0006506552 0.005205241  *****
# Purkinje_cells                     0.001518256       0.001444424       0.001641172  0.47823391 0.6276311927 0.926548384
# PV_interneurons                    0.050900950       0.041073545       0.040968280  1.05587791 0.3687329798 0.926548384

# Test Sex
designSex           <- model.matrix(~0 + grz.sex + grz.age)
colnames(designSex) <- c("female","male","MvO","MvY")
mycontr.sex         <- makeContrasts(male-female, levels=designSex)

grz.sex             <- propeller.ttest(prop.list = props.grz, design = designSex, contrasts = mycontr.sex, robust=TRUE,trend=FALSE,sort=FALSE)
grz.sex
#                              PropMean.female PropMean.male PropRatio  Tstatistic    P.Value       FDR
# Astrocytes_Radial_Glia           0.048559069   0.042742392 0.8802144 -0.70756490 0.48839611 0.9367388
# Ependymal_cells                  0.017763387   0.013320351 0.7498768 -1.66020133 0.11442361 0.9153889
# Erythrocytes                     0.008955644   0.010307530 1.1509535 -0.39459398 0.69789979 0.9367388
# Microglia                        0.012924712   0.018759074 1.4514114  0.80942216 0.42898233 0.9367388
# NSPCs                            0.020788857   0.020950588 1.0077797 -0.07173138 0.94361717 0.9893458
# Oligodendrocytes                 0.060501291   0.062356687 1.0306670  0.30213895 0.76605530 0.9367388
# OPCs                             0.020582295   0.020067592 0.9749929 -0.31031585 0.75993228 0.9367388
# Vascular_smooth_muscle_cells     0.009356477   0.008258807 0.8826833 -0.67973307 0.50543621 0.9367388
# GABAergic_neurons                0.045587479   0.039228180 0.8605034 -1.80472874 0.08809897 0.9153889
# Granule_Excitatory_Neurons       0.185463167   0.194946159 1.0511314  0.33161221 0.74406263 0.9367388
# Neurons_misc_1                   0.004188549   0.004189494 1.0002257 -0.36656194 0.71827576 0.9367388
# Neurons_misc_2                   0.069294789   0.077665711 1.1208016  0.01354508 0.98934581 0.9893458
# Neurons_misc_3                   0.029584629   0.028565802 0.9655623 -0.23140292 0.81964646 0.9367388
# Neurons_misc_4                   0.424911352   0.409130067 0.9628598 -1.03567104 0.31425036 0.9367388
# Purkinje_cells                   0.001402315   0.001688231 1.2038887  1.05425830 0.30589469 0.9367388
# PV_interneurons                  0.040135986   0.047823335 1.1915326  1.36652288 0.18882486 0.9367388

################# create plot

##### Bubble plot
grz.aging.data               <- grz.aging
grz.aging.data$OY_log2FC     <- log2(grz.aging.data$PropMean.grz.ageO/grz.aging.data$PropMean.grz.ageY)
grz.aging.data$MY_log2FC     <- log2(grz.aging.data$PropMean.grz.ageM/grz.aging.data$PropMean.grz.ageY)
grz.aging.data$Condition     <- "GRZ_aging"
grz.aging.data$Cell_Type     <- rownames(grz.aging.data)
grz.aging.data$minuslog10FDR <- -log10(grz.aging.data$FDR)

my.max    <-  2.5
my.min    <- -2.5
my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

# # to preserve the wanted order
grz.aging.data$Cell_Type   <- factor(grz.aging.data$Cell_Type, levels = rev(unique(grz.aging.data$Cell_Type)))

pdf(paste0(Sys.Date(),"_GRZ_Aging_Propeller_O_Y_dotplot.pdf"),height = 6, width=5.5)
my.plot <- ggplot(grz.aging.data,aes(x=Condition,y=Cell_Type,colour=OY_log2FC,size=minuslog10FDR))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("Propeller (Aging)") + labs(x = "", y = "Cell Type")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(my.min,my.max))
my.plot <- my.plot + scale_size_area(limits = c(-log10(0.05),3)) + scale_x_discrete(guide = guide_axis(angle = 45)) #+ scale_size(range = c(2,8))
print(my.plot)
dev.off()


##### heatmap
grz.heat <- Heatmap(as.matrix(grz.aging.data[,c("MY_log2FC","OY_log2FC")]), 
        col = colorRamp2(c(-2.5,0, 2.5), c("darkblue", "white", "#CC3333"), transparency = 0, space = "LAB"),
        border = T, rect_gp = gpar(col = "grey", lwd = 0.5) ,
        cluster_rows = F,
        cluster_columns = F,
        column_title = "GRZ aging",
        width  = 2*unit(5, "mm"),
        height = nrow(grz.aging.data)*unit(5, "mm") ) 

pdf(paste0(Sys.Date(),"_GRZ_Aging_Propeller_heatmap_barplot.pdf"),height = 6, width=5.5)
print(grz.heat)
barplot(rev(grz.aging.data$minuslog10FDR), names = rev(grz.aging.data$Cell_Type), horiz = T, las = 1, xlab = "-log10(Propeller FDR)", main = "GRZ aging", xlim = c(0,3), col = "black")
abline(v=-log10(0.05), lty = "dashed", col = "red")
box()
dev.off()

# beeswarm for significant cell types
props.grz.cl       <- as.data.frame(props.grz$Proportions)
props.grz.cl$Group <- unlist(lapply(strsplit(as.character(props.grz.cl$sample), "_Set|_Pilot", perl = T), "[[",1))
props.grz.cl$Group <- factor(props.grz.cl$Group, levels = rev(c("GRZ_Y_F","GRZ_M_F","GRZ_O_F",
                                                                "GRZ_Y_M","GRZ_M_M","GRZ_O_M")))
props.grz.cl$Perc  <- props.grz.cl$Freq * 100
grz.microglia      <- props.grz.cl[props.grz.cl$clusters %in% "Microglia",]
grz.nmisc4         <- props.grz.cl[props.grz.cl$clusters %in% "Neurons_misc_4",]

grz.cols <- rep(NA,nrow(grz.microglia))
grz.cols[grz.microglia$Group %in% "GRZ_Y_F"] <- "deeppink"
grz.cols[grz.microglia$Group %in% "GRZ_M_F"] <- "deeppink3"
grz.cols[grz.microglia$Group %in% "GRZ_O_F"] <- "deeppink4"
grz.cols[grz.microglia$Group %in% "GRZ_Y_M"] <- "deepskyblue"
grz.cols[grz.microglia$Group %in% "GRZ_M_M"] <- "deepskyblue3"
grz.cols[grz.microglia$Group %in% "GRZ_O_M"] <- "deepskyblue4"

pdf(paste0(Sys.Date(),"_GRZ_Aging_Propeller_Mglia_Nmisc4_beeswarm.pdf"),height = 4, width=4)
beeswarm(Perc ~ Group, data = grz.microglia, pch = 16, pwcol = grz.cols, horiz = T, las = 1, xlim = c(0,10), main = "Microglia")
text(7,  6, paste0("Age: FDR = ",signif(0.001953814,2)))
text(7,5.5, paste0("Sex: FDR = ",signif(0.9367388,2)))

beeswarm(Perc ~ Group, data = grz.nmisc4   , pch = 16, pwcol = grz.cols, horiz = T, las = 1, xlim = c(0,60), main = "Neurons_misc_4")
text(10,  6, paste0("Age: FDR = ",signif(0.005205241,2)))
text(10,5.5, paste0("Sex: FDR = ",signif(0.9367388,2)))
dev.off()
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     B. ZMZ    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# calculate transformed proportions for statistical testing
props.zmz   <- getTransformedProps(clusters  = killi.brain.clean.ZMZ.sce$Cell_Identity,
                                   sample    = killi.brain.clean.ZMZ.sce$SampleID     ,
                                   transform ="logit")

# calculate covariates
zmz.age    <- ifelse(grepl("_Y_",colnames(props.zmz$TransformedProps)), "Y", ifelse(grepl("_O_",colnames(props.zmz$TransformedProps)), "O", ifelse(grepl("_G_",colnames(props.zmz$TransformedProps)),"G","M")))
zmz.sex    <- ifelse(grepl("_F_",colnames(props.zmz$TransformedProps)), "F", "M")

# overall design for ANOVA testing
zmz.design <- model.matrix(~ 0 + zmz.age + zmz.sex)
zmz.design

zmz.aging  <- propeller.anova(prop.list=props.zmz, design=zmz.design, coef = c(1,2,3,4), robust=TRUE, trend=FALSE, sort=FALSE)
zmz.aging
#                              PropMean.zmz.ageG PropMean.zmz.ageM PropMean.zmz.ageO PropMean.zmz.ageY Fstatistic      P.Value         FDR
# Astrocytes_Radial_Glia             0.048653132       0.078330569       0.057927892       0.066636101  1.4993981 2.444513e-01 0.391122073
# Ependymal_cells                    0.014529425       0.018155399       0.016829789       0.017782747  0.3851698 7.648098e-01 0.815797164
# Erythrocytes                       0.002850435       0.010197631       0.008349250       0.007056654  0.8623977 4.764846e-01 0.544553861
# Microglia                          0.028056425       0.013529373       0.022721240       0.010390885  8.2226399 8.700641e-04 0.006960513  *****
# NSPCs                              0.024704147       0.022995359       0.029877890       0.023949744  0.8856062 4.650026e-01 0.544553861
# Oligodendrocytes                   0.090214309       0.072713369       0.067362830       0.066345376  3.5846072 3.140973e-02 0.100511135
# OPCs                               0.015555443       0.019121961       0.016054614       0.022276822  3.5944658 3.112870e-02 0.100511135
# Vascular_smooth_muscle_cells       0.007217764       0.008625897       0.010036881       0.011915339  0.8718522 4.716999e-01 0.544553861
# GABAergic_neurons                  0.035593218       0.038706789       0.038016632       0.036763143  0.2489097 8.611649e-01 0.861164872
# Granule_Excitatory_Neurons         0.197284384       0.180415406       0.191084075       0.149914974  1.8532508 1.692511e-01 0.386859692
# Neurons_misc_1                     0.005422534       0.005503657       0.004235244       0.003600151  4.6582268 1.226913e-02 0.065435334
# Neurons_misc_2                     0.106447778       0.049033297       0.077376310       0.037544079  1.5431888 2.337869e-01 0.391122073
# Neurons_misc_3                     0.027821379       0.027502493       0.026692405       0.038680752  3.3069987 4.056895e-02 0.108183862
# Neurons_misc_4                     0.355556420       0.411671644       0.382641837       0.460400233 12.3018312 7.982614e-05 0.001277218  *****
# Purkinje_cells                     0.000691034       0.002264147       0.001338039       0.001878774  1.5047118 2.430968e-01 0.391122073
# PV_interneurons                    0.039402173       0.041233008       0.049455073       0.044864226  0.8694786 4.728492e-01 0.544553861


# Test Sex
designSex           <- model.matrix(~0 + zmz.sex + zmz.age)
colnames(designSex) <- c("female","male","GvM","GvO","GvY")
mycontr.sex         <- makeContrasts(male-female, levels=designSex)

zmz.sex             <- propeller.ttest(prop.list = props.zmz, design = designSex, contrasts = mycontr.sex, robust=TRUE,trend=FALSE,sort=FALSE)
zmz.sex
#                              PropMean.female PropMean.male PropRatio  Tstatistic    P.Value       FDR
# Astrocytes_Radial_Glia           0.063942493   0.061831354 0.9669838  0.24015821 0.81259224 0.9555894
# Ependymal_cells                  0.016730632   0.016918048 1.0112020 -0.16415787 0.87121293 0.9555894
# Erythrocytes                     0.005939350   0.008287635 1.3953775  0.43695142 0.66675382 0.9555894
# Microglia                        0.017685283   0.019663678 1.1118668  0.54447703 0.59198104 0.9555894
# NSPCs                            0.026920603   0.023842967 0.8856773 -1.00226844 0.32788623 0.8743633
# Oligodendrocytes                 0.075150557   0.073167385 0.9736107 -0.38114948 0.70700970 0.9555894
# OPCs                             0.019801430   0.016702990 0.8435244 -1.86736365 0.07620118 0.3757890
# Vascular_smooth_muscle_cells     0.010470676   0.008427265 0.8048444  0.13251964 0.89586511 0.9555894
# GABAergic_neurons                0.038040040   0.036499851 0.9595114 -0.44279070 0.66254923 0.9555894
# Granule_Excitatory_Neurons       0.162658315   0.196691105 1.2092287  1.94475371 0.06563720 0.3757890
# Neurons_misc_1                   0.005269293   0.004111500 0.7802753 -2.59505074 0.01709017 0.2734427
# Neurons_misc_2                   0.065914556   0.069286176 1.0511514 -0.17630977 0.86179555 0.9555894
# Neurons_misc_3                   0.032066723   0.028281792 0.8819670 -1.07047591 0.29683435 0.8743633
# Neurons_misc_4                   0.413623914   0.391511153 0.9465390 -1.75632227 0.09394726 0.3757890
# Purkinje_cells                   0.001703087   0.001382910 0.8120019 -0.57846405 0.56925063 0.9555894
# PV_interneurons                  0.044083049   0.043394191 0.9843736 -0.04416939 0.96519635 0.9651963

################# create plot
### will make a bubble plot with the log2FC change in proportion and propeller FDR
zmz.aging.data            <- zmz.aging
zmz.aging.data$GY_log2FC  <- log2(zmz.aging.data$PropMean.zmz.ageG/zmz.aging.data$PropMean.zmz.ageY)
zmz.aging.data$MY_log2FC  <- log2(zmz.aging.data$PropMean.zmz.ageM/zmz.aging.data$PropMean.zmz.ageY)
zmz.aging.data$OY_log2FC  <- log2(zmz.aging.data$PropMean.zmz.ageO/zmz.aging.data$PropMean.zmz.ageY)
zmz.aging.data$Condition     <- "ZMZ_aging"
zmz.aging.data$Cell_Type     <- rownames(zmz.aging.data)
zmz.aging.data$minuslog10FDR <- -log10(zmz.aging.data$FDR)

my.max    <-  2.5
my.min    <- -2.5
my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

# # to preserve the wanted order
zmz.aging.data$Cell_Type   <- factor(zmz.aging.data$Cell_Type, levels = rev(unique(zmz.aging.data$Cell_Type)))

pdf(paste0(Sys.Date(),"_ZMZ_Aging_Propeller_G_Y_dotplot.pdf"),height = 6, width=5.5)
my.plot <- ggplot(zmz.aging.data,aes(x=Condition,y=Cell_Type,colour=GY_log2FC,size=minuslog10FDR))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("Propeller (Aging)") + labs(x = "", y = "Cell Type")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(my.min,my.max))
my.plot <- my.plot + scale_size_area(limits = c(-log10(0.05),3)) + scale_x_discrete(guide = guide_axis(angle = 45)) #+ scale_size(range = c(2,8))
print(my.plot)
dev.off()


##### heatmap
zmz.heat <- Heatmap(as.matrix(zmz.aging.data[,c("MY_log2FC","OY_log2FC","GY_log2FC")]), 
                    col = colorRamp2(c(-2.5,0, 2.5), c("darkblue", "white", "#CC3333"), transparency = 0, space = "LAB"),
                    border = T, rect_gp = gpar(col = "grey", lwd = 0.5) ,
                    cluster_rows = F,
                    cluster_columns = F,
                    column_title = "zmz aging",
                    width  = 3*unit(5, "mm"),
                    height = nrow(zmz.aging.data)*unit(5, "mm") ) 

pdf(paste0(Sys.Date(),"_ZMZ1001_Aging_Propeller_heatmap_barplot.pdf"),height = 6, width=5.5)
print(zmz.heat)
barplot(rev(zmz.aging.data$minuslog10FDR), names = rev(zmz.aging.data$Cell_Type), horiz = T, las = 1, xlab = "-log10(Propeller FDR)", main = "ZMZ aging", xlim = c(0,3), col = "black")
abline(v=-log10(0.05), lty = "dashed", col = "red")
box()
dev.off()

# beeswarm for significant cell types
props.zmz.cl       <- as.data.frame(props.zmz$Proportions)
props.zmz.cl$Group <- unlist(lapply(strsplit(as.character(props.zmz.cl$sample), "_Set", perl = T), "[[",1))
props.zmz.cl$Group <- factor(props.zmz.cl$Group, levels = rev(c("ZMZ_Y_F","ZMZ_M_F","ZMZ_O_F","ZMZ_G_F",
                                                                "ZMZ_Y_M","ZMZ_M_M","ZMZ_O_M", "ZMZ_G_M")))
props.zmz.cl$Perc  <- props.zmz.cl$Freq * 100
zmz.microglia      <- props.zmz.cl[props.zmz.cl$clusters %in% "Microglia",]
zmz.nmisc4         <- props.zmz.cl[props.zmz.cl$clusters %in% "Neurons_misc_4",]

zmz.cols <- rep(NA,nrow(zmz.microglia))
zmz.cols[zmz.microglia$Group %in% "ZMZ_Y_F"] <- "deeppink"
zmz.cols[zmz.microglia$Group %in% "ZMZ_M_F"] <- "deeppink3"
zmz.cols[zmz.microglia$Group %in% "ZMZ_O_F"] <- "deeppink4"
zmz.cols[zmz.microglia$Group %in% "ZMZ_G_F"] <- "magenta4"
zmz.cols[zmz.microglia$Group %in% "ZMZ_Y_M"] <- "deepskyblue"
zmz.cols[zmz.microglia$Group %in% "ZMZ_M_M"] <- "deepskyblue3"
zmz.cols[zmz.microglia$Group %in% "ZMZ_O_M"] <- "deepskyblue4"
zmz.cols[zmz.microglia$Group %in% "ZMZ_G_M"] <- "royalblue4"

pdf(paste0(Sys.Date(),"_zmz_Aging_Propeller_Mglia_Nmisc4_beeswarm.pdf"),height = 4, width=4)
beeswarm(Perc ~ Group, data = zmz.microglia, pch = 16, pwcol = zmz.cols, horiz = T, las = 1, xlim = c(0,10), main = "Microglia")
text(7,  8, paste0("Age: FDR = ",signif(0.006960513,2)))
text(7,7.5, paste0("Sex: FDR = ",signif(0.9555894,2)))

beeswarm(Perc ~ Group, data = zmz.nmisc4   , pch = 16, pwcol = zmz.cols, horiz = T, las = 1, xlim = c(0,60), main = "Neurons_misc_4")
text(10,  8, paste0("Age: FDR = ",signif(0.001277218,2)))
text(10,7.5, paste0("Sex: FDR = ",signif(0.3757890,2)))
dev.off()
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#############################################################################################


#############################################################################################
# 2. Export results to excel

options(java.parameters = "-Xmx16g" )
require(openxlsx)

propeller.res <- list("GRZ_aging"     = grz.aging,
                      "GRZ_sex"       = grz.sex  ,
                      "ZMZ1001_aging" = zmz.aging,
                      "ZMZ1001_sex"   = zmz.sex  )

write.xlsx(propeller.res, rowNames = TRUE, file = paste0(Sys.Date(),"_GRZ_ZMZ_DESeq2_Aging_Results.xlsx"))


#############################################################################################


#######################
sink(file = paste(Sys.Date(),"_Propeller_snRNAseq_Killifish_Brain_Aging_session_Info.txt", sep =""))
sessionInfo()
sink()




