###### command line to compare the list of DEGs between sorted and unsorted RNAseq datasets
# done by Jonathan Seguin, DBM, UKBB
# Thu Nov 14 14:43:14 2024
# 
######

# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(edgeR)
library(tidyverse)
library(ggrepel)
library(writexl)
library(ggpubr)
library(ggVennDiagram)
library(pheatmap)
library(openxlsx)



## load the functions -----------------------------------------
source("Src/DE_functions.R")

## load the R objects -----------------------------------------

# load the sorted RNAseq dataset
fits_sorted <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")
list_RNAseq_sorted_2 <- read_xlsx(path = "/Users/Jonathan/Documents/Jurg_team/Federica/28062024_mRNAseq_sorted_Pds5a_Renilla/mRNAseq_PDS5A_sorted_Renilla/Output/DEA/Pds5avsRenilla/DEGs_Pds5avsRenilla_2.xlsx", sheet = 1) # must use this one
# check the duplicated row
dupl <- duplicated(list_RNAseq_sorted_2$GENEID)
dupl_fits_sorted <- list_RNAseq_sorted_2[dupl,]

# load the unsorted RNAseq dataset
fits_unsorted <- readRDS(file = "/Users/Jonathan/Documents/Jurg_team/Federica/mRNAseq_Pds5a_Renilla_2023/mRNAseq_PDS5a_experiment/Output/DEA/Result_removedSamples/Rds/edgeR_fits_results_DEA.rds")
fits_unsorted_onlyDay3 <- readRDS(file = "/Users/Jonathan/Documents/Jurg_team/Federica/mRNAseq_Pds5a_Renilla_2023/mRNAseq_PDS5a_experiment/Output/DEA/Only_day3/Rds/edgeR_fits_results_DEA.rds")


# initialize the mart object
mart <- biomaRt::useMart(biomart = "ENSEMBL_MART_ENSEMBL",
                         dataset = "mmusculus_gene_ensembl")

# load the dge object
dge2 <- readRDS(file = "Output/DEA/Rds/EnsemblGenes.DGEList.filtered.rds")


# perform the comparison between sorted and unsorted datasets -----------------------------------------

# get the deg tables
table_DEG_sorted <- as.data.frame(topTags(fits_sorted$Pds5avsRenilla, 
                                          n = nrow(fits_sorted$Pds5avsRenilla)))

# calculate the rpkm
table_rpkm <- rpkm(dge2)

# select the genes studied by DEA
table_rpkm_DEG_sorted = table_rpkm[rownames(table_rpkm) %in% table_DEG_sorted$GENEID, ]

# get the deg tables
table_DEG_unsorted <- as.data.frame(topTags(fits_unsorted$Pds5avsRenilla_D3, 
                                          n = nrow(fits_unsorted$Pds5avsRenilla_D3)))

# merge the tables
merged_DEG <- merge(x = table_DEG_sorted, y = table_DEG_unsorted, by = "GENEID", suffixes = c("_sorted", "_unsorted"))

# sort the tables
merged_DEG_ordered <- merged_DEG %>% arrange(desc(logFC_sorted))

# add the colors
merged_DEG_ordered$colors = "black"

# update the colors according to the significant FC
id_up_sorted <- merged_DEG_ordered$FDR_sorted <= 0.05 & merged_DEG_ordered$logFC_sorted > 0
id_up_unsorted <- merged_DEG_ordered$FDR_unsorted <= 0.05 & merged_DEG_ordered$logFC_unsorted > 0
id_down_sorted <- merged_DEG_ordered$FDR_sorted <= 0.05 & merged_DEG_ordered$logFC_sorted < 0
id_down_unsorted <- merged_DEG_ordered$FDR_unsorted <= 0.05 & merged_DEG_ordered$logFC_unsorted < 0
merged_DEG_ordered$colors[id_up_sorted] = "orange"
merged_DEG_ordered$colors[id_up_unsorted] = "salmon"
merged_DEG_ordered$colors[id_up_sorted & id_up_unsorted] = "red"
merged_DEG_ordered$colors[id_down_sorted] = "dodgerblue1"
merged_DEG_ordered$colors[id_down_unsorted] = "palegreen2"
merged_DEG_ordered$colors[id_down_sorted & id_down_unsorted] = "green4"


# create the scatterplot
ggplot(merged_DEG_ordered, aes(x = logFC_sorted, y = logFC_unsorted, color = colors)) + 
  geom_point(alpha = 0.5, color = merged_DEG_ordered$colors) + theme_bw() + 
  ylab("log2FC unsorted cells") + xlab("log2FC sorted cells") + 
  theme(axis.title = element_text(size = 14, face = "bold"), axis.text = element_text(size = 12, face = "bold"))


# creates the scatterplots to compare expression vs FC -----------------------------------------

# create the path for the output 
out_plot_comp <- create_dir(path = "Output/DEA/Plot/Comparison")

# get the data set information 
View(table_DEG_sorted)
table_DEG_sorted <- as.data.frame(topTags(fits_sorted$Pds5avsRenilla, 
                                          n = nrow(fits_sorted$Pds5avsRenilla), 
                                          sort.by = NULL))

# calculate the mean rpkm
dt_rpkm <- data.frame("EnsemblID" = rownames(table_rpkm_DEG_sorted),
                      "MeanExprCtrl_rpkm" = rowMeans(table_rpkm_DEG_sorted[, grep(pattern = "Renilla", colnames(table_rpkm_DEG_sorted))]))

# create the dataframe
dt_sortRNAseq <- data.frame("MeanExprCtrl" = rowMeans(fits_sorted$Pds5avsRenilla$fitted.values[, grep(pattern = "Renilla", colnames(fits_sorted$Pds5avsRenilla$fitted.values))]),
                            "log2FC" =  fits_sorted$Pds5avsRenilla$table$logFC,
                            "FDR" = table_DEG_sorted$FDR,
                            "Genes" = fits_sorted$Pds5avsRenilla$genes$SYMBOL,
                            "EnsemblID" = rownames(fits_sorted$Pds5avsRenilla))

# merge with the rpkm table
dt_sortRNAseq <- merge(x = dt_sortRNAseq, y = dt_rpkm, by = "EnsemblID")


# add colors
dt_sortRNAseq$colors <- ifelse(dt_sortRNAseq$FDR <= 0.05, "DEG", "not DEG") 
dt_sortRNAseq$colors[(dt_sortRNAseq$colors == "DEG") & (dt_sortRNAseq$log2FC < 0)] <- "Down"
dt_sortRNAseq$colors[(dt_sortRNAseq$colors == "DEG") & (dt_sortRNAseq$log2FC > 0)] <- "Up"

# add the z-score
dt_sortRNAseq$z_score = scale(dt_sortRNAseq$MeanExprCtrl, center = T, scale = T)

# sort the FC according to the FDR (x-axis)
#dt_sortRNAseq <- dt_sortRNAseq %>% arrange(desc(-log10(FDR)))
dt_sortRNAseq <- dt_sortRNAseq %>% arrange(log10(MeanExprCtrl))


# calculate the average expression for the control (y-axis) (tpm?/cpm?, fitted values ?)

# dot the plot
scatterplot <- ggplot(data = dt_sortRNAseq, aes(x=log2FC, y = log10(MeanExprCtrl_rpkm), color = colors)) + 
  geom_point(alpha = 0.5) + theme_bw() + xlim(-8, 8) +
  labs(x= "log2(FC)", y = "Mean control expr (log10(rpkm))", color = "Dysregulation (FDR < 5%)") +
  scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
  geom_text_repel(data=subset(dt_sortRNAseq[dt_sortRNAseq$colors != "not DEG",]), color="black", aes(label=Genes), size =5)


# save the plot in files
saveFigures(fileName = "comp_exp_FC_sorted_orderFDR_FC_rpkm", ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)


# dot the plot
scatterplot <- ggplot(data = dt_sortRNAseq, aes(x=log2FC, y = log10(MeanExprCtrl), color = colors)) + 
  geom_point(alpha = 0.5) + theme_bw() + xlim(-8, 8) +
  labs(x= "log2(FC)", y = "log10(Mean control expr)", color = "Dysregulation (FDR < 5%)") +
  scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
  geom_text_repel(data=subset(dt_sortRNAseq[dt_sortRNAseq$colors != "not DEG",]), color="black", aes(label=Genes), size =5)


# save the plot in files
saveFigures(fileName = "comp_exp_FC_sorted_orderFDR_FC", ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)


# sort the FC according to the FDR (x-axis)
#dt_sortRNAseq <- dt_sortRNAseq %>% arrange(desc(-log10(FDR)))
dt_sortRNAseq <- dt_sortRNAseq %>% arrange(abs(log2FC))


# calculate the average expression for the control (y-axis) (tpm?/cpm?, fitted values ?)

# dot the plot
scatterplot <- ggplot(data = dt_sortRNAseq, aes(x=abs(log2FC), y = log10(MeanExprCtrl), color = colors)) + 
  geom_point(alpha = 0.5) + theme_bw() + labs(x= "|log2(FC)|", y = "log10(Mean control expr)", color = "Dysregulation (FDR < 5%)") +
  scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
  geom_text_repel(data=subset(dt_sortRNAseq[dt_sortRNAseq$colors != "not DEG",]), color="black", aes(label=Genes), size =5)

# save the plot in files
saveFigures(fileName = "comp_exp_FC_sorted_orderFC", ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)


# do the plot based on the zscore
scatterplot <- ggplot(data = dt_sortRNAseq, aes(x=abs(log2FC), y = log10(z_score), color = colors)) + 
  geom_point(alpha = 0.5) + theme_bw() + labs(x= "|log2(FC)|", y = "log10(Mean control expr)", color = "Dysregulation (FDR < 5%)") +
  scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
  geom_text_repel(data=subset(dt_sortRNAseq[dt_sortRNAseq$colors != "not DEG",]), color="black", aes(label=Genes), size =5)

# save the plot in files
saveFigures(fileName = "comp_exp_FC_sorted_zscore", ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)



## add the information from the unsorted cells  -----------------------------------------

# add the unsorted information
table_DEG_unsorted <- as.data.frame(topTags(fits_unsorted$Pds5avsRenilla_D3, 
                                          n = nrow(fits_unsorted$Pds5avsRenilla_D3), 
                                          sort.by = NULL))
table_DEG_unsorted_only3D <- as.data.frame(topTags(fits_unsorted_onlyDay3$Pds5avsRenilla_D3, 
                                            n = nrow(fits_unsorted_onlyDay3$Pds5avsRenilla_D3), 
                                            sort.by = NULL))

# add the colors
table_DEG_unsorted$color_uns <- ifelse(table_DEG_unsorted$FDR <= 0.05, "DEG", "not DEG") 
table_DEG_unsorted$color_uns[(table_DEG_unsorted$color_uns == "DEG") & (table_DEG_unsorted$logFC < 0)] <- "Down"
table_DEG_unsorted$color_uns[(table_DEG_unsorted$color_uns == "DEG") & (table_DEG_unsorted$logFC > 0)] <- "Up"
table_DEG_unsorted_only3D$color_uns <- ifelse(table_DEG_unsorted_only3D$FDR <= 0.05, "DEG", "not DEG") 
table_DEG_unsorted_only3D$color_uns[(table_DEG_unsorted_only3D$color_uns == "DEG") & (table_DEG_unsorted_only3D$logFC < 0)] <- "Down"
table_DEG_unsorted_only3D$color_uns[(table_DEG_unsorted_only3D$color_uns == "DEG") & (table_DEG_unsorted_only3D$logFC > 0)] <- "Up"



# add the combined colors
dt_sortRNAseq_comb <- merge(x = dt_sortRNAseq, 
                       y = table_DEG_unsorted[, c("GENEID", "color_uns")],
                       by.x = "EnsemblID", by.y = "GENEID")

# add if it is the same colors in the 2 tables
dt_sortRNAseq_comb$combined_color <- apply(dt_sortRNAseq_comb, 1, function(x) ifelse(x["colors"] == x["color_uns"], x["colors"], "not DEG"))

# dot the plot
scatterplot <- ggplot(data = dt_sortRNAseq_comb, aes(x=log2FC, y = log10(MeanExprCtrl), color = combined_color)) + 
  geom_point(alpha = 0.5) + theme_bw() + xlim(-5, 5) +
  labs(x= "log2(FC)", y = "log10(Mean control expr)", color = "Dysregulation (FDR < 5%)") +
  scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
  geom_text_repel(data=subset(dt_sortRNAseq_comb[dt_sortRNAseq_comb$combined_color != "not DEG",]), color="black", aes(label=Genes), size =5)

# save the plot in files
saveFigures(fileName = "comp_exp_FC_sorted_orderFDR_combColors_FC", ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)

# dot the plot
scatterplot <- ggplot(data = dt_sortRNAseq_comb, aes(x=log2FC, y = log10(MeanExprCtrl_rpkm), color = combined_color)) + 
  geom_point(alpha = 0.5) + theme_bw() + xlim(-5, 5) +
  labs(x= "log2(FC)", y = "Mean control expr (log10(rpkm))", color = "Dysregulation (FDR < 5%)") +
  scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
  geom_text_repel(data=subset(dt_sortRNAseq_comb[dt_sortRNAseq_comb$combined_color != "not DEG",]), color="black", aes(label=Genes), size =5)

# save the plot in files
saveFigures(fileName = "comp_exp_FC_sorted_orderFDR_combColors_FC_rpkm", ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)

# save the table in the excel file
write_xlsx(x = list("only sorted" = dt_sortRNAseq,
                    "combined RNA" = dt_sortRNAseq_comb),
          path = file.path(out_plot_comp, "table_data_RNAseq.xlsx"))



### perform the comparisons between sorted and unsorted  -----------------------------------------

# create the output path for the VennDiagram
out_Venn <- create_dir(path = "Output/DEA/Comparison_DEG/Venn")

# filter sorted RNAseq
Up_sorted = table_DEG_sorted %>% dplyr::filter(FDR <= 0.05 & logFC > 0) %>% select(GENEID)
Down_sorted = table_DEG_sorted %>% dplyr::filter(FDR <= 0.05 & logFC < 0) %>% select(GENEID)
Up_unsorted = table_DEG_unsorted %>% dplyr::filter(FDR <= 0.05 & logFC > 0) %>% select(GENEID)
Down_unsorted = table_DEG_unsorted %>% dplyr::filter(FDR <= 0.05 & logFC < 0) %>% select(GENEID)
Up_unsorted_only3D = table_DEG_unsorted_only3D %>% dplyr::filter(FDR <= 0.05 & logFC > 0) %>% select(GENEID)
Down_unsorted_only3D = table_DEG_unsorted_only3D %>% dplyr::filter(FDR <= 0.05 & logFC < 0) %>% select(GENEID)

# filter sorted RNAseq; FC > 1.5
Up_sorted_FC1.5 = table_DEG_sorted %>% dplyr::filter(FDR <= 0.05 & logFC > log2(1.5)) %>% select(GENEID)
Down_sorted_FC1.5 = table_DEG_sorted %>% dplyr::filter(FDR <= 0.05 & logFC < -log2(1.5)) %>% select(GENEID)
Up_unsorted_FC1.5 = table_DEG_unsorted %>% dplyr::filter(FDR <= 0.05 & logFC > log2(1.5)) %>% select(GENEID)
Down_unsorted_FC1.5 = table_DEG_unsorted %>% dplyr::filter(FDR <= 0.05 & logFC < -log2(1.5)) %>% select(GENEID)
Up_unsorted_only3D_FC1.5 = table_DEG_unsorted_only3D %>% dplyr::filter(FDR <= 0.05 & logFC > log2(1.5)) %>% select(GENEID)
Down_unsorted_only3D_FC1.5 = table_DEG_unsorted_only3D %>% dplyr::filter(FDR <= 0.05 & logFC < -log2(1.5)) %>% select(GENEID)


list_venn <- list("Up_sort" = Up_sorted$GENEID,
                  "Down_sort" = Down_sorted$GENEID,
                  "Up_unsort" = Up_unsorted$GENEID,
                  "Down_unsort" = Down_unsorted$GENEID,
                  "Up_uns_3D" = Up_unsorted_only3D$GENEID,
                  "Down_uns_3D" = Down_unsorted_only3D$GENEID)
  

# create the Venn diagram based on the ggVennDiagram function (source = https://cran.r-project.org/web/packages/ggVennDiagram/vignettes/using-ggVennDiagram.html)
Venn <- ggVennDiagram(list_venn[1:4]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn3D <- ggVennDiagram(list_venn[c(1:2, 5:6)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn_Up <- ggVennDiagram(list_venn[c(1,3)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn3D_Up <- ggVennDiagram(list_venn[c(1,5)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn_Down <- ggVennDiagram(list_venn[c(2,4)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn3D_Down <- ggVennDiagram(list_venn[c(2,6)]) + scale_fill_distiller(palette = "Reds", direction = 1)


# save the figure in files
saveFigures(fileName = "VennDiagram_allDEG", ggplot = Venn, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Up", ggplot = Venn_Up, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Down", ggplot = Venn_Down, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_3D", ggplot = Venn3D, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Up_3D", ggplot = Venn3D_Up, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Down_3D", ggplot = Venn3D_Down, dirPlot = out_Venn)


# only based on FC > 1.5
list_venn <- list("Up_sort_FC1.5" = Up_sorted_FC1.5$GENEID,
                  "Down_sort_FC1.5" = Down_sorted_FC1.5$GENEID,
                  "Up_unsort_FC1.5" = Up_unsorted_FC1.5$GENEID,
                  "Down_unsort_FC1.5" = Down_unsorted_FC1.5$GENEID,
                  "Up_unsFC1.5_3D" = Up_unsorted_only3D_FC1.5$GENEID,
                  "Down_unsFC1.5_3D" = Down_unsorted_only3D_FC1.5$GENEID)


# create the Venn diagram 
Venn <- ggVennDiagram(list_venn[1:4]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn3D <- ggVennDiagram(list_venn[c(1:2, 5:6)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn_Up <- ggVennDiagram(list_venn[c(1,3)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn3D_Up <- ggVennDiagram(list_venn[c(1,5)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn_Down <- ggVennDiagram(list_venn[c(2,4)]) + scale_fill_distiller(palette = "Reds", direction = 1)
Venn3D_Down <- ggVennDiagram(list_venn[c(2,6)]) + scale_fill_distiller(palette = "Reds", direction = 1)

# save the figure in files
saveFigures(fileName = "VennDiagram_allDEG_FC1.5", ggplot = Venn, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Up_FC1.5", ggplot = Venn_Up, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Down_FC1.5", ggplot = Venn_Down, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_3D_FC1.5", ggplot = Venn3D, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Up_3D_FC1.5", ggplot = Venn3D_Up, dirPlot = out_Venn)
saveFigures(fileName = "VennDiagram_allDEG_Down_3D_FC1.5", ggplot = Venn3D_Down, dirPlot = out_Venn)




# perform ORA on the combined list -----------------------------------------

# create the output directory for the ORA
out_plot_ORA <- create_dir(path = file.path(out_plot_comp, "ORA"))

# perform the ORA
EnrichmentTerm_Analysis(common = dt_sortRNAseq_comb$EnsemblID[dt_sortRNAseq_comb$combined_color != "not DEG"], outputDir = out_plot_ORA, mart = mart)

# find the universe
universe <- dt_sortRNAseq_comb$EnsemblID

# perform the ORA with Universe
EnrichmentTerm_Analysis(common = dt_sortRNAseq_comb$EnsemblID[dt_sortRNAseq_comb$combined_color != "black"], 
                        outputDir = file.path(out_plot_ORA, "With_Universe"),
                        mart = mart, universe = universe)


# analysis of gene in specific pathways -----------------------------------------

# select the gene list for the MYC target
myc_target_v1 <- mouse_genes[mouse_genes$entrezgene_id %in% Mm.H$HALLMARK_MYC_TARGETS_V1, ]
myc_target_v2 <- mouse_genes[mouse_genes$entrezgene_id %in% Mm.H$HALLMARK_MYC_TARGETS_V2, ]
ribosome_biogenesis <- mouse_genes[mouse_genes$entrezgene_id %in% Mm.c5$GO_RIBOSOME_BIOGENESIS, ]
GO_polycomb <- mouse_genes[mouse_genes$entrezgene_id %in% Mm.c5$GO_PCG_PROTEIN_COMPLEX, ]

# save the list in a list object
list_pathway <- list("myc_target_v1" = myc_target_v1, 
                     "myc_target_v2" = myc_target_v2, 
                     "ribosome_biogenesis" = ribosome_biogenesis,
                     "GO_polycomb" = GO_polycomb)

# do the scatterplot for each pathways
for(path in names(list_pathway)){
  
  # initiation message
  print(paste0(date(), ": start analysis of ", path))
  
  # select the genes
  tmp_dt_sortRNAseq <- dt_sortRNAseq[dt_sortRNAseq$EnsemblID %in% list_pathway[[path]]$ensembl_gene_id, ]
  
  # dot the plot
  scatterplot <- ggplot(data = tmp_dt_sortRNAseq, aes(x=log2FC, y = log10(MeanExprCtrl), color = colors)) + 
    geom_point(alpha = 0.5) + theme_bw() + labs(x= "log2(FC)", y = "log10(Mean control expr)", color = "Dysregulation (FDR < 5%)") +
    scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
    xlim(-1.25, 1.25) +
    geom_text_repel(data=subset(tmp_dt_sortRNAseq[tmp_dt_sortRNAseq$colors != "not DEG",]), color="black", aes(label=Genes), size =5)
  
  # save the plot in files
  saveFigures(fileName = paste0("comp_exp_FC_sorted_orderFDR_FC_", path), ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)
  
  # dot the plot
  scatterplot <- ggplot(data = tmp_dt_sortRNAseq, aes(x=log2FC, y = log10(MeanExprCtrl_rpkm), color = colors)) + 
    geom_point(alpha = 0.5) + theme_bw() + labs(x= "log2(FC)", y = "Mean control expr (log10(rpkm))", color = "Dysregulation (FDR < 5%)") +
    scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
    xlim(-1.25, 1.25) +
    geom_text_repel(data=subset(tmp_dt_sortRNAseq[tmp_dt_sortRNAseq$colors != "not DEG",]), color="black", aes(label=Genes), size =5)
  
  # save the plot in files
  saveFigures(fileName = paste0("comp_exp_FC_sorted_orderFDR_FC_rpkm_", path), ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)
  
  
  
  # select the genes
  tmp_dt_sortRNAseq_comb <- dt_sortRNAseq_comb[dt_sortRNAseq_comb$EnsemblID %in% list_pathway[[path]]$ensembl_gene_id, ]
  
  # dot the plot
  scatterplot <- ggplot(data = tmp_dt_sortRNAseq_comb, aes(x=log2FC, y = log10(MeanExprCtrl), color = combined_color)) + 
    geom_point(alpha = 0.5) + theme_bw() + labs(x= "log2(FC)", y = "log10(Mean control expr)", color = "Dysregulation (FDR < 5%)") +
    scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
    xlim(-1.25, 1.25) +
    geom_text_repel(data=subset(tmp_dt_sortRNAseq_comb[tmp_dt_sortRNAseq_comb$combined_color != "not DEG",]), color="black", aes(label=Genes), size =5)
  
  
  # save the plot in files
  saveFigures(fileName = paste0("comp_exp_FC_sorted_orderFDR_combColors_FC_", path), ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)
  
  # dot the plot
  scatterplot <- ggplot(data = tmp_dt_sortRNAseq_comb, aes(x=log2FC, y = log10(MeanExprCtrl_rpkm), color = combined_color)) + 
    geom_point(alpha = 0.5) + theme_bw() + labs(x= "log2(FC)", y = "Mean control expr (log10(rpkm))", color = "Dysregulation (FDR < 5%)") +
    scale_color_manual(values = c("not DEG" = "black", "DEG" = "blue", "Down" = "red", "Up" = "darkgreen")) +
    xlim(-1.25, 1.25) +
    geom_text_repel(data=subset(tmp_dt_sortRNAseq_comb[tmp_dt_sortRNAseq_comb$combined_color != "not DEG",]), color="black", aes(label=Genes), size =5)
  
  
  # save the plot in files
  saveFigures(fileName = paste0("comp_exp_FC_sorted_orderFDR_combColors_FC_rpkm_", path), ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)
  
  
  # end message
  print(paste0(date(), ": finish analysis of ", path))
}


# create the boxplots -----------------------------------------

# create the comparisons
my_comp <- list(c("not DEG", "Down"), c("not DEG", "Up"))

# add the log10 count for the mean expression control
dt_sortRNAseq$log10_meanExprCtrl = log10(dt_sortRNAseq$MeanExprCtrl)

# add the log10 for the meanExprCtrl
dt_sortRNAseq_comb$log10_meanExprCtrl = log10(dt_sortRNAseq_comb$MeanExprCtrl)

# do the boxplot 
boxplot <- ggviolin(dt_sortRNAseq, x = "colors", y = "log10_meanExprCtrl", 
                    fill = "colors", add = "boxplot", 
                    add.params = list(fill = "white")) +
  stat_compare_means(comparisons = my_comp, method = "wilcox.test")

# add the information
boxplot = boxplot + xlab("Dysregulation (FDR <= 5%)") + ylab("log10(Mean control expr)")

# save the boxplot in a pdf file
saveFigures(fileName = "violinPlot_RNAseq", ggplot = boxplot, dirPlot = out_plot_comp, A4 = T)


# do the boxplot 
boxplot <- ggboxplot(dt_sortRNAseq, x = "colors", y = "log10_meanExprCtrl", 
                    fill = "colors") +
  stat_compare_means(comparisons = my_comp, method = "wilcox.test")

# add the information
boxplot = boxplot + xlab("Dysregulation (FDR <= 5%)") + ylab("log10(Mean control expr)")

# save the boxplot in a pdf file
saveFigures(fileName = "boxplot_RNAseq", ggplot = boxplot, dirPlot = out_plot_comp, A4 = T)



# add the log10 for the meanExprCtrl
dt_sortRNAseq_comb$log10_meanExprCtrl = log10(dt_sortRNAseq_comb$MeanExprCtrl)


# do the boxplot 
boxplot <- ggviolin(dt_sortRNAseq_comb, x = "combined_color", 
                     y = "log10_meanExprCtrl", fill = "combined_color", 
                     add = "boxplot", add.params = list(fill = "white")) +
  stat_compare_means(comparisons = my_comp, method = "wilcox.test" )

# add the information
boxplot = boxplot + xlab("Dysregulation (FDR <= 5%)") + ylab("log10(Mean control expr)")

# save the boxplot in a pdf file
saveFigures(fileName = "violinPlot_combined", ggplot = boxplot, dirPlot = out_plot_comp, A4 = T)



# do the boxplot 
boxplot <- ggboxplot(dt_sortRNAseq_comb, x = "combined_color", y = "log10_meanExprCtrl", 
                     fill = "combined_color") +
  stat_compare_means(comparisons = my_comp, method = "wilcox.test")

# add the information
boxplot = boxplot + xlab("Dysregulation (FDR <= 5%)") + ylab("log10(Mean control expr)")

# save the boxplot in a pdf file
saveFigures(fileName = "boxplot_combined", ggplot = boxplot, dirPlot = out_plot_comp, A4 = T)




# create the scatterplot for the FC comparison between the 2 RNAseq datasets -----------------------------------------


# create the dataframe for the scatterplot by merging the DEG_tables
dt_scatterplot <- merge(x = table_DEG_sorted[, c("GENEID", "logFC", "PValue", "FDR", "SYMBOL")],
                        y = table_DEG_unsorted_only3D[, c("GENEID", "logFC", "PValue", "FDR")],
                        by = "GENEID", suffixes = c(".sorted", ".unsorted_3D"))

# add the significant genes
colors <- rep("n.s", nrow(dt_scatterplot))
colors[dt_scatterplot$FDR.unsorted_3D < 0.05] = "DEG unsorted"
colors[dt_scatterplot$FDR.sorted < 0.05] = "DEG sorted"
colors[(dt_scatterplot$FDR.sorted < 0.05) & (dt_scatterplot$FDR.unsorted_3D < 0.05)] = "DEG sorted & unsorted"
dt_scatterplot$colors = colors


# get the gene lists
Ctrl_genes <- c("Meis1", "Hoxa9", "Pds5a", "Pds5b", "Pbx3", "Flt3", "Myc")
updates_genes <- c("Snhg8", "Rps4x", "Tfap4", "Npm1", "Mrpl38","Chchd4", "Nsun2", "Acy1",
                   "Set", "Ntmt1", "Pwp2", "Myc", "Flt3", "Rasa4", "Ppargc1b", "Dtd1",
                   "Calr3", "Neurl2", "Epha2", "Bzw2", "Asrgl1", "Dars2", 
                   "Ccnd1", "Acat3", "Mif", "Ass1", "Suclg2", 
                   "Pomt1", "Mtfp1", "Npm3",  "Gcat", "Atp23", "Ybx3", "Pbk",
                   "Trub1")
updates_genes <- unique(updates_genes)
genes_toDisplay <- unique(c(Ctrl_genes, updates_genes))


# get coefficient correlation
coeff_corr <- round(cor(dt_scatterplot$logFC.sorted, dt_scatterplot$logFC.unsorted_3D, method = "pearson"), 3)

# create the scatterplot
scatterplot <- ggplot(data = dt_scatterplot, aes(x = logFC.unsorted_3D, y = logFC.sorted)) + 
  geom_point(aes(color = colors, fill = colors, alpha = 70, size = 2), shape = 21) + 
  theme_classic() + labs(x = "sorted (log2 FC)", y = "unsorted (log2 FC)") +
  scale_fill_manual(values = c("n.s" = "gray80", "DEG sorted & unsorted" = "goldenrod",
                               "DEG unsorted" = "orchid3", "DEG sorted" = "lightseagreen")) + 
  scale_color_manual(values = c("n.s" = "gray60", "DEG sorted & unsorted" = "goldenrod4",
                                "DEG unsorted" = "orchid4", "DEG sorted" = "darkcyan")) +
  geom_smooth(method = lm, colour = "black") + 
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5, size = 30),
        axis.title = element_text(size =  22),
        axis.text = element_text(size = 20),
        legend.title = element_blank(),
        legend.text = element_text(size = 20)) + 
  guides(alpha = "none", size = "none", color = guide_legend(override.aes = list(size = 4))) +
  geom_text_repel(data = subset(dt_scatterplot[toupper(dt_scatterplot$SYMBOL) %in% toupper(genes_toDisplay), ]),
                  color = "black", aes(label = SYMBOL), size = 4, min.segment.length = Inf)

# save the scatterplot 
saveFigures(fileName = "scatterplot_comparisons_RNAseq_sort_unsort", 
            ggplot = scatterplot, dirPlot = out_plot_comp, A4 = T)



# create the heatmap for the comparison between cells -----------------------------------------

# extract the information for the heatmap
dt_scatterplot_select <- dt_scatterplot[toupper(dt_scatterplot$SYMBOL) %in% toupper(Ctrl_genes),]

# convert to the matrix for the heatmap
mat_ht <- as.matrix(dt_scatterplot_select[, grep(pattern = "logFC", colnames(dt_scatterplot_select))])
rownames(mat_ht) = dt_scatterplot_select$SYMBOL

# create the matrix for the FDR
mat_ht_FDR <- as.matrix(dt_scatterplot_select[, grep(pattern = "FDR", colnames(dt_scatterplot_select))])
rownames(mat_ht_FDR) = dt_scatterplot_select$SYMBOL
mat_ht_FDR_star = mat_ht_FDR

# add the star information
mat_ht_FDR_star[mat_ht_FDR < 0.001] <- "***"
mat_ht_FDR_star[(mat_ht_FDR > 0.001) & (mat_ht_FDR < 0.05)] <- "**"
mat_ht_FDR_star[(mat_ht_FDR > 0.05) & (mat_ht_FDR < 0.1)] <- "*"
mat_ht_FDR_star[mat_ht_FDR > 0.1] <- ""
mat_ht_FDR_star[is.na(mat_ht_FDR_star)] <- ""

# set the max value
max_value <- max(abs(mat_ht))

# update the colnames
colnames(mat_ht) = c("sorted", "unsorted")

# draw the heatmap
pheatmap <- pheatmap::pheatmap(mat_ht,
                               scale = "none",
                               cluster_cols = F, 
                               fontsize_row=10,
                               cellheight=20,
                               cellwidth=20,
                               color=colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100),
                               breaks = seq(-max_value, max_value, length.out = 100),
                               border_color= 'white',
                               #annotation_col=mysampleCol, 
                               #show_colnames = F,
                               #annotation_colors=list(Cluster=myColorS_red,
                               #                       treat = c("CTRL" = "darkblue", "MF9" = "darkred"),
                               #                        day = c("D10" = "#FCE0DD", "D60" = "#C51B8A")),
                               display_numbers = mat_ht_FDR_star,
                               fontsize_number =15)

# save the heatmap
pdf(file =  file.path(out_plot_comp, "heatmap_comp_sortVsUnsort.pdf"), width = 15, height = 20)
pheatmap
dev.off()



# perform ORA on the ccomparison Up and Down DEGs -----------------------------------------

# get dataframe from the fits object
dt_fits_sorted <- as.data.frame(topTags(fits_sorted$Pds5avsRenilla, n = nrow(fits_sorted$Pds5avsRenilla)))
dt_fits_unsorted <- as.data.frame(topTags(fits_unsorted_onlyDay3$Pds5avsRenilla_D3, n = nrow(fits_unsorted_onlyDay3$Pds5avsRenilla_D3)))

# add entrez ID for unsorted dt
dt_fits_unsorted = merge(x=dt_fits_unsorted, y = mouse_genes[, 1:2], by.x = "ID", 
                           by.y = "ensembl_gene_id")

# save the list of entrezId gene for each comparison
list_DEG <- list("Up_sorted" = na.omit(dt_fits_sorted$ENTREZID[dt_fits_sorted$FDR <= 0.05 & dt_fits_sorted$logFC > 0]),
                 "Up_unsorted" = na.omit(dt_fits_unsorted$entrezgene_id[dt_fits_unsorted$FDR <= 0.05 & dt_fits_unsorted$logFC > 0]),
                 "Down_sorted" = na.omit(dt_fits_sorted$ENTREZID[dt_fits_sorted$FDR <= 0.05 & dt_fits_sorted$logFC < 0]),
                 "Down_unsorted" = na.omit(dt_fits_unsorted$entrezgene_id[dt_fits_unsorted$FDR <= 0.05 & dt_fits_unsorted$logFC < 0]))

# do the comparison for the ORA
ck <- compareCluster(geneClusters = list_DEG, fun = enrichGO, ont = "BP", OrgDb = "org.Mm.eg.db")

# create the figure
dotplot_comp <- dotplot(ck) + theme_bw() + ggtitle("Comparison between sorted and unsorted RNAseq") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
                                 axis.title = element_text(size =  18),
                                 axis.text = element_text(size = 16),
                                 legend.text = element_text(size = 16),
                                 legend.title = element_text(size = 18)) 

# save the figure
saveFigures(fileName = "comp_ORA_up_Down_RNAseq", ggplot = dotplot_comp, dirPlot = out_plot_comp, A4 = T)

# create the palette
down_pal <- colorRampPalette(colors = c("azure", "dodgerblue4"))(n=100)
up_pal <- colorRampPalette(colors = c("bisque", "brown4"))(n=100)

# perform ORA
ORA_down_BP <- enrichGO(list_DEG$Down_sorted, OrgDb = org.Mm.eg.db, ont = "BP")
ORA_up_BP <- enrichGO(list_DEG$Up_sorted, OrgDb = org.Mm.eg.db, ont = "BP")
ORA_down_unsort_BP_2 <- enrichGO(list_DEG$Down_unsorted, OrgDb = org.Mm.eg.db, ont = "BP")
ORA_up_unsort_BP <- enrichGO(list_DEG$Up_unsorted, OrgDb = org.Mm.eg.db, ont = "BP")


# create the barplot for the paper
down_sort_barplot <- barplot(ORA_down_BP, showCategory = 10) + theme_classic() + 
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top pathway GO-BP; down DEG (FDR < 5%)\n HA-Hoxa9 RNAseq, Pds5a vs Renilla ") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16)) 
saveFigures(fileName = "barplot_down_sorted", ggplot = down_sort_barplot, 
            dirPlot = out_plot_comp, A4 = T)


down_unsort_barplot <- barplot(ORA_down_unsort_BP, showCategory = 10) + theme_classic() + 
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top pathway GO-BP; down DEG (FDR < 5%)\n RNAseq, Pds5a vs Renilla ") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16)) 
saveFigures(fileName = "barplot_down_unsorted", ggplot = down_unsort_barplot, 
            dirPlot = out_plot_comp, A4 = T)


up_sort_barplot <- barplot(ORA_up_BP, showCategory = 10) + theme_classic() + 
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(up_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top pathway GO-BP; up DEG (FDR < 5%)\n HA-Hoxa9 RNAseq, Pds5a vs Renilla ") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16)) 
saveFigures(fileName = "barplot_up_sorted", ggplot = up_sort_barplot, 
            dirPlot = out_plot_comp, A4 = T)


up_unsort_barplot <- barplot(ORA_up_unsort_BP, showCategory = 10) + theme_classic() + 
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(up_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top pathway GO-BP; up DEG (FDR < 5%)\n RNAseq, Pds5a vs Renilla ") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16)) 
saveFigures(fileName = "barplot_up_unsorted", ggplot = up_unsort_barplot, 
            dirPlot = out_plot_comp, A4 = T)



# create the table of genes
genes <- getBM(filters = "ensembl_gene_id",
               attributes = c("ensembl_gene_id","entrezgene_id", "external_gene_name"),
               values = common,
               mart = mart)


# select the list gene for the database
m_t2g <- msigdbr(species = "Mus musculus", category = "H") %>% dplyr::select(gs_name, entrez_gene)

# perform the enrichment analysis
enr <- enricher(list_DEG$Down_unsorted, TERM2GENE = m_t2g)
enr <- setReadable(enr, OrgDb = org.Mm.eg.db, keyType = "ENTREZID") # convert the genesymbol name

dotplot(enr, showCategory=20)  + 
  ggtitle(title) + theme(title = element_text(size = 20, face = "bold"))

down_unsort_barplot <- barplot(enr, showCategory = 10) + theme_classic() + 
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top pathway Hallmark; down DEG (FDR < 5%)\n RNAseq, Pds5a vs Renilla ") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16)) 
saveFigures(fileName = "barplot_down_unsorted_hallmark", ggplot = down_unsort_barplot, 
            dirPlot = out_plot_comp, A4 = T)




enr <- enricher(list_DEG$Up_unsorted, TERM2GENE = m_t2g)
enr <- setReadable(enr, OrgDb = org.Mm.eg.db, keyType = "ENTREZID") # convert the genesymbol name

dotplot(enr, showCategory=20)  + 
  ggtitle(title) + theme(title = element_text(size = 20, face = "bold"))

up_unsort_barplot <- barplot(enr, showCategory = 10) + theme_classic() + 
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(up_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top pathway Hallmark; up DEG (FDR < 5%)\n RNAseq, Pds5a vs Renilla ") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16)) 
saveFigures(fileName = "barplot_up_unsorted_hallmark", ggplot = up_unsort_barplot, 
            dirPlot = out_plot_comp, A4 = T)






## add custom pathways to Down DEGs -----------------------------------------
# source: https://yulab-smu.top/biomedical-knowledge-mining-book/universal-api.html

# example
cell_marker_data <- vroom::vroom('http://bio-bigdata.hrbmu.edu.cn/CellMarker/download/Human_cell_markers.txt')

# create the dataframe from the custom pathways
dt_custom_pathways <- NULL
for(path in names(custom_pathways)){
  
  dt_custom_pathways <- rbind(dt_custom_pathways, data.frame("pathway" = path, "genes" = custom_pathways[[path]]))
  
}

# get the list of ensemblID for the down unsorted DEG
unsorted_down <- na.omit(dt_fits_unsorted$ID[dt_fits_unsorted$FDR <= 0.05 & dt_fits_unsorted$logFC < 0])


# perform the ORA based on the custom pathways
ORA_result_500 <- enricher(unsorted_down, TERM2GENE = dt_custom_pathways)
ORA_result_1200 <- enricher(unsorted_down, TERM2GENE = dt_custom_pathways, maxGSSize = 1200) # to take in account the limit for Hoxa9 repressed


# add Slany result for down genes
merge_table <- rbind(ORA_down_unsort_BP@result, ORA_result_1200@result[c(1,3), ])

# sort the table 
merge_table = merge_table[sort.int(merge_table$Count, decreasing = T, index.return = T)$ix, ]

# update the pathway names
merge_table$Description <- gsub(pattern = "Slany", replacement = "", merge_table$Description)
merge_table$Description <- gsub(pattern = "induced", replacement = "activated", merge_table$Description)


# create the merge ORA result
merge_ORA_res <- ORA_down_unsort_BP
merge_ORA_res@result = merge_table



# create the barplot
barplot_paper <- barplot(merge_ORA_res, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway; Down DEG (FDR < 0.05)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))

# save the plot in pdf files
saveFigures(fileName = "barplot_down_unsorted_Slany", ggplot = barplot_paper, dirPlot = out_plot_comp, A4 = T)





# comparison with scRNAseq results ----------------------------------------

# create the output directory for the comparison with the scRNAseq
out_scRNAseq <- create_dir(path = "Output/DEA/Comparison_scRNAseq_RNAseq_pathway")

# load the fits
fits_Athimed_allPhase_finalAnnot <- readRDS(file = "/Users/Jonathan/Documents/Jurg_team/Federica/scrnaseq_amandine_d10_d60_remapping_starsolo/Rds/Athimed_analysis_scRNAseq/CTR_D10_D60_final_annotation/edgeR_fits_annotations_allcomp.rds")

# get the list of down genes in the sorted RNAseq
dt_fits_sorted_DEG <- as.data.frame(topTags(fits_sorted$Pds5avsRenilla, n = nrow(fits_sorted$Pds5avsRenilla), p.value = 0.05))
dt_fits_sorted_down <- dt_fits_sorted %>% filter(logFC < 0) %>% filter(FDR < 0.05)

# extract the up genes in the gran-1 cluster
dt_gran1_D10_DEG_FDR0.1 <- as.data.frame(topTags(fits_Athimed_allPhase_finalAnnot$granu1.D10, n = nrow(fits_Athimed_allPhase_finalAnnot$granu1.D10), p.value = 0.1))
dt_gran1_D10_DEG_FDR0.1_up <- dt_gran1_D10_DEG_FDR0.1 %>% filter(logFC > 0)

# extract the up genes in the gran-2 cluster
dt_gran2_D10_DEG_FDR0.1 <- as.data.frame(topTags(fits_Athimed_allPhase_finalAnnot$granu2.D10, n = nrow(fits_Athimed_allPhase_finalAnnot$granu2.D10), p.value = 0.1))
dt_gran2_D10_DEG_FDR0.1_up <- dt_gran2_D10_DEG_FDR0.1 %>% filter(logFC > 0)

# extract the up genes in the gran-3 cluster
dt_gran3_D10_DEG_FDR0.1 <- as.data.frame(topTags(fits_Athimed_allPhase_finalAnnot$granu3.D10, n = nrow(fits_Athimed_allPhase_finalAnnot$granu3.D10), p.value = 0.1))
dt_gran3_D10_DEG_FDR0.1_up <- dt_gran3_D10_DEG_FDR0.1 %>% filter(logFC > 0)


# create the table to summarize the results comparisons
dt_comp_RNA_scRNA <- data.frame("Gene" = dt_fits_sorted_DEG$SYMBOL,
                                "logFC" = dt_fits_sorted_DEG$logFC)

# add column to replace the logFC to up or down
dt_comp_RNA_scRNA$DEG_orientation <- ifelse(dt_comp_RNA_scRNA$logFC < 0, "Down", "Up")

# add scRNAseq results by cluster (FDR < 10%)
scRNAseq_clst <- c("GMPgranulocytesprog.D10", "GMPgranulocytesprog.D60", "granu1.D10", 
                   "granu1.D60", "granu2.D10", "granu2.D60", "granu3.D10", "granu3.D60",
                   "granu4.D10", "granu4.D60") # based on MYC target pathway from Msig C2 database
for(clust in scRNAseq_clst){
  
   print(paste0("Add the result from the cluster ", clust))
  
  # get the fit
  fit_tmp <- fits_Athimed_allPhase_finalAnnot[[clust]]
  
  # get the dysregulated result
  dt_tmp <- as.data.frame(topTags(fit_tmp, n = nrow(fit_tmp), p.value = 0.1))
  
  # add column to the dataframe
  dt_comp_RNA_scRNA$tmp <- NA
  
  # get down genes
  down <- dt_tmp %>% filter(logFC < 0) %>% select(SYMBOL)

  # get up genes
  up <- dt_tmp %>% filter(logFC > 0) %>% select(SYMBOL)
  
  # update the tmp column
  dt_comp_RNA_scRNA$tmp[dt_comp_RNA_scRNA$Gene %in% down$SYMBOL] = "Down"
  dt_comp_RNA_scRNA$tmp[dt_comp_RNA_scRNA$Gene %in% up$SYMBOL] = "Up"
  
  # update the colnames
  colnames(dt_comp_RNA_scRNA)[grep(pattern = "tmp", colnames(dt_comp_RNA_scRNA))] = paste0("DEG_", clust)
  colnames(dt_comp_RNA_scRNA) = gsub(pattern = ".", replacement = "_", colnames(dt_comp_RNA_scRNA), fixed = T) 
}

# count in how many the clusters in scRNAseq the gene was found dysregulated
dt_comp_RNA_scRNA$count_clusters = rowSums(!is.na(dt_comp_RNA_scRNA[,4:13]))

# select the gene list for the Slany result
Slany_Hoxa9_rep <- mouse_genes[mouse_genes$ensembl_gene_id %in% dt_custom_pathways$genes[dt_custom_pathways$pathway == "Slany Hoxa9 repressed" ], ]
Slany_Hoxa9_act <- mouse_genes[mouse_genes$ensembl_gene_id %in% dt_custom_pathways$genes[dt_custom_pathways$pathway == "Slany Hoxa9 activated" ], ]
Slany_Meis1_ind <- mouse_genes[mouse_genes$ensembl_gene_id %in% dt_custom_pathways$genes[dt_custom_pathways$pathway == "Slany Meis1 induced" ], ]
Slany_Meis1_rep <- mouse_genes[mouse_genes$ensembl_gene_id %in% dt_custom_pathways$genes[dt_custom_pathways$pathway == "Slany Meis1 repressed" ], ]

# add information about the gene set pathway
dt_comp_RNA_scRNA$Slany_Hoxa9_rep = dt_comp_RNA_scRNA$Gene %in%  Slany_Hoxa9_rep$external_gene_name
dt_comp_RNA_scRNA$Slany_Hoxa9_act = dt_comp_RNA_scRNA$Gene %in%  Slany_Hoxa9_act$external_gene_name
dt_comp_RNA_scRNA$Slany_Meis1_ind = dt_comp_RNA_scRNA$Gene %in%  Slany_Meis1_ind$external_gene_name
dt_comp_RNA_scRNA$Slany_Meis1_rep = dt_comp_RNA_scRNA$Gene %in%  Slany_Meis1_rep$external_gene_name
dt_comp_RNA_scRNA$myc_target_v1 = dt_comp_RNA_scRNA$Gene %in%  myc_target_v1$external_gene_name
dt_comp_RNA_scRNA$myc_target_v2 = dt_comp_RNA_scRNA$Gene %in%  myc_target_v2$external_gene_name

# order according to the count of clusters
dt_comp_RNA_scRNA = dt_comp_RNA_scRNA[sort.int(dt_comp_RNA_scRNA$count_clusters, decreasing = T, index.return = T)$ix,]

# export in excel files
## create and write workbook
wb <- openxlsx::createWorkbook()

## create style
trueStyle <- createStyle(fontColour = "green4", bgFill = "#B3E2CD")
downStyle <- createStyle(fontColour = "blue", bgFill = "#29B5E6")
upStyle <- createStyle(fontColour = "darkred", bgFill = "#fc7f7f")

## create the sheet for the Up-Up DEGs
sheet = "RNAseq DEG (FDR < 5%)"
addWorksheet(wb, sheet)

# create style, in this case bold header
header_st <- createStyle(textDecoration = "Bold")

# write the data in the excel file
writeData(wb, sheet = sheet, x = dt_comp_RNA_scRNA, headerStyle = header_st)

# add format
conditionalFormatting(wb, 
                      sheet = sheet, 
                      cols = 2:(ncol(dt_comp_RNA_scRNA)),
                      rows = 2:(nrow(dt_comp_RNA_scRNA)+1),
                      type = "contains",
                      rule = "TRUE", 
                      style = trueStyle)
conditionalFormatting(wb, 
                      sheet = sheet, 
                      cols = 2:(ncol(dt_comp_RNA_scRNA)),
                      rows = 2:(nrow(dt_comp_RNA_scRNA)+1),
                      type = "contains",
                      rule = "Down", 
                      style = downStyle)
conditionalFormatting(wb, 
                      sheet = sheet, 
                      cols = 2:(ncol(dt_comp_RNA_scRNA)),
                      rows = 2:(nrow(dt_comp_RNA_scRNA)+1),
                      type = "contains",
                      rule = "Up", 
                      style = upStyle)


# save in the excel file
openxlsx::saveWorkbook(wb, file = file.path(out_scRNAseq, "comparison_DEG_scRNAseq_pathways.xlsx"), overwrite = T)



# create GSEA plot for the Federica's paper ----------------------------------------

###### function to a vector which contains a list genes for a GSEA analysis based on fit object (provided by EdgeR)
###### return a vector object, with decreased rank FC values named with the EntrezId of corresponding genes
# fit, DGELRT object, contains DEA results provided by EdgeR object (must contains entrezID names)
#####
getGeneListforGSEA_v1 <- function(fit){
  
  # check if the fit contains a entrezID column
  if(!any(colnames(fit$genes) == "ENTREZID")) stop("No ENTREZID column in the Gene table of the fit object!")
  
  # select genes with entrezID
  genes <- fit$genes[!is.na(fit$genes$ENTREZID),]
  
  # select the FC
  subtable <- fit[!is.na(fit$genes$ENTREZID),]
  rank_val = subtable$table$logFC / abs(subtable$table$logFC) * (-log10(subtable$table$PValue))
  rank_val[is.na(rank_val)] = 0
  id_FC <- order(rank_val, decreasing = T)
  FC <-  rank_val[id_FC]
  names(FC) <- subtable$genes$ENTREZID[id_FC]
  
  #subtable <- fit[!is.na(fit$genes$ENTREZID),]
  #id_FC <- sort(subtable$table$logFC, index.return = T, decreasing = T)
  #FC <-  subtable$table$logFC[id_FC$ix]
  #names(FC) <- subtable$genes$ENTREZID[id_FC$ix]
  
  # removes duplicate
  FC = FC[!duplicated(names(FC))]
  
  # return the vector
  return(FC)
}



# function to perform a GSEA based on hallmark database
###### function to perform GSEA based on fit object (provided by EdgeR), saved the result in excel files
# fit, DGELRT object, contains DEA results provided by EdgeR object (must contains entrezID names)
# list_dbs, vector of character values, must contain of database available in the environment (i.e c("Mm.H", "Mm.c2", etc...))
# filename, character value, names of the excel file
# path, character value, name of the directory which mut contain the excel file 
#####
GSEA_hallmark_v1 <- function(fit, list_dbs, filename, path = getwd(), name){
  
  # create the title
  new_title <- paste(unlist(strsplit(name, split = "\\.")), collapse = " ")
  
  # check if the output directory exist
  if(!dir.create(path)) dir.create(path, recursive = T)
  
  # create the gene list
  FC <- getGeneListforGSEA_v1(fit = fit)
  
  # calculate the total size for all geneSets
  list_total_genes <- NULL
  for(name in list_dbs){
    
    # count the total number of genes
    dt_total <- data.frame("pathways" = names(get(name)), 
                           "total" = unlist(lapply(get(name), length)))
    
    # write the name
    list_total_genes <- c(list_total_genes, list(dt_total))
    
  }
  names(list_total_genes) = list_dbs
  
  # analyze in a loop
  list_fGSEA_results <- NULL
  for(db in list_dbs){
    
    # write the message
    print(paste0(date(), "; GSEA for ", db, " in progress..."))
    
    # run the fGSEA
    fGSEA_Res <- fgsea(get(db), FC)
    print("GSEA")
    # select the significant GSEA
    fGSEA_Res <- as_tibble(fGSEA_Res)
    fGSEA_Res = dplyr::arrange(fGSEA_Res, pval) %>% filter(padj <= 0.05)
    
    # merge with the list
    tmp_total <- list_total_genes[[db]]
    fGSEA_Res <- merge(x = fGSEA_Res, 
                       y = tmp_total, 
                       by.x = "pathway", 
                       by.y = "pathways")
    
    if(nrow(fGSEA_Res) > 0){
      
      # save the corresponding gseaplot
      saveFigures(fileName = paste0("GSEA_MSIG-", db, "_dotplot"), 
                  ggplot = dotplot_GSEAMsig_v1(dt = fGSEA_Res, title = new_title), 
                  dirPlot = path)
      
      # sort the table according to the adjusted pvalue
      fGSEA_Res = fGSEA_Res[order(fGSEA_Res$padj), ]
    }
    
    
    # save in the list
    list_fGSEA_results = c(list_fGSEA_results, list(as.data.frame(fGSEA_Res)))
    
    # write the message
    print(paste0(date(), "; GSEA for ", db, " done."))
    
    
  }
  
  # rename the element in the list to provided this name in each sheet within the excel file
  names(list_fGSEA_results) = list_dbs
  
  
  
  # save in excel file
  write_xlsx(list_fGSEA_results, path = file.path(path, filename))
}

# function to create the dotplot from fGSEA result based on code from enrichplot::dotplot
# dt, dataframe object, datafrome coming from the fgsea function after addition of total column
# return the ggplot object named dotplot containing the figure
dotplot_GSEAMsig_v1 <- function(dt, title){
  
  # conveert to tibble object
  dt <- as_tibble(dt)
  
  # calculate the Generatio
  dt$GeneRatio <- dt$size / dt$total
  
  # reordder the data
  if(nrow(dt) < 11){
    dt <- arrange(dt, padj) %>% arrange(desc(GeneRatio))
  } else {
    dt <- arrange(dt, padj) %>% slice(1:10) %>% arrange(desc(GeneRatio))
  }
  
  # reorder the pathways
  idx <- order(dt$GeneRatio, decreasing = T)
  dt$pathway <- factor(dt$pathway, levels = rev(unique(dt$pathway[idx])))
  
  # create hte figure
  dotplot <- ggplot(dt, aes(x = GeneRatio, y = pathway, color = padj, size = size)) + 
    geom_point() +
    scale_color_continuous(low="red", high="blue",
                           guide=guide_colorbar(reverse=TRUE)) +
    ylab(NULL) +
    scale_size(range=c(3, 8)) +
    guides(size  = guide_legend(order = 1),
           color = guide_colorbar(order = 2)) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.8, size = 30),
          axis.title = element_text(size=16),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank()) +
    ggtitle(title) + scale_y_discrete(labels=function(x) substr(x, 1,50))
  
  
  # return the dotplot
  return(dotplot)
  
}


# function to perform a GSEA based on GO database
###### function to perform GSEA based on fit object (provided by EdgeR), saved the result in excel files
# fit, DGELRT object, contains DEA results provided by EdgeR object (must contains entrezID names)
# GO_pathway, vector of character values, must contain of subontology to observe (by default BP, MF and CC)
# filename, character value, names of the excel file
# path, character value, name of the directory which mut contain the excel file 
# OrgDb, OrgDB object, by default org.Mm.eg.db
# simplify, boolean value, use the simplify function provided by clusterProfiler (TRUE by default)
#####
GSEA_GO_v1 <- function(fit, GO_pathway = c("BP", "MF", "CC"), filename, 
                       path = getwd(), OrgDb = org.Mm.eg.db, simplify = T, ...){
  
  # check if the output directory exist
  if(!dir.create(path)) dir.create(path, recursive = T)
  
  # create the gene list
  FC <- getGeneListforGSEA_v1(fit = fit)
  
  # analyze in a loop
  list_fGSEA_results <- NULL
  for(go in GO_pathway){
    
    print(paste0(date(), "; GSEA for the GO-", go, " subontology in progress..."))
    
    # run the fGSEA
    fGSEA_Res <- gseGO(FC, OrgDb = OrgDb, ont = go, ...)
    
    
    if(!is.null(fGSEA_Res)){
      # simplify the result
      if(simplify) fGSEA_Res = clusterProfiler::simplify(fGSEA_Res)
      
      # save the result in one plot
      if(!any(dim(fGSEA_Res) == 0)){
        pdf(file = file.path(path, paste0("GSEA_GO-", go, "_dotplot.pdf")))
        print(dotplot(fGSEA_Res, showCategory=10) + ggtitle(paste0("dotplot for GO-", go, " term")) + 
                theme(title = element_text(size = 20), panel.grid.minor = element_blank(), panel.grid.major = element_blank()) + 
                scale_y_discrete(labels=function(x) str_wrap(x, width=40)))
        dev.off()
        
      }
      
      # select the significant GSEA
      fGSEA_Res <- as_tibble(fGSEA_Res)
      
      
    }
    
    # save in the list
    list_fGSEA_results = c(list_fGSEA_results, list(as.data.frame(fGSEA_Res)))
    
    print(paste0(date(), "; GSEA for the GO-", go, " subontology done."))
    
    
  }
  
  # rename the element in the list to prived this name in each sheet within the excel file
  names(list_fGSEA_results) = GO_pathway
  
  
  # save in excel file
  write_xlsx(list_fGSEA_results, path = file.path(path, filename))
}




# function to perform a GSEA based on KEGG database
###### function to perform GSEA based on fit object (provided by EdgeR), saved the result in excel files
# fit, DGELRT object, contains DEA results provided by EdgeR object (must contains entrezID names)
# filename, character value, names of the excel file
# path, character value, name of the directory which mut contain the excel file 
# OrgDb, OrgDB object, by default org.Mm.eg.db
# organism, character value, indicate the organism (by default mmu)
# simplify, boolean value, use the simplify function provided by clusterProfiler (TRUE by default)
#####
GSEA_KEGG_v1 <- function(fit, filename, path = getwd(), OrgDb = org.Mm.eg.db, organism = 'mmu', simplify = T, ...){
  
  # check if the output directory exist
  if(!dir.create(path)) dir.create(path, recursive = T)
  
  # provide message
  print(paste0(date(), "; GSEA for the KEGG in progress..."))
  
  # create the gene list
  FC <- getGeneListforGSEA_v1(fit = fit)
  
  # run the fGSEA
  fGSEA_Res <- gseKEGG(FC, organism = organism, ...)
  
  if(!is.null(fGSEA_Res)){
    
    # simplify the result
    if(simplify) fGSEA_Res = setReadable(fGSEA_Res, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    
    # save the result in one plot
    if(!any(dim(fGSEA_Res) == 0)){
      pdf(file = file.path(path, paste0("GSEA_KEGG_dotplot.pdf")))
      print(dotplot(fGSEA_Res, showCategory=10) + ggtitle(paste0("dotplot for KEGG term")) + 
              theme(title = element_text(size = 20), panel.grid.minor = element_blank(), panel.grid.major = element_blank()) + scale_y_discrete(labels=function(x) str_wrap(x, width=40)))
      dev.off()
      
    }
    
    # select the significant GSEA
    fGSEA_Res <- as_tibble(fGSEA_Res)
    
    print(paste0(date(), "; GSEA for the KEGG done."))
    
    # save in excel file
    write_xlsx(fGSEA_Res, path = file.path(path, filename))
  }
  
}


# create the output directory
dir_GSEA_paper <- create_dir(path = "Output/DEA/GSEA2/Pds5avsRenilla_Federica_paper")

# set the name for the pathway analyses
name <- "Pds5avsRenilla"

# perform the GO analysis
GSEA_GO_v1(fit = fits_sorted$Pds5avsRenilla, path = dir_GSEA_paper, filename = paste0(name, "GSEA_GO.xlsx"))

# perform the KEGG analysis
GSEA_KEGG_v1(fit = fits_sorted$Pds5avsRenilla, path = dir_GSEA_paper, filename = paste0(name, "GSEA_KEGG.xlsx"))

# perform the Msig analysis
GSEA_hallmark_v1(fit = fits_sorted$Pds5avsRenilla, path = dir_GSEA_paper, 
                 filename =  paste0(name, "GSEA_Msig.xlsx"), list_dbs = list_dbs, name)






# create the volcanoplots
for(name in names(fits_sorted)){ # to update here 
  
  # prepare the dge_samples_name object
  dge_samples_name = fits_Athimed_allPhase_finalAnnot[[name]]
  
  # prepare the output directory
  tmp_dir <- create_dir(file.path(dir_GSEA_v1, "GSEA_v1", name))
  
  if(!is.null(dge_samples_name)){
    if(nrow(dge_samples_name) > 0){
      
      # perform the GO analysis
      GSEA_GO_v1(fit = dge_samples_name, path = tmp_dir, filename = paste0(name, "GSEA_GO.xlsx"))
      
      # perform the KEGG analysis
      GSEA_KEGG_v1(fit = dge_samples_name, path = tmp_dir, filename = paste0(name, "GSEA_KEGG.xlsx"))
      
      # perform the Msig analysis
      GSEA_hallmark_v1(fit = dge_samples_name, path = tmp_dir, 
                       filename =  paste0(name, "GSEA_Msig.xlsx"), list_dbs = list_dbs, name)
      
      
    }
  } 
  print(paste0(date(), ": end GSEA for ", name))
  
}



## create the dotplot based on GSEA results  ----------------------------------------

# load the result
Msig_H_GSEA <- read_xlsx(path = "Output/DEA/GSEA2/Pds5avsRenilla_Federica_paper/Pds5avsRenillaGSEA_Msig.xlsx", sheet = 1)


# redo the dotplot
fits_sorted <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")

# perform the Msig analysis
GSEA_hallmark_v1(fit = fits_sorted$Pds5avsRenilla, path = dir_GSEA_paper, 
                 filename =  paste0(name, "GSEA_Msig.xlsx"), list_dbs = list_dbs, name)

FC <- getGeneListforGSEA(fit = fits_sorted$Pds5avsRenilla)  

# calculate the total size for all geneSets
list_total_genes <- NULL
for(name in list_dbs){
  
  # count the total number of genes
  dt_total <- data.frame("pathways" = names(get(name)), 
                         "total" = unlist(lapply(get(name), length)))
  
  # write the name
  list_total_genes <- c(list_total_genes, list(dt_total))
  
}
names(list_total_genes) = list_dbs

# select the db
db = "Mm.H"


# run the fGSEA
fGSEA_Res <- fgsea(get(db), FC)

# select the significant GSEA
fGSEA_Res <- as_tibble(fGSEA_Res)
fGSEA_Res = dplyr::arrange(fGSEA_Res, pval) %>% filter(padj <= 0.05)

# merge with the list
tmp_total <- list_total_genes[[db]]
fGSEA_Res <- merge(x = fGSEA_Res, 
                   y = tmp_total, 
                   by.x = "pathway", 
                   by.y = "pathways")


# create the custom dotplot function for the Federica's paper
# function to create the dotplot from fGSEA result based on code from enrichplot::dotplot
# dt, dataframe object, datafrome coming from the fgsea function after addition of total column
# return the ggplot object named dotplot containing the figure
dotplot_GSEAMsig_custom <- function(dt){
  
  # conveert to tibble object
  dt <- as_tibble(dt)
  
  # calculate the Generatio
  dt$GeneRatio <- dt$size / dt$total
  
  # reordder the data
  if(nrow(dt) < 11){
    dt <- arrange(dt, padj) %>% arrange(desc(GeneRatio))
  } else {
    dt <- arrange(dt, padj) %>% slice(1:10) %>% arrange(desc(GeneRatio))
  }
  
  # reorder the pathways
  idx <- order(dt$GeneRatio, decreasing = T)
  dt$pathway <- factor(dt$pathway, levels = rev(unique(dt$pathway[idx])))
  
  # create hte figure
  dotplot <- ggplot(dt, aes(x = GeneRatio, y = pathway, color = padj, size = size)) + 
    geom_point() +
    #scale_color_continuous(low="red", high="blue",
     #                      guide=guide_colorbar(reverse=TRUE)) +
    scale_color_viridis(option = "D", direction = -1)+
    ylab(NULL) +
    scale_size(range=c(3, 8)) +
    guides(size  = guide_legend(order = 1),
           color = guide_colorbar(order = 2)) +
    theme_bw()
  
  # return the dotplot
  return(dotplot)
  
}

# create the dotplot
custom_dotplot <- dotplot_GSEAMsig_custom(dt = fGSEA_Res)
custom_dotplot

# save the figure
saveFigures(fileName = "GSEA_MSIG-H_dotplot_paper", ggplot = custom_dotplot,
            dirPlot = "Output/DEA/GSEA2/Pds5avsRenilla_Federica_paper/")

# save the result in excel file
write_xlsx(fGSEA_Res, path = "Output/DEA/GSEA2/Pds5avsRenilla_Federica_paper/GSEA_MSIG-H_paper.xlsx")



m_df <- msigdbr(species = "Mus musculus", db_species = "MM")

H_t2g <- m_df |>
  dplyr::filter(gs_collection == "MH") |>
  dplyr::select(gs_name, ncbi_gene)
head(H_t2g)

em <- GSEA(FC, TERM2GENE = H_t2g)

dotplot(em, showCategory = 10)


# save the corresponding gseaplot
saveFigures(fileName = paste0("GSEA_MSIG-", db, "_dotplot"), 
            ggplot = dotplot_GSEAMsig(dt = fGSEA_Res), 
            dirPlot = path, A4 = T)



# perform calculation
table_DEG <- topTags(fits_sorted$Pds5avsRenilla, n = nrow(fits_sorted$Pds5avsRenilla), p.value = 0.05)
table_DEG <- as.data.frame(table_DEG)
table_DEG_count <- table_DEG %>% dplyr::filter(abs(logFC) > 0.5)
