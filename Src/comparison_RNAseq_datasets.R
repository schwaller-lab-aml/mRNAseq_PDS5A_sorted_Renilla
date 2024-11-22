###### command line to compare the list of DEGs between sorted and unsorted RNAseq datasets
# done by Jonathan Seguin, DBM, UKBB
# Thu Nov 14 14:43:14 2024
# 
######

# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(edgeR)
library(tidyverse)

## load the functions -----------------------------------------
source("Src/DE_functions.R")

## load the R objects -----------------------------------------

# load the sorted RNAseq dataset
fits_sorted <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")

# load the unsorted RNAseq dataset
fits_unsorted <- readRDS(file = "/Users/Jonathan/Documents/Jurg_team/Federica/mRNAseq_Pds5a_Renilla_2023/mRNAseq_PDS5a_experiment/Output/DEA/Result_removedSamples/Rds/edgeR_fits_results_DEA.rds")


# perform the comparison between sorted and unsorted datasets -----------------------------------------

# get the deg tables
table_DEG_sorted <- as.data.frame(topTags(fits_sorted$Pds5avsRenilla, 
                                          n = nrow(fits_sorted$Pds5avsRenilla)))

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

# get the data set information 
rowData(fits_sorted$Pds5avsRenilla)
View(table_DEG_sorted)
table_DEG_sorted <- as.data.frame(topTags(fits_sorted$Pds5avsRenilla, 
                                          n = nrow(fits_sorted$Pds5avsRenilla), 
                                          sort.by = NULL))

# create the dataframe
dt_sortRNAseq <- data.frame("MeanExprCtrl" = rowMeans(fits_sorted$Pds5avsRenilla$fitted.values[, grep(pattern = "Renilla", colnames(fits_sorted$Pds5avsRenilla$fitted.values))]),
                            "log2FC" =  fits_sorted$Pds5avsRenilla$table$logFC,
                            "FDR" = table_DEG_sorted$FDR,
                            "Genes" = fits_sorted$Pds5avsRenilla$genes$SYMBOL)

# add colors
dt_sortRNAseq$colors <- ifelse(dt_sortRNAseq$FDR <= 0.05, "blue", "black") 
dt_sortRNAseq$colors[(dt_sortRNAseq$colors == "blue") & (dt_sortRNAseq$log2FC < 0)] <- "red"
dt_sortRNAseq$colors[(dt_sortRNAseq$colors == "blue") & (dt_sortRNAseq$log2FC > 0)] <- "darkgreen"

# sort the FC according to the FDR (x-axis)
#dt_sortRNAseq <- dt_sortRNAseq %>% arrange(desc(-log10(FDR)))
dt_sortRNAseq <- dt_sortRNAseq %>% arrange(log10(MeanExprCtrl))

# calculate the average expression for the control (y-axis) (tpm?/cpm?, fitted values ?)

# dot the plot
ggplot(data = dt_sortRNAseq, aes(x=abs(log2FC), y = log10(MeanExprCtrl), color = colors)) + 
  geom_point(color = dt_sortRNAseq$colors) + theme_bw()
 