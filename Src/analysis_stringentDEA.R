###### command line to perform the analysis of stringent DEG
# done by Jonathan Seguin, DBM, UKBB
# Tue Jul 29 11:26:59 2025
# use of EdgeR for the DEA analysis: https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/intro.html
#
# important, use the second version of the DEA


# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(edgeR)
library(tidyverse)
library(clusterProfiler)
library(readxl)
library(openxlsx)
library(ggVennDiagram)
library(writexl)
library("msigdbr")




## load the object -----------------------------------------

# load the fits
fits <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")

# get the list of DEG, based on Cut&Run data, Menghan's email of the 29th on July 2025
my.up.meis1=c("Dpep2","Ccl3","Rgs18","Hcar2","Neat1","Cd200r1","Fgd4","Morrbid","Hbp1","Abtb1")
my.dw.meis1=c("Myc","Mtfp1","Ruvbl2","Ifrd2","Tfap4","Impdh2","Mir5121","Eef1g","Nsun2","Pgk1","Npm1","Hspd1","Rpl3")

my.up.hoxa9=c("Egr2","Eya3","Csf1","Tsmbx4","Plaur","Cyp11a1 ","Lsr","Sgk1","Lnpp1","Alox5","Dach1","Stfa1","Cd200r1","Itgam","Plekho2","Spi1","Nfam1","Syne1","Csf1r","Ccpg1","Pi16","Cd63","Lrrk2","Fnbp1l","Itgb2")
my.dw.hoxa9=c("Flt3","Rasa4","Bcat1","Epha2","Dars2","Tmem107","Srd5a1","Myc","Mif","Mthfd1l","Abhd14a","Heg1","Ruvbl2","Nr1d2","Nr1d1","Ccl9","Myb","Rnf220")


# initialize the mart object
mart <- biomaRt::useMart(biomart = "ENSEMBL_MART_ENSEMBL",
                         dataset = "mmusculus_gene_ensembl")

# get the Slany lists
# load the RNAseq results
hoxa9_activated <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl4.xlsx", 
                              sheet = "Hoxa9_activated")
hoxa9_activated_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(hoxa9_activated$gene_short_name)])
hoxa9_repressed <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl4.xlsx", 
                              sheet = "Hoxa9_repressed")
hoxa9_repressed_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(hoxa9_repressed$gene_short_name)])



# load the RNAseq results for Meis1 from Slany's paper
Meis1_induced <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                            sheet = "Meis_induced")
Meis1_induced_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(unique(Meis1_induced$...5))])
Meis1_repressed <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                              sheet = "Meis_repressed")
Meis1_repressed_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(unique(Meis1_repressed$...5))])


# create the output directory for the result
out_data <- create_dir(path = "Output/DEA/Pds5avsRenilla/Stringent_Analysis")


## load the functions -----------------------------------------
source("Src/DE_functions.R")



# create the volcanoplots -----------------------------------------

# update the volcanoplot
volc <- getVolcanoplot(fits$Pds5avsRenilla, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla")
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2", ggplot = volc, dirPlot = "Output/DEA/Plot/")


volc <- getVolcanoplot_paper(fits$Pds5avsRenilla, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla", FC = 0.5)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_FDR0.05_FC0.5", ggplot = volc, dirPlot = "Output/DEA/Plot/")

volc <- getVolcanoplot_paper(fits$Pds5avsRenilla, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla", FC = 1)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_FDR0.05_FC1", ggplot = volc, dirPlot = "Output/DEA/Plot/")



volc <- getVolcanoplot_paper(fits$Pds5avsRenilla, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla", FC = 0.5, FDR = 0.01)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_FDR0.01_FC0.5", ggplot = volc, dirPlot = "Output/DEA/Plot/")


volc <- getVolcanoplot_paper(fits$Pds5avsRenilla, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla", FDR = 0.01)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_FDR0.01", ggplot = volc, dirPlot = "Output/DEA/Plot/")



# extract the DEGs -----------------------------------------

# extract the DEGs
table_DEG <- as.data.frame(topTags(fits$Pds5avsRenilla, n = nrow(fits$Pds5avsRenilla)))

# update the list
list_table_DEGs <- list("FDR <= 5%" = table_DEG[table_DEG$FDR <= 0.05, ],
                        "FDR <= 5%, logFC > 0.5" = table_DEG[(table_DEG$FDR <= 0.05) & (abs(table_DEG$logFC) > 0.5), ],
                        "FDR <= 5%, logFC > 1" = table_DEG[(table_DEG$FDR <= 0.05) & (abs(table_DEG$logFC) > 1), ],
                        "FDR <= 1%" = table_DEG[table_DEG$FDR <= 0.01, ], 
                        "FDR <= 1%, logFC > 0.5" = table_DEG[(table_DEG$FDR <= 0.01) & (abs(table_DEG$logFC) > 0.5), ])


# check the selection of Federica and Zika -----------------------------------------

# create the dataframe to save the DEGs
dt_list_Fede_Zika <- data.frame("Genes" = c(my.up.meis1, my.dw.meis1, my.up.hoxa9, my.dw.hoxa9),
                                "Cut&Run data" = c(rep("Up_Meis1", length(my.up.meis1)), rep("Down_Meis1", length(my.dw.meis1)), rep("Up_Hoxa9", length(my.up.hoxa9)), rep("Down_Hoxa9", length(my.dw.hoxa9))))

# indicates if they are DEGs
dt_list_Fede_Zika$FDR_0.05 =  dt_list_Fede_Zika$Genes %in% list_table_DEGs$`FDR <= 5%`$SYMBOL
dt_list_Fede_Zika$FDR_0.05_FC_0.5 =  dt_list_Fede_Zika$Genes %in% list_table_DEGs$`FDR <= 5%, logFC > 0.5`$SYMBOL
dt_list_Fede_Zika$FDR_0.05_FC_1 =  dt_list_Fede_Zika$Genes %in% list_table_DEGs$`FDR <= 5%, logFC > 1`$SYMBOL
dt_list_Fede_Zika$FDR_0.01 =  dt_list_Fede_Zika$Genes %in% list_table_DEGs$`FDR <= 1%`$SYMBOL
dt_list_Fede_Zika$FDR_0.01_FC_0.5 =  dt_list_Fede_Zika$Genes %in% list_table_DEGs$`FDR <= 1%, logFC > 0.5`$SYMBOL

# add Slany information
dt_list_Fede_Zika$Slany_Meis1_induced = toupper(dt_list_Fede_Zika$Genes) %in% toupper(unique(Meis1_induced$...5))
dt_list_Fede_Zika$Slany_Meis1_repressed = toupper(dt_list_Fede_Zika$Genes) %in% toupper(unique(Meis1_repressed$...5))
dt_list_Fede_Zika$Slany_Hoxa9_activated = toupper(dt_list_Fede_Zika$Genes) %in% toupper(unique(hoxa9_activated$gene_short_name))
dt_list_Fede_Zika$Slany_Hoxa9_repressed = toupper(dt_list_Fede_Zika$Genes) %in% toupper(unique(hoxa9_repressed$gene_short_name))

# add merge Hoxa9 and Meis1 information
dt_list_Fede_Zika$Slany_Meis1_DEG = dt_list_Fede_Zika$Slany_Meis1_induced | dt_list_Fede_Zika$Slany_Meis1_repressed
dt_list_Fede_Zika$Slany_Hoxa9_DEG = dt_list_Fede_Zika$Slany_Hoxa9_activated | dt_list_Fede_Zika$Slany_Hoxa9_repressed

# export the table in excel file
## create and write workbook
wb <- openxlsx::createWorkbook()

## create style
trueStyle <- createStyle(fontColour = "green4", bgFill = "#B3E2CD")

## create the sheet for the Up-Up DEGs
sheet = "all genes"
addWorksheet(wb, sheet)

# create style, in this case bold header
header_st <- createStyle(textDecoration = "Bold")

# write the data in the excel file
writeData(wb, sheet = sheet, x = dt_list_Fede_Zika, headerStyle = header_st)

# add format
conditionalFormatting(wb, 
                      sheet = sheet, 
                      cols = 2:(ncol(dt_list_Fede_Zika)),
                      rows = 2:(nrow(dt_list_Fede_Zika)+1),
                      type = "contains",
                      rule = "TRUE", 
                      style = trueStyle)

# save in the excel file
openxlsx::saveWorkbook(wb, file = file.path(out_data, "dt_list_Fede_Zika_SlanyComparison.xlsx"), overwrite = T)




# perform the pathway analysis with ORA -----------------------------------------

# create the output directory to save the pathways results
out_dir_ORA_stringent <- create_dir(path = "Output/DEA/ORA/Pds5avsRenilla/Stringent")

# do the enrichment pathways
EnrichmentTerm_Analysis(common = list_table_DEGs$`FDR <= 5%`$GENEID, 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = list_table_DEGs$`FDR <= 5%, logFC > 0.5`$GENEID, 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = list_table_DEGs$`FDR <= 5%, logFC > 1`$GENEID, 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_1")), 
                        mart = mart)


EnrichmentTerm_Analysis(common = list_table_DEGs$`FDR <= 1%`$GENEID, 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.01")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = list_table_DEGs$`FDR <= 1%, logFC > 0.5`$GENEID, 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.01_FC_0.5")), 
                        mart = mart)


## perform the analysis according to Up or Down DEGs -----------------------------------------

### Do with up-DEGS -----------------------------------------

# do the enrichment pathways
EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC > 0), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05/Up")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC > 0.5), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Up")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC > 1), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_1/Up")), 
                        mart = mart)


EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.01) & (table_DEG$logFC > 0), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.01/Up")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.01) & (table_DEG$logFC > 0.5), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.01_FC_0.5/Up")), 
                        mart = mart)


# create a barplot figure
# perform ORA with enrichGO
ORA_up_BP_FC0.5_FDR5 <- enrichGO(table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC >= 0.5), "ENTREZID"], 
                                   OrgDb = org.Mm.eg.db, ont = "BP", readable = T)
ORA_up_BP_FDR1 <- enrichGO(table_DEG[(table_DEG$FDR <= 0.01) & (table_DEG$logFC > 0), "ENTREZID"], 
                             OrgDb = org.Mm.eg.db, ont = "BP", readable = T)
ORA_up_BP_FDR5 <- enrichGO(table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC > 0), "ENTREZID"], 
                           OrgDb = org.Mm.eg.db, ont = "BP", readable = T)

# create the palette
up_pal <- colorRampPalette(colors = c("bisque", "brown4"))(n=100)

# create the barplot
barplot_paper <- barplot(ORA_up_BP_FC0.5_FDR5, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(up_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway\nUp DEG (FDR < 0.05 & logFC > 0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_up_top_pathways", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Up"), A4 = T)

# select top 10 pathway
ORA_up_BP_FC0.5_FDR5_top <- ORA_up_BP_FC0.5_FDR5@result[1:10,]
barplot_paper <- ggplot(ORA_up_BP_FC0.5_FDR5_top) + theme_classic() +
  geom_col(position = "dodge") +
  aes(y = reorder(Description, FoldEnrichment), x = FoldEnrichment, fill = p.adjust) + 
  scale_fill_gradientn(colors = rev(up_pal)) +
  ylab("Pathways") + xlab("Fold Enrichment") + ggtitle("top enrichment pathway\nUp DEG (FDR < 0.05 & logFC > 0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))


saveFigures(fileName = "barplot_up_top_pathways_v2", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Up"), A4 = T)


#barplot_paper <- barplot(ORA_up_BP_FC0.5_FDR5, showCategory = 10) + theme_classic()

barplot_paper


# write the table in the excel file
write_xlsx(as.data.frame(ORA_up_BP_FC0.5_FDR5), path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Up/ORA_up_BP_FC0.5_FDR5.xlsx"))


# create the barplot
barplot_paper <- barplot(ORA_up_BP_FDR1, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(up_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway; Up DEG (FDR < 0.01)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_up_top_pathways", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.01/Up"), A4 = T)

# create the barplot
barplot_paper <- barplot(ORA_up_BP_FDR5, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(up_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway; Up DEG (FDR < 0.05)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_up_top_pathways", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05/Up"), A4 = T)



### Do with down-DEGS -----------------------------------------

# do the enrichment pathways
EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC < 0), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05/Down")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC < -0.5), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC < -1), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_1/Down")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.01) & (table_DEG$logFC < 0), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.01/Down")), 
                        mart = mart)

EnrichmentTerm_Analysis(common = table_DEG[(table_DEG$FDR <= 0.01) & (table_DEG$logFC < -0.5), "GENEID"], 
                        outputDir = create_dir(path = file.path(out_dir_ORA_stringent, "FDR_0.01_FC_0.5/Down")), 
                        mart = mart)


# create a barplot figure
# perform ORA with enrichGO
ORA_down_BP_FC0.5_FDR5 <- enrichGO(table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC <= -0.5), "ENTREZID"], 
                                   OrgDb = org.Mm.eg.db, ont = "BP", readable = T)
ORA_down_BP_FDR1 <- enrichGO(table_DEG[(table_DEG$FDR <= 0.01) & (table_DEG$logFC < 0), "ENTREZID"], 
                                   OrgDb = org.Mm.eg.db, ont = "BP", readable = T)
ORA_down_BP_FDR5 <- enrichGO(table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC < 0), "ENTREZID"], 
                             OrgDb = org.Mm.eg.db, ont = "BP", readable = T)


# select the list gene for the database
OrgDb = org.Mm.eg.db
species = "Mus musculus"
organism  = "mmu"

m_t2g <- msigdbr(species = "Mus musculus", category = "H") %>% dplyr::select(gs_name, entrez_gene)

ORA_down_hallmark_FC0.5_FDR5 <- enricher(na.omit(table_DEG[(table_DEG$FDR <= 0.05) & (table_DEG$logFC < -0.5), "ENTREZID"]),
                                         TERM2GENE = m_t2g)


# select the hallmark pathways
pathways_sel_hallmark <- c("HALLMARK_G2M_CHECKPOINT", "HALLMARK_MTORC1_SIGNALING",
                           "HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2",
                           "HALLMARK_E2F_TARGETS")


# selection of hallmark pathways
#hallmark_path <- c("HALLMARK_G2M_CHECKPOINT", "HALLMARK_MTORC1_SIGNALING", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2",  )
ORA_down_hallmark_FC0.5_FDR5_sel = ORA_down_hallmark_FC0.5_FDR5
ORA_down_hallmark_FC0.5_FDR5_sel@result = ORA_down_hallmark_FC0.5_FDR5@result[ORA_down_hallmark_FC0.5_FDR5@result$ID %in% pathways_sel_hallmark,]




# create the palette
down_pal <- colorRampPalette(colors = c("paleturquoise3", "dodgerblue4"))(n=100)


barplot_paper_hallmark <- barplot(ORA_down_hallmark_FC0.5_FDR5, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("Hallmark pathway\nDown DEG (FDR < 0.05 & logFC < -0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_down_hallmark_pathways_paper", ggplot = barplot_paper_hallmark, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down"), A4 = T)


barplot_paper_hallmark <- barplot(ORA_down_hallmark_FC0.5_FDR5_sel, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("Hallmark pathway\nDown DEG (FDR < 0.05 & logFC < -0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_down_hallmark_pathways_paper_selected", ggplot = barplot_paper_hallmark, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down"), A4 = T)


# select the pathways
pathways_sel <- c("GO:0007059", "GO:0000280", "GO:1901987", "GO:0098813",
                  "GO:0010948", "GO:0006520", "GO:0006260", "GO:0000819",
                  "GO:0000075", "GO:0022613")


pathways_2nde_sel <- c("GO:0044772", "GO:0044839", "GO:0022613", "GO:0044843", 
                       "GO:0010948", "GO:0045787")

# select the pathways
ORA_down_BP_FC0.5_FDR5_sel <- ORA_down_BP_FC0.5_FDR5
ORA_down_BP_FC0.5_FDR5_sel@result = ORA_down_BP_FC0.5_FDR5@result[ORA_down_BP_FC0.5_FDR5@result$ID %in% pathways_sel,]

ORA_down_BP_FC0.5_FDR5_2sel <- ORA_down_BP_FC0.5_FDR5
ORA_down_BP_FC0.5_FDR5_2sel@result = ORA_down_BP_FC0.5_FDR5@result[ORA_down_BP_FC0.5_FDR5@result$ID %in% pathways_2nde_sel,]

# create the barplot
barplot_paper <- barplot(ORA_down_BP_FC0.5_FDR5, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway\nDown DEG (FDR < 0.05 & logFC < -0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_down_top_pathways", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down"), A4 = T)


# select only the top 10
ORA_down_BP_FC0.5_FDR5_top10 <- ORA_down_BP_FC0.5_FDR5[1:10,]

barplot_paper <- ggplot(ORA_down_BP_FC0.5_FDR5_top10) + theme_classic() +
  geom_col(position = "dodge") +
  aes(y = reorder(Description, FoldEnrichment), x = FoldEnrichment, fill = p.adjust) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("Fold Enrichment") + ggtitle("top enrichment pathway\nDown DEG (FDR < 0.05 & logFC > 0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))


saveFigures(fileName = "barplot_dowm_top_pathways_v2", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down"), A4 = T)




# write the table in the excel file
write_xlsx(as.data.frame(ORA_down_BP_FC0.5_FDR5), path = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down/ORA_down_BP_FC0.5_FDR5.xlsx"))

# create the barplot
barplot_paper <- barplot(ORA_down_BP_FC0.5_FDR5_sel, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway\nDown DEG (FDR < 0.05 & logFC < -0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_down_top_pathways_paper", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down"), A4 = T)

# create the barplot
barplot_paper <- barplot(ORA_down_BP_FC0.5_FDR5_2sel, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("GO-BP pathway\nDown DEG (FDR < 0.05 & logFC < -0.5)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_down_GO-BP_pathways_paper_v2", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05_FC_0.5/Down"), A4 = T)






# create the barplot
barplot_paper <- barplot(ORA_down_BP_FDR1, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway; Down DEG (FDR < 0.01)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_down_top_pathways", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.01/Down"), A4 = T)

# create the barplot
barplot_paper <- barplot(ORA_down_BP_FDR5, showCategory = 10) + theme_classic() +
  aes(y = reorder(Description, Count)) + 
  scale_fill_gradientn(colors = rev(down_pal)) +
  ylab("Pathways") + xlab("# genes") + ggtitle("top enrichment pathway; Down DEG (FDR < 0.05)") +
  theme(plot.title = element_text(hjust = 0.2, size = 22),
        axis.title = element_text(size =  18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
saveFigures(fileName = "barplot_down_top_pathways", ggplot = barplot_paper, 
            dirPlot = file.path(out_dir_ORA_stringent, "FDR_0.05/Down"), A4 = T)











# perform the ORA based on custom Meis1 and Hoxa9  Slany's lists -----------------------------------------

# test for the pathway dataframe creation
table <- read_xlsx(path = "Doc/Cell_marker_Human.xlsx")
# source: https://yulab-smu.top/biomedical-knowledge-mining-book/universal-api.html
cells <- table %>%
  dplyr::select(cell_name, GeneID) %>%
  dplyr::mutate(geneID = strsplit(GeneID, ', ')) %>%
  tidyr::unnest(cols = c(geneID))


# create the data frame for the ORA
dt_Slany_pathway <- data.frame("term" = c(rep("Meis1_induced", length(Meis1_induced_ensID)), rep("Meis1_repressed", length(Meis1_repressed_ensID)),
                                            rep("Hoxa9_activated", length(hoxa9_activated_ensID)), rep("Hoxa9_repressed", length(hoxa9_repressed_ensID))),
                               "gene" = c(Meis1_induced_ensID, Meis1_repressed_ensID, hoxa9_activated_ensID,  hoxa9_repressed_ensID))

# initialize list to save the ORA results
list_ORA_Slany <- NULL
vect_name <- NULL

# create a loop for the FDR
for(FDR_cutoff in c(0.05, 0.01)){
  
  # select the DEG according to the FDR
  DEG_table_tmp <- table_DEG %>% dplyr::filter(FDR <= FDR_cutoff)
  
  for(FC_cutoff in c(0, 0.5)){
    
    # extract the table based on FC for up
    DEG_up <- DEG_table_tmp %>% dplyr::filter(logFC > FC_cutoff) %>% dplyr::select(GENEID)
    
    # save the result in the list
    list_ORA_Slany <- c(list_ORA_Slany, list(enricher(gene = DEG_up$GENEID, TERM2GENE = dt_Slany_pathway, universe = table_DEG$GENEID)))
    
    # extract the table based on FC for down
    DEG_down <- DEG_table_tmp %>% dplyr::filter(logFC <  -FC_cutoff) %>% dplyr::select(GENEID)
   
    # save the result in the list
    list_ORA_Slany <- c(list_ORA_Slany, list(enricher(gene = DEG_down$GENEID, TERM2GENE = dt_Slany_pathway, universe = table_DEG$GENEID)))
    
    # update the list name
    vect_name = c(vect_name, paste0(paste0("FDR:", FDR_cutoff, ", logFC:", FC_cutoff, ", "), c("Up", "Down")))
    
  } # end loop FC
  
  
} # end loop for FDR
# update the list name
names(list_ORA_Slany) = vect_name


# initialize the dataframe for the barplot
dt_barplot_ORA_Slany = NULL

# create the dataframe for the barplots
for(name in vect_name){
  
  # get the result
  res <- list_ORA_Slany[[name]]
  
  # extract the significant pathway
  table_path <- res@result[res@result$p.adjust <= 0.05, ]
  
  # save the result in the dataframe
  dt_barplot_ORA_Slany = rbind(dt_barplot_ORA_Slany, data.frame("comparison" = name, 
                                                                "pathways" = table_path$Description, 
                                                                "p.adjust" = table_path$p.adjust))
  
}

# calculate the Q-score
dt_barplot_ORA_Slany$Q_score = -log10(dt_barplot_ORA_Slany$p.adjust)

# create the barplot for the Meis1 repressed
barplot <- ggplot(data = dt_barplot_ORA_Slany[grep("repressed", dt_barplot_ORA_Slany$pathways),], aes(y = comparison, x = Q_score, fill = p.adjust)) +
  geom_bar(stat = "identity") + theme_bw() + scale_fill_gradient(low = "red", high = "blue") +
  ggtitle(gsub(pattern = "_", replacement = " ",  unique(dt_barplot_ORA_Slany[grep("repressed", dt_barplot_ORA_Slany$pathways), "pathways"]))) +
  theme(axis.title = element_text(colour = "black", size = 16),
        axis.text = element_text(colour = "black", size = 12),
        plot.title = element_text(size = 20, face = "bold")) + 
  xlab("Q-score") + ylab("DEG selection")

# save the plot
saveFigures(fileName = "barplot_MEIS1_repressed_DEG", ggplot = barplot, dirPlot = "Output/DEA/ORA/Pds5avsRenilla/Stringent/")


# create the barplot for the Meis1 induced
barplot <- ggplot(data = dt_barplot_ORA_Slany[grep("induced", dt_barplot_ORA_Slany$pathways),], aes(y = comparison, x = Q_score, fill = p.adjust)) +
  geom_bar(stat = "identity") + theme_bw() + scale_fill_gradient(low = "red", high = "blue") +
  ggtitle(gsub(pattern = "_", replacement = " ",  unique(dt_barplot_ORA_Slany[grep("induced", dt_barplot_ORA_Slany$pathways), "pathways"]))) +
  theme(axis.title = element_text(colour = "black", size = 16),
        axis.text = element_text(colour = "black", size = 12),
        plot.title = element_text(size = 20, face = "bold")) + 
  xlab("Q-score") + ylab("DEG selection")

# save the plot
saveFigures(fileName = "barplot_MEIS1_induced_DEG", ggplot = barplot, dirPlot = "Output/DEA/ORA/Pds5avsRenilla/Stringent/")



# do comparisons between Slany's gene set and DEGs -----------------------------------------

# keep only genes from Slany's list if they have been tested during the analysis

# extract gene expressed during the analysis
Meis1_induced_ensID_common <- intersect(table_DEG$GENEID, mouse_genes$ensembl_gene_id[toupper(mouse_genes$external_gene_name) %in% unique(toupper(Meis1_induced$...5))])
Meis1_repressed_ensID_common <- intersect(table_DEG$GENEID, mouse_genes$ensembl_gene_id[toupper(mouse_genes$external_gene_name) %in% unique(toupper(Meis1_repressed$...5))])
hoxa9_activated_ensID_common <- intersect(table_DEG$GENEID, mouse_genes$ensembl_gene_id[toupper(mouse_genes$external_gene_name) %in% unique(toupper(hoxa9_activated$gene_short_name))])
hoxa9_repressed_ensID_common <- intersect(table_DEG$GENEID, mouse_genes$ensembl_gene_id[toupper(mouse_genes$external_gene_name) %in% unique(toupper(hoxa9_repressed$gene_short_name))])


## control with FDR <= 5% -----------------------------------------


for(FDR in c(0.05, 0.01)){
  
  for(FC in c(0, 0.5)){
    
    # do the Venn diagram for down DEGs and Hoxa9 pathways
    list_DEGs <- list("Down RN2" = table_DEG$GENEID[table_DEG$FDR < FDR & table_DEG$logFC < -FC],
                      "Hoxa9_rep" = hoxa9_repressed_ensID_common,
                      "Hoxa9_act" = hoxa9_activated_ensID_common)
    venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
      theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
    saveFigures(paste0("comparisons_DEGs_RN2_Hoxa9_Down_FDR", FDR, "_FC", FC), ggplot = venn, dirPlot = "Output/DEA/ORA/Pds5avsRenilla/Stringent/")
    
    # do the Venn diagram for up DEGs and Hoxa9 pathways
    list_DEGs <- list("Up RN2" = table_DEG$GENEID[table_DEG$FDR < FDR & table_DEG$logFC > FC],
                      "Hoxa9_rep" = hoxa9_repressed_ensID_common,
                      "Hoxa9_act" = hoxa9_activated_ensID_common)
    venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
      theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
    saveFigures(paste0("comparisons_DEGs_RN2_Hoxa9_Up_FDR", FDR, "_FC", FC), ggplot = venn, dirPlot = "Output/DEA/ORA/Pds5avsRenilla/Stringent/")
    
    # do the Venn diagram for down DEGs and Meis1 pathways
    list_DEGs <- list("Down RN2" = table_DEG$GENEID[table_DEG$FDR < FDR & table_DEG$logFC < -FC],
                      "Meis1_ind" = Meis1_induced_ensID_common,
                      "Meis1_rep" = Meis1_repressed_ensID_common)
    venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
      theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
    saveFigures(paste0("comparisons_DEGs_RN2_Meis1_Down_FDR", FDR, "_FC", FC), ggplot = venn, dirPlot = "Output/DEA/ORA/Pds5avsRenilla/Stringent/")
    
    # do the Venn diagram for up DEGs and Meis1 pathways
    list_DEGs <- list("Down RN2" = table_DEG$GENEID[table_DEG$FDR < FDR & table_DEG$logFC > FC],
                      "Meis1_ind" = Meis1_induced_ensID_common,
                      "Meis1_rep" = Meis1_repressed_ensID_common)
    venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
      theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
    saveFigures(paste0("comparisons_DEGs_RN2_Meis1_Up_FDR", FDR, "_FC", FC), ggplot = venn, dirPlot = "Output/DEA/ORA/Pds5avsRenilla/Stringent/")
    
  } # end loop FC
  
} # end loop FDR


# create the dataframe for the supplemental table -----------------------------------------

# get the DEGs
table_DEG_FC0.5_FDR0.05 <- table_DEG %>% filter(FDR <= 0.05) %>% filter(abs(logFC) > 0.5)

# add the orientation of dysregulation
table_DEG_FC0.5_FDR0.05$dysregulation[table_DEG_FC0.5_FDR0.05$logFC < 0] <- "Down" 
table_DEG_FC0.5_FDR0.05$dysregulation[table_DEG_FC0.5_FDR0.05$logFC > 0] <- "Up" 

# add if the DEG belongs to the Meis1 induced
table_DEG_FC0.5_FDR0.05$Meis1_induced = toupper(table_DEG_FC0.5_FDR0.05$SYMBOL) %in% toupper(Meis1_induced$...5)

# add if the DEG belongs to the Meis1 repressed
table_DEG_FC0.5_FDR0.05$Meis1_repressed = toupper(table_DEG_FC0.5_FDR0.05$SYMBOL) %in% toupper(Meis1_repressed$...5)

# add if the DEG belongs to the Hoxa9 activated
table_DEG_FC0.5_FDR0.05$Hoxa9_activated = toupper(table_DEG_FC0.5_FDR0.05$SYMBOL) %in% toupper(hoxa9_activated$gene_short_name)

# add if the DEG belongs to the Hoxa9 repressed
table_DEG_FC0.5_FDR0.05$Hoxa9_repressed = toupper(table_DEG_FC0.5_FDR0.05$SYMBOL) %in% toupper(hoxa9_repressed$gene_short_name)

# select the DEGs common with Meis1 or Hoxa9
table_DEG_FC0.5_FDR0.05_sel <- table_DEG_FC0.5_FDR0.05[table_DEG_FC0.5_FDR0.05$Meis1_induced | table_DEG_FC0.5_FDR0.05$Meis1_repressed | table_DEG_FC0.5_FDR0.05$Hoxa9_activated | table_DEG_FC0.5_FDR0.05$Hoxa9_repressed, ]

# save the table in the excel file
write_xlsx(list("all DEG" = table_DEG_FC0.5_FDR0.05, "sel DEG" = table_DEG_FC0.5_FDR0.05_sel), path = file.path(out_data, "table_DEG_Slany.xlsx"))

write_xlsx(table_DEG_FC0.5_FDR0.05_sel, path = file.path(out_data, "table_DEG_Slany.xlsx"))
