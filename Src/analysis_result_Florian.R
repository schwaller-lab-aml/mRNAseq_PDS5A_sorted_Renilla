###### command line to perform the analysis of result provided by Florian Geier
# done by Jonathan Seguin, DBM, UKBB
# Fri Jun  6 10:42:31 2025


# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(readxl)
library(edgeR)
library(ggVennDiagram)
library(tidyverse)


## load the functions -----------------------------------------
source("Src/DE_functions.R")


## load the R objects -----------------------------------------

# load the results
results_Florian_mRNA <- read_xlsx(path = "Doc/Florian_analysis/mRNA_de.xlsx")

# create the output directory
out_dir_flo <- create_dir("Output/DEA_Florian")

# create the output directory for the plot
out_dir_flo_plot <- create_dir("Output/DEA_Florian/Plot")

# create the output directory for the RDS file
out_dir_flo_rds <- create_dir("Output/DEA_Florian/Rds")


# comparison with the first analysis -----------------------------------------

# load the fits
fits <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")

# extract the results
DEA_1st <- as.data.frame(topTags(fits$Pds5avsRenilla, n = nrow(fits$Pds5avsRenilla)))

# select DEG
Flo_up <- results_Florian_mRNA %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 0) %>% dplyr::select(ENSEMBL_id)
Flo_up <- Flo_up$ENSEMBL_id

Flo_down <- results_Florian_mRNA %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < 0) %>% dplyr::select(ENSEMBL_id)
Flo_down <- Flo_down$ENSEMBL_id

DEA_1st_up <- DEA_1st %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 0) %>% dplyr::select(GENEID)
DEA_1st_up <- DEA_1st_up$GENEID

DEA_1st_down <- DEA_1st %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < 0) %>% dplyr::select(GENEID)
DEA_1st_down <- DEA_1st_down$GENEID


# comparison between the DEGs
list_DEGs <- list("Florian Up " = Flo_up,
                  "Florian Down " = Flo_down,
                  "1st Up" = DEA_1st_up,
                  "1st Down" = DEA_1st_down)
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("all_DEG", ggplot = venn, dirPlot = out_dir_flo_plot)


venn <- ggVennDiagram(list_DEGs[grep(pattern = "Up", names(list_DEGs))], label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("up_common_DEG", ggplot = venn, dirPlot = out_dir_flo_plot)

venn <- ggVennDiagram(list_DEGs[grep(pattern = "Down", names(list_DEGs))], label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("down_common_DEG", ggplot = venn, dirPlot = out_dir_flo_plot)



# select DEG
Flo_up_FC1.5 <- results_Florian_mRNA %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 1.5) %>% dplyr::select(ENSEMBL_id)
Flo_up_FC1.5 <- Flo_up_FC1.5$ENSEMBL_id

Flo_down_FC1.5 <- results_Florian_mRNA %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < -1.5) %>% dplyr::select(ENSEMBL_id)
Flo_down_FC1.5 <- Flo_down_FC1.5$ENSEMBL_id

DEA_1st_up_FC1.5 <- DEA_1st %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 1.5) %>% dplyr::select(GENEID)
DEA_1st_up_FC1.5 <- DEA_1st_up_FC1.5$GENEID

DEA_1st_down_FC1.5 <- DEA_1st %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < -1.5) %>% dplyr::select(GENEID)
DEA_1st_down_FC1.5 <- DEA_1st_down_FC1.5$GENEID


# comparison between the DEGs
list_DEGs_FC1.5 <- list("Florian Up " = Flo_up_FC1.5,
                        "Florian Down " = Flo_down_FC1.5,
                        "1st Up" = DEA_1st_up_FC1.5,
                        "1st Down" = DEA_1st_down_FC1.5)

venn <- ggVennDiagram(list_DEGs_FC1.5, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("all_DEG_FC1.5", ggplot = venn, dirPlot = out_dir_flo_plot)


venn <- ggVennDiagram(list_DEGs_FC1.5[grep(pattern = "Up", names(list_DEGs_FC1.5))], label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("up_common_DEG_FC1.5", ggplot = venn, dirPlot = out_dir_flo_plot)

venn <- ggVennDiagram(list_DEGs_FC1.5[grep(pattern = "Down", names(list_DEGs_FC1.5))], label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("down_common_DEG_FC1.5", ggplot = venn, dirPlot = out_dir_flo_plot)



# analysis for the results of DEA -----------------------------------------

## perform the pathway analysis -------------------------------------------------

### perform the GSEA -------------------------------------------------

# perform the GSEA analysis
outDir_GSEA_flo <- create_dir(file.path(out_dir_flo, "GSEA2"))

# create the list of dbs
list_dbs <- paste0("Mm.", c("H", paste0("c", 2:7)))

# create the tmp directory
tmp_dir <- outDir_GSEA_flo
  
# select the FC
subtable <- results_Florian_mRNA[!grepl(pattern = "NA",results_Florian_mRNA$ENTREZID),]
rank_val = subtable$logFC / abs(subtable$logFC) * (-log10(subtable$PValue))
id_FC <- order(rank_val, decreasing = T)
FC <-  rank_val[id_FC]
names(FC) <- subtable$ENTREZID[id_FC]

# removes duplicate
FC = FC[!duplicated(names(FC))]

# perform the GSEA for GO
GSEA_GO(path = tmp_dir, FC = FC, filename = "florian_DEA")

# perform the GSEA for KEGG
GSEA_KEGG(path = tmp_dir, FC = FC, filename = "florian_DEA")

# perform the GSEA for MSIG
GSEA_hallmark(path = tmp_dir, FC = FC, list_dbs = list_dbs, filename = "florian_DEA")


# perform the GSEA analysis
outDir_GSEA_flo <- create_dir(file.path(out_dir_flo, "GSEA2_woGm"))

# create the tmp directory
tmp_dir <- outDir_GSEA_flo

# remove the Gm genes
subtable_woGm <- subtable[!grepl(pattern = "^Gm", subtable$SYMBOL), ]

# select the FC
rank_val_woGm = subtable_woGm$logFC / abs(subtable_woGm$logFC) * (-log10(subtable_woGm$PValue))
id_FC_woGm <- order(rank_val, decreasing = T)
FC_woGm <-  rank_val[id_FC]
names(FC_woGm) <- subtable_woGm$ENTREZID[id_FC_woGm]

# removes duplicate
FC_woGm = FC_woGm[!duplicated(names(FC_woGm))]

# perform the GSEA for GO
GSEA_GO(path = tmp_dir, FC = FC_woGm, filename = "florian_DEA")

# perform the GSEA for KEGG
GSEA_KEGG(path = tmp_dir, FC = FC_woGm, filename = "florian_DEA")

# perform the GSEA for MSIG
GSEA_hallmark(path = tmp_dir, FC = FCFC_woGm, list_dbs = list_dbs, filename = "florian_DEA")




### prepare the custom GSEA -------------------------------------------------

#### prepare the custom GSEA from first list of paper -------------------------------------------------

# load the mouse ChIPseq
mm_Chip <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl2.xlsx")
gc()

## correct delay in the column by taking all ENSMUG id
# select columns with ENSEMBL Id
id_ens <- apply(mm_Chip, 2, function(x)length(grep(pattern = "ENSMUSG", x = x)) > 0)

# concatenate the gene
genes_mm_Chip <- as.vector(unlist(mm_Chip[, id_ens]))
# keep only the ensembl ID
genes_mm_Chip = unique(genes_mm_Chip[grep(pattern = "ENSMUSG", genes_mm_Chip)])

# load the human ChIPseq
#mm_Chip <- read.xlsx2(file = "External_Data/Slany_paper/ba025866-suppl2.xlsx", 
#                     sheetIndex = 1, header = T)
hs_Chip <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl3.xlsx")
gc()

## correct delay in the column by taking all ENSMUG id
# select columns with ENSEMBL Id
id_ens <- apply(hs_Chip, 2, function(x)length(grep(pattern = "ENSG", x = x)) > 0)

# concatenate the gene
genes_hs_Chip <- as.vector(unlist(hs_Chip[, id_ens]))
# keep only the ensembl ID
genes_hs_Chip = unique(genes_hs_Chip[grep(pattern = "ENSG", genes_hs_Chip)])
# find orthologous genes
ortho <-  getHumanOrthologous()

# select known orthologous genes
ortho_genes <-  ortho[ortho$ensembl_gene_id %in% genes_hs_Chip, ]

# select human genes close to the promoter
genes_hs_Chip_prom <- unique(hs_Chip$`Nearest Ensembl`[grep(pattern = "promoter", hs_Chip$Annotation)])
ortho_genes_prom <-  ortho[ortho$ensembl_gene_id %in% genes_hs_Chip_prom, ]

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


# create the custom pathway for the common up genes for Meis1 and Hoxa9
Meis1_Hoxa9_up_comp <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                                  sheet = "Meis_HoxA9_up_comparison")
Meis1_Hoxa9_up_comp = intersect(Meis1_Hoxa9_up_comp$Meis_genes_activated, Meis1_Hoxa9_up_comp$HoxA9_genes_activated)
Meis1_Hoxa9_up_comp_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Meis1_Hoxa9_up_comp)])

Meis1_Hoxa9_down_comp <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                                    sheet = "Meis_HoxA9_down_comparison")
Meis1_Hoxa9_down_comp = intersect(Meis1_Hoxa9_down_comp$Meis_genes_repressed, Meis1_Hoxa9_down_comp$HoxA9_genes_repressed)
Meis1_Hoxa9_down_comp_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Meis1_Hoxa9_down_comp)])

# create the custom path for the human pds5a from Yu's paper
human_Pds5a_KO_up <- read_excel(path = "External_Data/Yu_paper/EMBR-23-e54853-s006.xls",
                                sheet = "up-regulated")
human_Pds5a_KO_up_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$external_gene_name) %in% toupper(human_Pds5a_KO_up$gene_name)])
human_Pds5a_KO_down <- read_excel(path = "External_Data/Yu_paper/EMBR-23-e54853-s006.xls",
                                  sheet = "down-regulated")
human_Pds5a_KO_down_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$external_gene_name) %in% toupper(human_Pds5a_KO_down$gene_name)])

# create the custom path for the human Pds5b from Yu's paper
human_Pds5b_KO_up <- read_excel(path = "External_Data/Yu_paper/EMBR-23-e54853-s008.xls",
                                sheet = "up-regulated")
human_Pds5b_KO_up_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$external_gene_name) %in% toupper(human_Pds5b_KO_up$gene_name)])
human_Pds5b_KO_down <- read_excel(path = "External_Data/Yu_paper/EMBR-23-e54853-s008.xls",
                                  sheet = "down-regulated")
human_Pds5b_KO_down_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$external_gene_name) %in% toupper(human_Pds5b_KO_down$gene_name)])


# create the custom path for the human Pds5b from Zuber's paper for the MLLAF9 model
Zuber_MLLAF9_putative <- read_excel(path = "External_Data/Zuber_paper/2011/Genes-Dev-2011-Zuber-MYB-SuppTable1.xlsx", 
                                    sheet = "MLL-AF9 withdrawal")
Zuber_MLLAF9_putative_down <- Zuber_MLLAF9_putative %>% filter(q.BH <= 0.05, `FC_mean (IM)` < 0) %>% select(`Gene Symbol`)
Zuber_MLLAF9_putative_down_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Zuber_MLLAF9_putative_down$`Gene Symbol`)])
Zuber_MLLAF9_putative_up <- Zuber_MLLAF9_putative %>% filter(q.BH <= 0.05, `FC_mean (IM)` > 0) %>% select(`Gene Symbol`)
Zuber_MLLAF9_putative_up_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Zuber_MLLAF9_putative_up$`Gene Symbol`)])


# create the custom path for the human Pds5b from Zuber's paper for the Myb suppression
Zuber_Myb_supp <- read_excel(path = "External_Data/Zuber_paper/2011/Genes-Dev-2011-Zuber-MYB-SuppTable1.xlsx", 
                             sheet = "Myb suppression")
Zuber_Myb_supp_down <- Zuber_Myb_supp %>% filter(q.BH <= 0.05, FC_mean < 0) %>% select(`Gene Symbol`)
Zuber_Myb_supp_down_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Zuber_Myb_supp_down$`Gene Symbol`)])
Zuber_Myb_supp_up <- Zuber_Myb_supp %>% filter(q.BH <= 0.05, FC_mean > 0) %>% select(`Gene Symbol`)
Zuber_Myb_supp_up_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Zuber_Myb_supp_up$`Gene Symbol`)])


# load the RNAseq result for intersection of genes  between Hoxa9 and MLL-ENL
inter_hoxa9 <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl4.xlsx",
                          sheet = "Hoxa9vsMLLENL")
inter_hoxa9_activated = inter_hoxa9$...1[inter_hoxa9$Hoxa9 < 0]
inter_hoxa9_repressed = inter_hoxa9$...1[inter_hoxa9$Hoxa9 > 0]

# get all genes in mouse
mouse_genes <- getMouseGene()

# convert to ensemblID
inter_hoxa9_activated_ensID = unique(mouse_genes$ensembl_gene_id[mouse_genes$external_gene_name %in% inter_hoxa9_activated])
inter_hoxa9_repressed_ensID = unique(mouse_genes$ensembl_gene_id[mouse_genes$external_gene_name %in% inter_hoxa9_repressed])

# add Pathway from Wright due to HOXA9 inactivation
wright_DEG_HOXA9_inac <- read_excel(path = "External_Data/Wright_paper/41467_2023_43264_MOESM6_ESM.xlsx", sheet = 1)
wright_DEG_HOXA9_inac <- wright_DEG_HOXA9_inac %>% dplyr::filter(FDR <= 0.05) %>% dplyr::select(geneID)
wright_DEG_HOXA9_inac <- sapply(wright_DEG_HOXA9_inac$geneID, function(x) strsplit(x, split = "\\.")[[1]][1])
wright_DEG_HOXA9_inac_mm <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% wright_DEG_HOXA9_inac]

# add Pathway from Wright based on tagged Hoxa9
wright_DEG_HOXA9_tag <- read_excel(path = "External_Data/Wright_paper/41467_2023_43264_MOESM7_ESM.xlsx", sheet = 1)
wright_DEG_HOXA9_tag <- c(wright_DEG_HOXA9_tag$Gencode_ids...8, wright_DEG_HOXA9_tag$Gencode_ids...6)
wright_DEG_HOXA9_tag <- wright_DEG_HOXA9_tag[grepl(pattern = "ENSG", wright_DEG_HOXA9_tag)]
wright_DEG_HOXA9_tag <- as.vector(unlist(sapply(wright_DEG_HOXA9_tag, function(x) strsplit(x, split = ","))))
wright_DEG_HOXA9_tag <- sapply(wright_DEG_HOXA9_tag, function(x) strsplit(x, split = "\\.")[[1]][1])
wright_DEG_HOXA9_tag <- unique(wright_DEG_HOXA9_tag)
wright_DEG_HOXA9_tag_mm <- ortho_genes$mmusculus_homolog_ensembl_gene[ortho_genes$ensembl_gene_id %in% wright_DEG_HOXA9_tag]
wright_DEG_HOXA9_tag_mm2 <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% wright_DEG_HOXA9_tag]


# add Pathway from Huntly for meis1 target
Meis1_target <- read_excel(path = "External_Data/Huntly_paper/1-s2.0-S0006497122084944-BLOOD_BLD-2022-016528R1-mmc5.xlsx", 
                           sheet = "MEIS1-Targets 329")
Meis1_target_down_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$external_gene_name) %in% toupper(Meis1_target$`329 MEIS1 direct targets gene_name`[Meis1_target$`log2FoldChange MEIS1Vs NT` < 0])])
Meis1_target_up_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$external_gene_name) %in% toupper(Meis1_target$`329 MEIS1 direct targets gene_name`[Meis1_target$`log2FoldChange MEIS1Vs NT` > 0])])
Meis1_Hoxa9_common <- read_excel(path = "External_Data/Huntly_paper/1-s2.0-S0006497122084944-BLOOD_BLD-2022-016528R1-mmc5.xlsx",
                                 sheet = "MEIS1-HOXA9 common")
Meis1_Hoxa9_common_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$external_gene_name) %in% toupper(Meis1_Hoxa9_common$`Common in MEIS1 target genes and HOXA9 Target Genes`)])
Meis1_Hoxa9_common_down_ensID <-  intersect(Meis1_Hoxa9_common_ensID, Meis1_target_down_ensID)
Meis1_Hoxa9_common_up_ensID <-  intersect(Meis1_Hoxa9_common_ensID, Meis1_target_up_ensID)
# load DEG from SAFB-cripr vs Ctrl, FDR <= 0.01
SAFB_CRISPR_Huntly <- read_excel(path = "External_Data/Huntly_paper/1-s2.0-S0006497122084944-BLOOD_BLD-2022-016528R1-mmc3.xlsx", 
                                 sheet = "SAFB-Cr-DEG 0.01 FDR", skip = 1)
SAFB_CRISPR_Huntly_down <- SAFB_CRISPR_Huntly %>% filter(log2FoldChange <= 0) %>% select(Gene)
SAFB_CRISPR_Huntly_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% SAFB_CRISPR_Huntly_down$Gene]
SAFB_CRISPR_Huntly_up <- SAFB_CRISPR_Huntly %>% filter(log2FoldChange >= 0) %>% select(Gene)
SAFB_CRISPR_Huntly_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% SAFB_CRISPR_Huntly_up$Gene]
SAFB_CRISPR_Huntly_down_FC1.2 <- SAFB_CRISPR_Huntly %>% filter(log2FoldChange <= -log2(1.2)) %>% select(Gene)
SAFB_CRISPR_Huntly_down_FC1.2_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% SAFB_CRISPR_Huntly_down_FC1.2$Gene]
SAFB_CRISPR_Huntly_up_FC1.2 <- SAFB_CRISPR_Huntly %>% filter(log2FoldChange >= log2(1.2)) %>% select(Gene)
SAFB_CRISPR_Huntly_up_FC1.2_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% SAFB_CRISPR_Huntly_up_FC1.2$Gene]

# load DEG from HOXA9-cripr vs Ctrl, FDR <= 0.01
HOXA9_CRISPR_Huntly <- read_excel(path = "External_Data/Huntly_paper/1-s2.0-S0006497122084944-BLOOD_BLD-2022-016528R1-mmc3.xlsx", 
                                  sheet = "HOXA9-Cr-DEG 0.01FDR", skip = 1)
HOXA9_CRISPR_Huntly_down <- HOXA9_CRISPR_Huntly %>% filter(`log2FoldChange (Hg5/NT)` <= 0) %>% select(Gene)
HOXA9_CRISPR_Huntly_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% HOXA9_CRISPR_Huntly_down$Gene]
HOXA9_CRISPR_Huntly_up <- HOXA9_CRISPR_Huntly %>% filter(`log2FoldChange (Hg5/NT)` >= 0) %>% select(Gene)
HOXA9_CRISPR_Huntly_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% HOXA9_CRISPR_Huntly_up$Gene]


# load DEG from Yang paper
shFBL_DEG_Yang <- read_excel(path = "External_Data/Yang_paper_2024/41556_2024_1420_MOESM3_ESM.xlsx", sheet = "Table 5", skip = 2)
shFBL_DEG_Yang_down <- shFBL_DEG_Yang %>% filter(updown == "Down") %>% select(Ensembl.Gene.ID)
shFBL_DEG_Yang_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% shFBL_DEG_Yang_down$Ensembl.Gene.ID]
shFBL_DEG_Yang_up <- shFBL_DEG_Yang %>% filter(updown == "Up") %>% select(Ensembl.Gene.ID)
shFBL_DEG_Yang_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% shFBL_DEG_Yang_up$Ensembl.Gene.ID]


# load DTG from Yang paper
shFBL_DTG_Yang <- read_excel(path = "External_Data/Yang_paper_2024/41556_2024_1420_MOESM3_ESM.xlsx", sheet = "Table 4", skip = 2)
shFBL_DTG_Yang_down <- shFBL_DTG_Yang %>% filter(`Up or Down` == "Down") %>% select(Ensembl.Gene.ID)
shFBL_DTG_Yang_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% shFBL_DTG_Yang_down$Ensembl.Gene.ID]
shFBL_DTG_Yang_up <- shFBL_DTG_Yang %>% filter(`Up or Down` == "Up") %>% select(Ensembl.Gene.ID)
shFBL_DTG_Yang_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% shFBL_DTG_Yang_up$Ensembl.Gene.ID]


# load the hallmark myc target list
H_MYC_v1_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.H$HALLMARK_MYC_TARGETS_V1]
H_MYC_v2_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.H$HALLMARK_MYC_TARGETS_V2]


# load DEG from Barbosa's paper from U937 cell-lines
Barbosa_SGF29_U937 <- read_excel(path = "External_Data/Barbosa_paper_2024/1-s2.0-S0006497123145678-BLOOD_BLD-2023-021234-mmc2.xlsx", sheet = "TableS7_SGF29_U937_RNAseq")
Barbosa_SGF29_U937_down <- Barbosa_SGF29_U937 %>% filter(`Significance: Log2FC 0.5849625 BHP 0.05` == "-1") %>% select(gene_name)
Barbosa_SGF29_U937_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% Barbosa_SGF29_U937_down$gene_name]
Barbosa_SGF29_U937_up <- Barbosa_SGF29_U937 %>% filter(`Significance: Log2FC 0.5849625 BHP 0.05` == "1") %>% select(gene_name)
Barbosa_SGF29_U937_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% Barbosa_SGF29_U937_up$gene_name]


# load DEG from Barbosa's paper from Molm13 cell-lines
Barbosa_SGF29_Molm13 <- read_excel(path = "External_Data/Barbosa_paper_2024/1-s2.0-S0006497123145678-BLOOD_BLD-2023-021234-mmc2.xlsx", sheet = "TableS8_SGF29_MOLM13_RNAseq")
Barbosa_SGF29_Molm13_down <- Barbosa_SGF29_Molm13 %>% filter(`Significance: Abs(Log2FC)>=0.585 BHP<0.05` == "-1") %>% select(gene_name)
Barbosa_SGF29_Molm13_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% Barbosa_SGF29_Molm13_down$gene_name]
Barbosa_SGF29_Molm13_up <- Barbosa_SGF29_Molm13 %>% filter(`Significance: Abs(Log2FC)>=0.585 BHP<0.05` == "1") %>% select(gene_name)
Barbosa_SGF29_Molm13_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% Barbosa_SGF29_Molm13_up$gene_name]


# load genes with H3K9ac gain/loss in closed peaks from Barbosa's paper from H3K9ac cell-lines
Barbosa_SGF29_H3K9ac <- read_excel(path = "External_Data/Barbosa_paper_2024/1-s2.0-S0006497123145678-BLOOD_BLD-2023-021234-mmc2.xlsx", sheet = "TableS10_H3K9AcPeaks_IGG")
Barbosa_SGF29_H3K9ac_merge <- merge(x = Barbosa_SGF29_H3K9ac, y = ortho[, c(1:2,4)], by.x = "Nearest Ensembl", by.y = "ensembl_gene_id")
Barbosa_SGF29_H3K9ac_merge_lost <- Barbosa_SGF29_H3K9ac_merge %>% filter(`Gained or Lost H3K9ac FDR<0.05` == "Lost K9ac peak") %>% arrange(FDR) %>% select("mmusculus_homolog_ensembl_gene")
Barbosa_SGF29_H3K9ac_lost_top1000_mmEnsID <- head(unique(na.omit(Barbosa_SGF29_H3K9ac_merge_lost$mmusculus_homolog_ensembl_gene)), n=1000)
# Barbosa_SGF29_H3K9ac_lost_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% Barbosa_SGF29_H3K9ac_lost$`Nearest Ensembl`]
Barbosa_SGF29_H3K9ac_gained <- Barbosa_SGF29_H3K9ac %>% filter(`Gained or Lost H3K9ac FDR<0.05` == "Gained K9ac peak") %>% select(`Nearest Ensembl`)
Barbosa_SGF29_H3K9ac_gained_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$ensembl_gene_id %in% Barbosa_SGF29_H3K9ac_gained$`Nearest Ensembl`]


# analysis of BRD4 in MLL-AF9 murine cell lines (comparison Ctrl vs Brd4)
MLLAF9_dBRD4_murine <- read_xlsx(path = "External_Data/GEO/GSE29799/GSE29799.top.table.xlsx", sheet = 1)
MLLAF9_dBRD4_murine_down <- MLLAF9_dBRD4_murine %>% filter(adj.P.Val <= 0.05 & logFC > 0) %>% select(Gene.symbol)
MLLAF9_dBRD4_murine_down_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$external_gene_name %in% MLLAF9_dBRD4_murine_down$Gene.symbol]
MLLAF9_dBRD4_murine_up <- MLLAF9_dBRD4_murine %>% filter(adj.P.Val <= 0.05 & logFC < 0) %>% select(Gene.symbol)
MLLAF9_dBRD4_murine_up_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$external_gene_name %in% MLLAF9_dBRD4_murine_up$Gene.symbol]


# analysis of BRD4 in K562 cell line (top 1000)
K562_dBRD4_clone1 <- read_xlsx(path = "External_Data/GEO/GSE100708/deseq_tables/K562_AID-BRD4_clone-1_deseq_out.xlsx", sheet = 1)
K562_dBRD4_clone1 <- merge(x = K562_dBRD4_clone1, y = ortho[, c(1:2, 4)], by.x = "hgnc_symbol", by.y = "external_gene_name")
K562_dBRD4_clone1_down <- K562_dBRD4_clone1 %>% filter(padj <= 0.05 & log2FC_deseq2 < 0) %>% arrange(padj)  %>% select(mmusculus_homolog_ensembl_gene)
K562_dBRD4_clone1_down_mmEnsID_top1000 <- head(unique(na.omit(K562_dBRD4_clone1_down$mmusculus_homolog_ensembl_gene)), n = 1000) 
K562_dBRD4_clone1_up <- K562_dBRD4_clone1 %>% filter(padj <= 0.05 & log2FC_deseq2 > 0) %>% arrange(padj)  %>% select(mmusculus_homolog_ensembl_gene)
K562_dBRD4_clone1_up_mmEnsID <- K562_dBRD4_clone1_up$mmusculus_homolog_ensembl_gene
K562_dBRD4_clone2 <- read_xlsx(path = "External_Data/GEO/GSE100708/deseq_tables/K562_AID-BRD4_clone-2_deseq_out.xlsx", sheet = 1)
K562_dBRD4_clone2 <- merge(x = K562_dBRD4_clone2, y = ortho[, c(1:2, 4)], by.x = "hgnc_symbol", by.y = "external_gene_name")
K562_dBRD4_clone2_down <- K562_dBRD4_clone2 %>% filter(padj <= 0.05 & log2FC_deseq2 < 0) %>% arrange(padj)  %>% select(mmusculus_homolog_ensembl_gene)
K562_dBRD4_clone2_down_mmEnsID_top1000 <- head(unique(na.omit(K562_dBRD4_clone2_down$mmusculus_homolog_ensembl_gene)), n = 1000) 
K562_dBRD4_clone2_up <- K562_dBRD4_clone2 %>% filter(padj <= 0.05 & log2FC_deseq2 > 0) %>% arrange(padj)  %>% select(mmusculus_homolog_ensembl_gene)
K562_dBRD4_clone2_up_mmEnsID <- K562_dBRD4_clone2_up$mmusculus_homolog_ensembl_gene


# analysis of BRD4 in OCI-AML-3 cell line (comparison Ctrl vs Brd4)
OCIAML3_iBRD4 <- read_xlsx(path = "External_Data/GEO/GSE97707/GSE101380/GSE101380.top.table_OCI-AML3.xlsx", sheet = 1)
OCIAML3_iBRD4_down <- OCIAML3_iBRD4 %>% filter(adj.P.Val <= 0.05 & logFC > 0) %>% select(Gene.symbol)
OCIAML3_iBRD4_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% OCIAML3_iBRD4_down$Gene.symbol]
OCIAML3_iBRD4_up <- OCIAML3_iBRD4 %>% filter(adj.P.Val <= 0.05 & logFC < 0) %>% select(Gene.symbol)
OCIAML3_iBRD4_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% OCIAML3_iBRD4_up$Gene.symbol]


# analysis of BRD4 in prim-AML cell line (comparison Ctrl vs Brd4)
primAML_iBRD4 <- read_xlsx(path = "External_Data/GEO/GSE97707/GSE101380/GSE101380.top.table_primAML.xlsx", sheet = 1)
primAML_iBRD4_down <- primAML_iBRD4 %>% filter(adj.P.Val <= 0.05 & logFC > 0) %>% select(Gene.symbol)
primAML_iBRD4_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% primAML_iBRD4_down$Gene.symbol]
primAML_iBRD4_up <- primAML_iBRD4 %>% filter(adj.P.Val <= 0.05 & logFC < 0) %>% select(Gene.symbol)
primAML_iBRD4_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% primAML_iBRD4_up$Gene.symbol]


# analysis of BRD4 in prim-AML cell line (comparison Ctrl vs Brd4)
BM_MSC_iBRD4 <- read_xlsx(path = "External_Data/GEO/GSE97707/GSE101449/GSE101449.top.table.xlsx", sheet = 1)
BM_MSC_iBRD4_down <- BM_MSC_iBRD4 %>% filter(adj.P.Val <= 0.05 & logFC > 0) %>% select(Gene.symbol)
BM_MSC_iBRD4_down_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% BM_MSC_iBRD4_down$Gene.symbol]
BM_MSC_iBRD4_up <- BM_MSC_iBRD4 %>% filter(adj.P.Val <= 0.05 & logFC < 0) %>% select(Gene.symbol)
BM_MSC_iBRD4_up_mmEnsID <- ortho$mmusculus_homolog_ensembl_gene[ortho$external_gene_name %in% BM_MSC_iBRD4_up$Gene.symbol]


# create the custom pathways
custom_pathways <- list("Slany Hoxa9 activated" = hoxa9_activated_ensID,
                        "Slany Hoxa9 repressed" = hoxa9_repressed_ensID,
                        "Slany Hoxa9-MLLENL activated" = inter_hoxa9_activated_ensID,
                        "Slany Hoxa9-MLLENL repressed" = inter_hoxa9_repressed_ensID,
                        "Slany ChIPseq mouse promoter" = unique(mm_Chip$`Nearest Ensembl`[grep(pattern = "promoter", mm_Chip$Annotation)]),
                        "Slany ChIPseq human promoter" = unique(ortho_genes_prom$mmusculus_homolog_ensembl_gene),
                        "Slany Meis1 induced" = Meis1_induced_ensID,
                        "Slany Meis1 repressed" = Meis1_repressed_ensID,
                        "Slany Meis1 Hoxa9 up comp" = Meis1_Hoxa9_up_comp_ensID,
                        "Slany Meis1 Hoxa9 down comp" = Meis1_Hoxa9_down_comp_ensID,
                        "Human Pds5a_KO up" = human_Pds5a_KO_up_ensID,
                        "Human Pds5a_KO down" = human_Pds5a_KO_down_ensID,
                        "Human Pds5b_KO up" = human_Pds5b_KO_up_ensID,
                        "Human Pds5b_KO down" = human_Pds5b_KO_down_ensID,
                        "Wright inactiv HOXA9" = unique(wright_DEG_HOXA9_inac_mm),
                        "Wright tag HOXA9" = unique(wright_DEG_HOXA9_tag_mm2),
                        "Huntly Meis1 target down" = Meis1_target_down_ensID,
                        "Huntly Meis1 target up" = Meis1_target_up_ensID,
                        "Huntly Meis1-Hoxa9 common down" = Meis1_Hoxa9_common_down_ensID,
                        "Huntly Meis1-Hoxa9 common up" = Meis1_Hoxa9_common_up_ensID,
                        "Huntly Hoxa9 down"= HOXA9_CRISPR_Huntly_down_mmEnsID,
                        "Huntly Hoxa9 up"= HOXA9_CRISPR_Huntly_up_mmEnsID,
                        "Huntly Safb down" = SAFB_CRISPR_Huntly_down_mmEnsID,
                        "Huntly Safb up"= SAFB_CRISPR_Huntly_up_mmEnsID,
                        "Huntly Safb down FC 1.2" = SAFB_CRISPR_Huntly_down_FC1.2_mmEnsID,
                        "Huntly Safb up FC 1.2"= SAFB_CRISPR_Huntly_up_FC1.2_mmEnsID,
                        "Zuber MLLAF9 inhib down" = Zuber_MLLAF9_putative_down_ensID, 
                        "Zuber MLLAF9 inhib up" = Zuber_MLLAF9_putative_up_ensID,
                        "Zuber Myb supp down" = Zuber_Myb_supp_down_ensID, 
                        "Zuber Myb supp up" = Zuber_Myb_supp_up_ensID,
                        "Yang shFLB DEG down" = shFBL_DEG_Yang_down_mmEnsID,
                        "Yang shFLB DEG up" = shFBL_DEG_Yang_up_mmEnsID,
                        "Yang shFLB DTG down" = shFBL_DTG_Yang_down_mmEnsID,
                        "Yang shFLB DTG up" = shFBL_DTG_Yang_up_mmEnsID,
                        "Hallmark Myc target v1" = H_MYC_v1_mmEnsID,
                        "Hallmark Myc target v2" = H_MYC_v2_mmEnsID,
                        "Barbosa SGF29 U937 down" = Barbosa_SGF29_U937_down_mmEnsID,
                        "Barbosa SGF29 U937 up" = Barbosa_SGF29_U937_up_mmEnsID,
                        "Barbosa SGF29 Molm-13 down" = Barbosa_SGF29_Molm13_down_mmEnsID, 
                        "Barbosa SGF29 Molm-13 up" = Barbosa_SGF29_Molm13_up_mmEnsID, 
                        "Barbosa SGF29 H3K9ac lost top1000" = Barbosa_SGF29_H3K9ac_lost_top1000_mmEnsID,
                        "Barbosa SGF29 H3K9ac gained" = Barbosa_SGF29_H3K9ac_gained_mmEnsID,
                        "MLLAF9 BRD4 murine down" = MLLAF9_dBRD4_murine_down_mmEnsID,
                        "MLLAF9 BRD4 murine up" = MLLAF9_dBRD4_murine_up_mmEnsID,
                        "K562 dBRD4 clone1 down top1000" = K562_dBRD4_clone1_down_mmEnsID_top1000,
                        "K562 dBRD4 clone1 up" = K562_dBRD4_clone1_up_mmEnsID,
                        "K562 dBRD4 clone2 down top1000" = K562_dBRD4_clone2_down_mmEnsID_top1000,
                        "K562 dBRD4 clone2 up" = K562_dBRD4_clone2_up_mmEnsID,
                        "OCIAML3 iBRD4 down" = OCIAML3_iBRD4_down_mmEnsID,
                        "OCIAML3 iBRD4 up" = OCIAML3_iBRD4_up_mmEnsID,
                        "primAML iBRD4 down" = primAML_iBRD4_down_mmEnsID,
                        "primAML iBRD4 up" = primAML_iBRD4_up_mmEnsID,
                        "BM-MSC iBRD4 down" = BM_MSC_iBRD4_down_mmEnsID,
                        "BM-MSC iBRD4 up" = BM_MSC_iBRD4_up_mmEnsID
)


#### perform the custom GSEA -------------------------------------------------

# create the output directory for the custom GSEA
Dir_custom <- create_dir(path = "Output/DEA_Florian/GSEA_custom_v2") # based on GSEA formula

# select the FC
subtable <- results_Florian_mRNA[!grepl(pattern = "NA", results_Florian_mRNA$GENEID),]
rank_val = subtable$logFC / abs(subtable$logFC) * (-log10(subtable$PValue))
id_FC <- order(rank_val, decreasing = T)
FC <-  rank_val[id_FC]
names(FC) <- subtable$GENEID[id_FC]

# removes duplicate
FC = FC[!duplicated(names(FC))]

# perform the custom GSEA
fgsea_result <- getGSEA_custom(custom_pathways = custom_pathways, geneList_GSEA = FC,
                               Dir_custom = Dir_custom, name = "florian_DEA")



# save the fgsearesult in rds file
saveRDS(fgsea_result, file = file.path(Dir_custom, "fgsea_result.rds"))





# create the output directory for the custom GSEA
Dir_custom <- create_dir(path = "Output/DEA_Florian/GSEA_custom_v2_woGm") # based on GSEA formula

# remove the Gm genes
subtable_woGm <- subtable[!grepl(pattern = "^Gm", subtable$SYMBOL) & !grepl(pattern = "predicted gene ", subtable$SYMBOL), ]
#test <- subtable[!grepl(pattern = "^Gm", subtable$SYMBOL), ]

# select the FC
rank_val_woGm = subtable_woGm$logFC / abs(subtable_woGm$logFC) * (-log10(subtable_woGm$PValue))
id_FC_woGm <- order(rank_val_woGm, decreasing = T)
FC_woGm <-  rank_val_woGm[id_FC_woGm]
names(FC_woGm) <- subtable_woGm$GENEID[id_FC_woGm]

# removes duplicate
FC_woGm = FC_woGm[!duplicated(names(FC_woGm))]

# remove the NA
FC_woGm = FC_woGm[!is.na(names(FC_woGm))]

# perform the custom GSEA
fgsea_result <- getGSEA_custom(custom_pathways = custom_pathways, geneList_GSEA = FC_woGm,
                               Dir_custom = Dir_custom, name = "florian_DEA")



# save the fgsearesult in rds file
saveRDS(fgsea_result, file = file.path(Dir_custom, "fgsea_result.rds"))



### perform the ORA -------------------------------------------------

# create the ORA analysis function 
getORA_Flo <- function(dge_DEG, tmp_dir, mart, universe){
  
    # perform the ORA
    EnrichmentTerm_Analysis(common = dge_DEG, outputDir = tmp_dir, mart = mart)
    
    # perform the ORA with Universe
    EnrichmentTerm_Analysis(common = dge_DEG, outputDir = file.path(tmp_dir, "With_Universe"), mart = mart, universe)
  
}

# perform the ORA for DEG
getORA_Flo(dge_DEG = unique(c(Flo_up, Flo_down)), mart = mart, tmp_dir = create_dir(path = file.path(out_dir_flo_plot, "ORA/All_DEG")), universe = results_Florian_mRNA$ENSEMBL_id)

getORA_Flo(dge_DEG = Flo_up, mart = mart, tmp_dir = create_dir(path = file.path(out_dir_flo_plot, "ORA/Up_DEG")), universe = results_Florian_mRNA$ENSEMBL_id)

getORA_Flo(dge_DEG = Flo_down, mart = mart, tmp_dir = create_dir(path = file.path(out_dir_flo_plot, "ORA/Down_DEG")), universe = results_Florian_mRNA$ENSEMBL_id)


getORA_Flo(dge_DEG = Flo_up_FC1.5, mart = mart, tmp_dir = create_dir(path = file.path(out_dir_flo_plot, "ORA/Up_DEG_FC1.5")), universe = results_Florian_mRNA$ENSEMBL_id)

getORA_Flo(dge_DEG = Flo_down_FC1.5, mart = mart, tmp_dir = create_dir(path = file.path(out_dir_flo_plot, "ORA/Down_DEG1.5")), universe = results_Florian_mRNA$ENSEMBL_id)




