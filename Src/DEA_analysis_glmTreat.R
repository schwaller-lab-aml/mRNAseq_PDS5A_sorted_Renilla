###### command line to compare to test the glmTreat function from EdgeR package
# done by Jonathan Seguin, DBM, UKBB
# Wed Nov 12 11:37:11 2025
# 
######

# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(edgeR)
library(tidyverse)
library(writexl)
library(readxl)


## load the functions -----------------------------------------
source("Src/DE_functions.R")

# get mouse gene information
mouse_genes <- getMouseGene()


# create the ORA analysis function 
getORA <- function(dge_DEG, tmp_dir, mart, fits){
  
  if(nrow(dge_DEG) > 0){
    id_dge <- dge_DEG %>% dplyr::select(GENEID)
    
    # perform the ORA
    EnrichmentTerm_Analysis(common = id_dge$GENEID, outputDir = tmp_dir, mart = mart)
    
    # find the universe
    universe <- as.data.frame(topTags(fits, n = nrow(fits)))  %>% dplyr::select(GENEID)
    
    # perform the ORA with Universe
    EnrichmentTerm_Analysis(common = id_dge$GENEID, outputDir = file.path(tmp_dir, "With_Universe"), mart = mart, universe = universe$GENEID)
    
    
  } else{
    print(paste0(date(), "no significant genes for ", name))
  }
  
}

######   function to draw the volcanoplot for the paper
#   dgeobject, DGELRT or dataframe object, contains the Differential expression analysis done by EdgeR
#   FC, numeric value, indicate a threshold for the FC (NULL by default, and not implemented yet)
#   FDR, numeric value, threshold to change the color according to the FDR (0.05 by default)
#   genes, vector of character, genes names (SYMBOL) to display on the volcanoplot (NULL by default, see addGenes parameters)
#   addGenes, boolean value, indicate if genes must be added (TRUE by default, add significant genes by default)
#   setAxis, boolean value, indicate if we want to set the FC axis to be symetrical (FALSE by defaults)
#   nbGenes, numeric value, indicate the number of significant genes to display (NULL by default)
#   yaxis, numeric values, vector object, must indicate the limit for the y-axis with 2 values (minimal and maximal), NULL by default
#####
getVolcanoplot_paper <-  function(dgeobject, FC = 0, FDR= 0.05, genes = NULL,  addGenes = T, setAxis = F, nbGenes = NULL, yaxis = NULL, title = NULL){
  
  #### check the parameters
  
  # check dgeobject
  if(class(dgeobject) == "DGELRT"){
    dge_DEG <- as.data.frame(topTags(dgeobject, n = nrow(dgeobject)))
  } else if(is.data.frame(dgeobject)){
    dge_DEG <- dgeobject
  } else stop("dgeobject is not a dataframe or a DGELRT object (see EdgeR package documentation for more details")
  
  # check FDR
  if(!is.numeric(FDR)) stop("FDR must be numeric")
  
  # check genes
  if(!is.logical(addGenes)) stop("addGenes must be boolean")
  if(addGenes & (!is.null(genes))){
    if(is.character(genes)){
      if(!is.vector(genes)) stop("genes must be a vector")
    } else stop("genes must contain character")
  }
  
  # check setAxis
  if(!is.logical(setAxis)) stop("setAxis must be boolean")
  
  # check the nbGenes
  if(addGenes & (!is.null(nbGenes))){
    if(!is.numeric(nbGenes)) stop("nbGenes must be numeric")
  }
  
  
  # add the colors
  dge_DEG$color <- "gray60"
  dge_DEG$color[(dge_DEG$FDR <= FDR) & (dge_DEG$logFC <= -FC)] <- "darkblue"
  dge_DEG$color[(dge_DEG$FDR <= FDR) & (dge_DEG$logFC >= FC)] <- "red"
  
  
  # count the DEG
  list_count_DEG <- list("Up" = nrow(filter(dge_DEG, color == "red")),
                         "Down" = nrow(filter(dge_DEG, color == "darkblue")))
  
  
  # select genes to display
  if(addGenes){
    
    # select the genes
    if(is.null(genes)){
      all_genes <- dge_DEG$SYMBOL[dge_DEG$FDR <= FDR]  
    }
    
    # select genes according to the count
    if(!is.null(nbGenes)){
      
      # select the dataframe according to the FDR
      tmp_data <- dge_DEG[dge_DEG$FDR <= FDR,]  
      
      # select the ordered genes
      tmp_genes <- tmp_data$SYMBOL[order(tmp_data$FDR)]
      
      # remove genes already selected
      if(!is.null(genes)) tmp_genes <- tmp_genes[!(tmp_genes %in% genes)]
      
      # select the genes according to the nbGenes
      if(nbGenes < length(tmp_genes)){
        tmp_genes <- head(tmp_genes, n= nbGenes)
      }
      
      # concatenate the genes
      if(!is.null(genes)){
        genes <- c(genes, tmp_genes)
      } else genes <- tmp_genes
    } else if(is.null(genes)) genes <- all_genes
  }
  
  # get limits to axis
  val_yaxis <- max(-log10(dge_DEG$FDR))
  
  volcano <- ggplot(dge_DEG, aes(x=logFC, y=-log10(FDR), color=color)) + 
    theme_bw() + geom_point(alpha=0.3, color=dge_DEG$color, size = 3) +
    geom_hline(yintercept = -log10(FDR)) + 
    #geom_text(x = min(dge_DEG$logFC), y = val_yaxis, label= paste0("# down = ", list_count_DEG$Down), color = "darkblue", hjust = 0, size = 8, family = "sans") +
    #geom_text(x = max(dge_DEG$logFC), y = val_yaxis, label= paste0("# up = ", list_count_DEG$Up), color = "red", hjust = 1, size = 8, family = "sans") +
    annotate(geom = "text", x = min(dge_DEG$logFC), y = val_yaxis, label= paste0("# down = ", list_count_DEG$Down), color = "darkblue", hjust = 0, size = 8, family = "sans") +
    annotate(geom = "text", x = max(dge_DEG$logFC), y = val_yaxis, label= paste0("# up = ", list_count_DEG$Up), color = "red", hjust = 1, size = 8, family = "sans") +
    theme(plot.title = element_text(hjust = 0.5, size = 30),
          axis.title = element_text(size = 22, colour = "black"),
          axis.text = element_text(size = 20, colour = "black"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          panel.border = element_rect(colour = "black", linewidth = 1)) +
    xlab("log2 (FC)") + ylab("-log10 (FDR)")
  
  # add genes  
  if(addGenes){
    volcano <- volcano +
      geom_text_repel(data=subset(dge_DEG[dge_DEG$SYMBOL %in% genes,]), 
                      color="black", aes(label=SYMBOL), size =89) #, min.segment.length = Inf)
  } 
  
  
  # set the x-axis
  if(setAxis){
    
    # get the max values
    max_x <- ceiling(max(na.omit(abs(dge_DEG$logFC))))
    volcano <- volcano + xlim(-max_x, max_x)
  }
  #volcano <- volcano + ggtitle(title)
  
  # set the y-axis
  if(!is.null(yaxis)){
    volcano <- volcano + ylim(yaxis)
  }
  
  # add the title
  if(!is.null(title)){
    volcano <- volcano + ggtitle(title)
  }
  
  # add lines according to the FC
  if(FC != 0){
    volcano <- volcano + geom_vline(xintercept = FC)
    volcano <- volcano + geom_vline(xintercept = -FC)
    
  } else {
    volcano <- volcano + geom_vline(xintercept = 0) 
    
  }
  
  
  # return the plot
  return(volcano)
}

## load the R objects -----------------------------------------

# load the sorted RNAseq dataset
fits_sorted <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")

# load the contrast
contrasts.matrix <- readRDS(file = "Output/DEA/Rds/contrasts.matrix_v2.rds")


# load the fit
fit_glmQLFit <- readRDS(file = "Output/DEA/Rds/fit_glmQLFit_v2.rds")




# test glmTreat -----------------------------------------

# test the glmTreat function
test <- glmTreat(glmfit = fit_glmQLFit, contrast = contrasts.matrix)

# get the deg tables
table_DEG_sorted_TREAT_v2 <- as.data.frame(topTags(test, 
                                          n = nrow(test)))

# export the table
write_xlsx(table_DEG_sorted_TREAT, path = "Output/DEA/Pds5avsRenilla/DEGs_Pds5avsRenilla_2_TREAT.xlsx")

# get the deg tables
table_DEG_sorted_RT_v2 <- as.data.frame(topTags(test, 
                                                n = nrow(test)))


test_old <- glmQLFTest(fit_glmQLFit, contrast = contrasts.matrix)

# get the deg tables
table_DEG_sorted_old <- as.data.frame(topTags(test_old, 
                                                n = nrow(test_old)))

# export the table
write_xlsx(table_DEG_sorted_old, path = "Output/DEA/Pds5avsRenilla/DEGs_Pds5avsRenilla_2_old_tmp.xlsx")


# count up and down
down <- table_DEG_sorted_old %>% dplyr::filter(FDR <= 0.05, logFC < -0.5)
dim(down)

up <- table_DEG_sorted_old %>% dplyr::filter(FDR <= 0.05, logFC > 0.5)
dim(up)


# count up and down
down <- table_DEG_sorted_TREAT_v2 %>% dplyr::filter(FDR <= 0.05, logFC < -0.5)
dim(down)

up <- table_DEG_sorted_TREAT_v2 %>% dplyr::filter(FDR <= 0.05, logFC > 0.5)
dim(up)


# try after updating the values in the fit object
fit_glmQLFit$fitted.values = fits_sorted$Pds5avsRenilla$fitted.values
fit_glmQLFit$coefficients = fits_sorted$Pds5avsRenilla$coefficients
fit_glmQLFit$unshrunk.coefficients = fits_sorted$Pds5avsRenilla$unshrunk.coefficients
fit_glmQLFit$df.residual = fits_sorted$Pds5avsRenilla$df.residual


# test the glmTreat function
test <- glmTreat(glmfit = fit_glmQLFit, contrast = contrasts.matrix)

# get the deg tables
table_DEG_sorted_TREAT_v2 <- as.data.frame(topTags(test, 
                                                   n = nrow(test)))





# perform glmTreat -----------------------------------------

# load the fit
fit_glmQLFit <- readRDS(file = "Output/DEA/Rds/fit_glmQLFit_v2.rds")

# test the glmTreat function
fit_glmQLFit_TREAT <- glmTreat(glmfit = fit_glmQLFit, contrast = contrasts.matrix)

# test the glmTreat function with cut-off of log2(1.5)
fit_glmQLFit_TREAT_log2_1.5 <- glmTreat(glmfit = fit_glmQLFit, contrast = contrasts.matrix, lfc = log2(1.5))

# save the object in the rds file
saveRDS(fit_glmQLFit_TREAT, file = "Output/DEA/Rds/fit_glmQLFit_TREAT.rds")
saveRDS(fit_glmQLFit_TREAT_log2_1.5, file = "Output/DEA/Rds/fit_glmQLFit_TREAT_log2_1.5.rds")


# get the deg tables
table_DEG_sorted_TREAT_v2 <- as.data.frame(topTags(fit_glmQLFit_TREAT, 
                                                   n = nrow(fit_glmQLFit_TREAT)))

# get the deg tables
table_DEG_sorted_TREAT_log2FC1.5_v2 <- as.data.frame(topTags(fit_glmQLFit_TREAT_log2_1.5, 
                                                   n = nrow(fit_glmQLFit_TREAT_log2_1.5)))

## perform pathway analysis -----------------------------------------

### perform the GSEA -------------------------------------------------

# perform the GSEA analysis
outDir_GSEA <- create_dir("Output/DEA/GSEA2_TREAT")

# create the list of dbs
list_dbs <- paste0("Mm.", c("H", paste0("c", 2:7)))
  
# print the message
print(paste0(date(), ": start GSEA for fit_glmTreat"))

# set the name
name = "fit_glmTreat"
  
# create the tmp directory
tmp_dir <- create_dir(file.path(outDir_GSEA, name))
  
# select the dge_samples_list
dge_samples_name <- fit_glmQLFit_TREAT
  
# do the GSEA analysis
getGSEA(dge_samples_name = dge_samples_name, mouse_genes = mouse_genes,
          tmp_dir = tmp_dir, name = name, list_dbs = list_dbs)
  

# remove genes with unknown associated proteins (names starting with Gm) 
kept_genes <- mouse_genes$ensembl_gene_id[grep(pattern = "^Gm", mouse_genes$external_gene_name, invert = T)]
dge_samples_name = dge_samples_name[rownames(dge_samples_name) %in% kept_genes, ]
  
# update the tmp_dir
tmp_dir = paste0(tmp_dir, "_wo_Gm_genes")
  
# do the GSEA analysis
getGSEA(dge_samples_name = dge_samples_name, mouse_genes = mouse_genes,
          tmp_dir = tmp_dir, name = name, list_dbs = list_dbs)
  
print(paste0(date(), ": end GSEA for fit_glmTreat"))



### perform the ORA -------------------------------------------------


performORA <- function(path, name, FDR = 0.05, logFC = 0, fit_glmQLFit_TREAT){
  
  # create the ORA pathways
  outDir_ORA <- path
  
  # print the message
  print(paste0(date(), ": start ORA for ", name))
  
  # create the tmp directory
  tmp_dir <- create_dir(file.path(outDir_ORA, name))
  
  # select the DEG ensembl ID
  dge_DEG <- as.data.frame(topTags(fit_glmQLFit_TREAT, n = nrow(fit_glmQLFit_TREAT), p.value = FDR))
  
  # select the DEG according to the logFC
  dge_DEG = dge_DEG[abs(dge_DEG$logFC) >= logFC, ]
  
  # perform the ORA
  getORA(dge_DEG = dge_DEG, tmp_dir = tmp_dir, mart = mart, fits = fit_glmQLFit_TREAT)
  
  # perform for the Down genes
  down_dge_DEG <- dge_DEG[dge_DEG$logFC <= -logFC, ]  
  getORA(dge_DEG = down_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Down")), mart = mart, fits = fit_glmQLFit_TREAT)
  
  # perform for the Up genes
  up_dge_DEG <- dge_DEG[dge_DEG$logFC >= logFC, ]  
  getORA(dge_DEG = up_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Up")), mart = mart, fits = fit_glmQLFit_TREAT)
  
  # remove genes with unknown associated proteins (names starting with Gm)
  kept_genes <- mouse_genes$ensembl_gene_id[grep(pattern = "^Gm", mouse_genes$external_gene_name, invert = T)]
  dge_DEG = dge_DEG[dge_DEG$GENEID %in% kept_genes, ]
  print(kept_genes)
  
  # update the tmp_dir
  tmp_dir = paste0(tmp_dir, "_wo_Gm_genes")
  
  # perform the ORA
  getORA(dge_DEG = dge_DEG, tmp_dir = tmp_dir, mart = mart, fits = fit_glmQLFit_TREAT)
  
  # perform for the Down genes
  down_dge_DEG <- dge_DEG[dge_DEG$logFC <= -logFC, ]  
  getORA(dge_DEG = down_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Down")), mart = mart, fits = fit_glmQLFit_TREAT)
  
  # perform for the Up genes
  up_dge_DEG <- dge_DEG[dge_DEG$logFC >= logFC, ]  
  getORA(dge_DEG = up_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Up")), mart = mart, fits = fit_glmQLFit_TREAT)
  
  # print the message
  print(paste0(date(), ": end ORA for ", name))
  
}

# perform the ORA for log2FC 0.5 and FDR = 5%
performORA(path = "Output/DEA/ORA_TREAT", name = "fit_glmTreat", 
           fit_glmQLFit_TREAT = fit_glmQLFit_TREAT)


# perform the ORA for log2FC 0.5 and FDR = 5%
performORA(path = "Output/DEA/ORA_TREAT_FC0.5_FDR0.05", name = "fit_glmTreat", 
           FDR = 0.05, logFC = 0.5, fit_glmQLFit_TREAT = fit_glmQLFit_TREAT)

# perform the ORA for FDR = 1%
performORA(path = "Output/DEA/ORA_TREAT_FDR0.01", name = "fit_glmTreat", 
           FDR = 0.01, fit_glmQLFit_TREAT = fit_glmQLFit_TREAT)

# perform the ORA for FDR = 1%
performORA(path = "Output/DEA/ORA_TREAT_FC0.5_FDR0.01", name = "fit_glmTreat", 
           FDR = 0.01, logFC = 0.5, fit_glmQLFit_TREAT = fit_glmQLFit_TREAT)

# perform the ORA for log2FC 0.5 and FDR = 5%
performORA(path = "Output/DEA/ORA_TREAT_logFC1.5_FDR0.05", name = "fit_glmTreat", 
           FDR = 0.05, logFC = log2(1.5), fit_glmQLFit_TREAT = fit_glmQLFit_TREAT)

# perform the ORA for log2FC 0.5 and FDR = 1%
performORA(path = "Output/DEA/ORA_TREAT_logFC1.5_FDR0.01", name = "fit_glmTreat", 
           FDR = 0.01, logFC = log2(1.5), fit_glmQLFit_TREAT = fit_glmQLFit_TREAT)


# perform the ORA for log2FC 1.5 in TREAT
performORA(path = "Output/DEA/ORA_TREAT_lfc_log2FC1.5", name = "fit_glmTreat_log2_1.5", 
           fit_glmQLFit_TREAT = fit_glmQLFit_TREAT_log2_1.5)







###  prepare the custom GSEA ------------------------------------------------- 
# code not run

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
Dir_custom <- create_dir(path = "Output/DEA/GSEA_custom_v2_TREAT") # based on GSEA formula
Dir_custom_DEG <- create_dir(path = "Output/DEA/GSEA_custom_v2_onlyDEG_TREAT") # based on GSEA formula

# create the list of genes for GSEA
rank_val = fit_glmQLFit_TREAT$table$logFC / abs(fit_glmQLFit_TREAT$table$logFC) * -log10(fit_glmQLFit_TREAT$table$PValue)
id_sort = order(rank_val, decreasing = T) #id_sort = order(fits[[name]]$table$logFC, decreasing = T)
table_GSEA = fit_glmQLFit_TREAT$table[id_sort,]
geneList_GSEA = rank_val[id_sort] # geneList_GSEA = table_GSEA$logFC
names(geneList_GSEA) = rownames(table_GSEA)

# perform the custom GSEA
fgsea_result <- getGSEA_custom(custom_pathways = custom_pathways, geneList_GSEA = geneList_GSEA,
                               Dir_custom = Dir_custom, name = name)

# save the fgsearesult in rds file
saveRDS(fgsea_result, file = file.path(Dir_custom, "fgsea_result.rds"))

# create customized plot for the Federica's paper
gseaResult_custom <- getGSEAResult(fgseaRes = fgsea_result)
list_path <- c("Slany Meis1 induced", "Slany Hoxa9 repressed", 
               "Slany Meis1 repressed", "Slany Hoxa9 activated")
sapply(list_path, function(x)saveGseaPlot2_paper(gseaResult_custom, geneSetID = x, Dir_custom = Dir_custom))


# select DEGs
DEGs_Pds5avsrenilla <- topTags(fit_glmQLFit_TREAT, n = nrow(fit_glmQLFit_TREAT), p.value = 0.05)

# reorder only the selected DEGs
geneList_GSEA_DEG <- geneList_GSEA[names(geneList_GSEA) %in% DEGs_Pds5avsrenilla$table$GENEID]

# perform the GSEA analyses only for DEGs for the custom pathways
getGSEA_custom(custom_pathways = custom_pathways, geneList_GSEA = geneList_GSEA_DEG,
               Dir_custom = Dir_custom_DEG, name = name)

# remove genes with unknown associated proteins (names starting with Gm)
kept_genes <- mouse_genes$ensembl_gene_id[grep(pattern = "^Gm", mouse_genes$external_gene_name, invert = T)]
geneList_GSEA = geneList_GSEA[names(geneList_GSEA) %in% kept_genes] 

# update the tmp_dir
tmp_dir = paste0(Dir_custom, "_wo_Gm_genes")

# perform the custom GSEA
getGSEA_custom(custom_pathways = custom_pathways, geneList_GSEA = geneList_GSEA,
               Dir_custom = tmp_dir, name = name)



# create the volcanoplot -----------------------------------------


# update the volcanoplot
volc <- getVolcanoplot_paper(fit_glmQLFit_TREAT, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla")
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_TREAT", ggplot = volc, dirPlot = "Output/DEA/Plot/")


# update the volcanoplot
volc <- getVolcanoplot_paper(fit_glmQLFit_TREAT, genes = c("Hoxa9", "Meis1", "Pds5a", "Flt3", "KMT2A-MLLT3", "Myc", "Itgam"),
                             title = "PDS5A vs Renilla", FDR = 0.01)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_TREAT_FDR0.01", ggplot = volc, dirPlot = "Output/DEA/Plot/")




# update the volcanoplot
volc <- getVolcanoplot_paper(fit_glmQLFit_TREAT_log2_1.5, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla")
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_TREAT_log2FC1.5", ggplot = volc, dirPlot = "Output/DEA/Plot/")


