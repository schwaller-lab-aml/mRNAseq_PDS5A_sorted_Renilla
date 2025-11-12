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


## load the functions -----------------------------------------
source("Src/DE_functions.R")

# get mouse gene information
mouse_genes <- getMouseGene()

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
# --> no change



# perform glmTreat -----------------------------------------

# load the fit
fit_glmQLFit <- readRDS(file = "Output/DEA/Rds/fit_glmQLFit_v2.rds")

# test the glmTreat function
fit_glmQLFit_TREAT <- glmTreat(glmfit = fit_glmQLFit, contrast = contrasts.matrix)

# get the deg tables
table_DEG_sorted_TREAT_v2 <- as.data.frame(topTags(fit_glmQLFit_TREAT, 
                                                   n = nrow(test)))

## perform pathway analysis -----------------------------------------

### perform the GSEA -------------------------------------------------

# perform the GSEA analysis
outDir_GSEA <- create_dir("Output/DEA/GSEA2_TREAT")

# create the list of dbs
list_dbs <- paste0("Mm.", c("H", paste0("c", 2:7)))
  
# print the message
print(paste0(date(), ": start GSEA for ", name))
  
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
  
print(paste0(date(), ": end GSEA for ", name))

