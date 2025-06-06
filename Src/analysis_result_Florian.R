###### command line to perform the analysis of result provided by Florian Geier
# done by Jonathan Seguin, DBM, UKBB
# Fri Jun  6 10:42:31 2025


# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(readxl)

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
rank_val = subtable_woGm$logFC / abs(subtable_woGm$logFC) * (-log10(subtable_woGm$PValue))
id_FC <- order(rank_val, decreasing = T)
FC <-  rank_val[id_FC]
names(FC) <- subtable_woGm$ENTREZID[id_FC]

# removes duplicate
FC = FC[!duplicated(names(FC))]

# perform the GSEA for GO
GSEA_GO(path = tmp_dir, FC = FC, filename = "florian_DEA")

# perform the GSEA for KEGG
GSEA_KEGG(path = tmp_dir, FC = FC, filename = "florian_DEA")

# perform the GSEA for MSIG
GSEA_hallmark(path = tmp_dir, FC = FC, list_dbs = list_dbs, filename = "florian_DEA")