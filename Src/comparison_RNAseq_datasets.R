###### command line to compare the list of DEGs between sorted and unsorted RNAseq datasets
# done by Jonathan Seguin, DBM, UKBB
# Thu Nov 14 14:43:14 2024
# 
######

# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(edgeR)

## load the functions -----------------------------------------
source("Src/DE_functions.R")

## load the R objects -----------------------------------------

# load the sorted RNAseq dataset
fits_sorted <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")

# load the unsorted RNAseq dataset
fits_unsorted <- readRDS(file = "/Users/Jonathan/Documents/Jurg_team/Federica/mRNAseq_Pds5a_Renilla_2023/mRNAseq_PDS5a_experiment/Output/DEA/Result_removedSamples/Rds/edgeR_fits_results_DEA.rds")


