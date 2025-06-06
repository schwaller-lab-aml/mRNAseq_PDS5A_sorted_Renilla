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


# analysis for the results of DEA -----------------------------------------


