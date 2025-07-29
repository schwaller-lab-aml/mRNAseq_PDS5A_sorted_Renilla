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


## load the object -----------------------------------------

# load the fits
fits <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")

# get the list of DEG 
my.up.meis1=c("Dpep2","Ccl3","Rgs18","Hcar2","Neat1","Cd200r1","Fgd4","Morrbid","Hbp1","Abtb1")
my.dw.meis1=c("Myc","Mtfp1","Ruvbl2","Ifrd2","Tfap4","Impdh2","Mir5121","Eef1g","Nsun2","Pgk1","Npm1","Hspd1","Rpl3")

my.up.hoxa9=c("Egr2","Eya3","Csf1","Tsmbx4","Plaur","Cyp11a1 ","Lsr","Sgk1","Lnpp1","Alox5","Dach1","Stfa1","Cd200r1","Itgam","Plekho2","Spi1","Nfam1","Syne1","Csf1r","Ccpg1","Pi16","Cd63","Lrrk2","Fnbp1l","Itgb2")
my.dw.hoxa9=c("Flt3","Rasa4","Bcat1","Epha2","Dars2","Tmem107","Srd5a1","Myc","Mif","Mthfd1l","Abhd14a","Heg1","Ruvbl2","Nr1d2","Nr1d1","Ccl9","Myb","Rnf220")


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

volc <- getVolcanoplot_paper(fits$Pds5avsRenilla, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla", FC = 0.5)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_v2_FDR0.05_FC0.5", ggplot = volc, dirPlot = "Output/DEA/Plot/")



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



# check the selection of Federica and Zika -----------------------------------------


