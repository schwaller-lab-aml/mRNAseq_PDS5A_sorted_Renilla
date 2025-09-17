###### command line to create waterfall plot for the Federica's paper, based on Menghan code 
# cf Src/Menghan_code/RNAseq_waterfall_cmd.R
# done by Jonathan Seguin, DBM, UKBB
# Wed Sep 17 11:23:29 2025

# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(tidyverse)
library(ggrepel)

## load the functions -----------------------------------------
source("Src/DE_functions.R")

# function to create the waterfall plot
getWaterfallPlot <- function(tmp.res, genes, ggtitle){
  
  # order it based on logFC
  tmp.res <- dplyr::arrange(tmp.res, desc(abs(DEG2.logFC)))
  
  # add rank
  tmp.res$rank = 1:nrow(tmp.res)
  
  # add gene names
  tmp.res$text = rownames(tmp.res)
  
  # picked genes of interest
  tmp.res$picked= tmp.res$text %in% genes
  
  # set the colors
  tmp.res$color <- ifelse(tmp.res$picked, "red3", "black")
  table(tmp.res$picked)
  waterfall <- ggplot(as.data.frame(tmp.res),aes(x=rank,y=abs(DEG2.logFC),label = text, color = color))+
    geom_point(size=3) + scale_color_identity() +
    theme_classic() + ylab("logFC") +
    geom_text_repel(data=tmp.res[tmp.res$picked,], # & tmp.res$rank <=20
                    max.overlaps = 50,
                    segment.color = 'grey50')+
    ggtitle(ggtitle)
  
  # return the waterfall plot
  return(waterfall)
  
}

## load the input datas -----------------------------------------

# get the input directory
input_dir = "Input/Menghan_WaterfallPlot/"

# load the tables
list_menghan_table <- getContentFiles(list_files = list.files(path = input_dir),
                                      directory = input_dir)
# get the list of genes
my.dw.hoxa9=c("Flt3","Rasa4","Bcat1","Epha2","Dars2","Tmem107","Srd5a1","Myc","Mif","Mthfd1l","Abhd14a","Heg1","Ruvbl2","Nr1d2","Nr1d1","Ccl9","Myb","Rnf220")
my.show.dw.hoxa9=c("Flt3","Rasa4","Bcat1","Myc")
my.up.hoxa9=c("Egr2","Eya3","Csf1","Plaur","Cyp11a1","Lsr","Sgk1","Alox5","Dach1","Stfa1","Cd200r1","Itgam","Plekho2","Spi1","Nfam1","Syne1","Csf1r","Ccpg1","Pi16","Cd63","Lrrk2","Fnbp1l","Itgb2")
my.show.up.hoxa9=c("Csf1","Sgk1")
my.dw.meis1=c("Myc","Mtfp1","Ruvbl2","Ifrd2","Tfap4","Impdh2","Mir5121","Eef1g","Nsun2","Pgk1","Npm1","Hspd1","Rpl3")
my.show.dw.meis1=c("Myc","Tfap4","Npm1")
my.up.meis1=c("Dpep2","Ccl3","Rgs18","Hcar2","Neat1","Cd200r1","Fgd4","Morrbid","Hbp1","Abtb1")
my.show.up.meis1=c("Morrbid","Hbp1")

# get the output directory
out_waterfall_dir <- create_dir(path = "Output/Plot/WaterfallPlot")


# create the waterfall plot -----------------------------------------


# get the waterfall plot for down Hoxa9
waterfall <- getWaterfallPlot(tmp.res = list_menghan_table$`RNAseq_DEGs-Down_Hoxa9-top60.txt`,
                              genes = unique(c(my.dw.hoxa9, my.show.dw.hoxa9)),
                              ggtitle = "top 60 down-DEGs (Hoxa9 target)")
# save the waterfall plot in files
saveFigures(fileName = "waterfall_down_hoxa9", ggplot = waterfall, dirPlot = out_waterfall_dir, A4 = F)

# get the waterfall plot for up Hoxa9
waterfall <- getWaterfallPlot(tmp.res = list_menghan_table$`RNAseq_DEGs-Up_Hoxa9-top60.txt`,
                              genes = unique(c(my.up.hoxa9, my.show.up.hoxa9)),
                              ggtitle = "top 60 up-DEGs (Hoxa9 target)")
# save the waterfall plot in files
saveFigures(fileName = "waterfall_up_hoxa9", ggplot = waterfall, dirPlot = out_waterfall_dir, A4 = F)

# get the waterfall plot for down Meis1
waterfall <- getWaterfallPlot(tmp.res = list_menghan_table$`RNAseq_DEGs-Down_Meis1-top60.txt`,
                              genes = unique(c(my.dw.meis1, my.show.dw.meis1)),
                              ggtitle = "top 60 down-DEGs (Meis1 target)")
# save the waterfall plot in files
saveFigures(fileName = "waterfall_down_meis1", ggplot = waterfall, dirPlot = out_waterfall_dir, A4 = F)

# get the waterfall plot for up Meis1
waterfall <- getWaterfallPlot(tmp.res = list_menghan_table$`RNAseq_DEGs-Up_Meis1-top60.txt`,
                              genes = unique(c(my.up.meis1, my.show.up.meis1)),
                              ggtitle = "top 60 up-DEGs (Meis1 target)")
# save the waterfall plot in files
saveFigures(fileName = "waterfall_up_meis1", ggplot = waterfall, dirPlot = out_waterfall_dir, A4 = F)
