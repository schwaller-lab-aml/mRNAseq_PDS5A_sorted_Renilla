###### command line to perform the differential expression analysis for the Pds5a mRNAseq dataset based on sorted cells
# done by Jonathan Seguin, DBM, UKBB
# Tue Jul  2 11:27:34 2024
# use of EdgeR for the DEA analysis: https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/intro.html
#
# important, use the second version of the DEA


# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(edgeR)
library(xlsx)
library(readxl)
library(writexl)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(ggVennDiagram)
library(ggrepel)
library(openxlsx)
library(pathview)
library(MetaboSignal)



## load the functions -----------------------------------------
source("Src/DE_functions.R")

# create the ORA analysis function 
getORA <- function(dge_DEG, tmp_dir, mart, fits){
  
  if(nrow(dge_DEG) > 0){
    id_dge <- dge_DEG %>% dplyr::select(GENEID)
    
    # perform the ORA
    EnrichmentTerm_Analysis(common = id_dge$GENEID, outputDir = tmp_dir, mart = mart)
    
    # find the universe
    universe <- as.data.frame(topTags(fits[[name]], n = nrow(fits[[name]])))  %>% select(GENEID)
    
    # perform the ORA with Universe
    EnrichmentTerm_Analysis(common = id_dge$GENEID, outputDir = file.path(tmp_dir, "With_Universe"), mart = mart, universe = universe$GENEID)
    
    
  } else{
    print(paste0(date(), "no significant genes for ", name))
  }
  
}


# create the GSEA analysis function 
getGSEA <- function(dge_samples_name, mouse_genes, tmp_dir, name, list_dbs){
  
  if(!is.null(dge_samples_name)){
    if(nrow(dge_samples_name) > 0){
      
      # add entrezID information to genes
      genes_table <- merge(x = dge_samples_name$genes, y = mouse_genes[, 1:2], by.x = "GENEID", by.y = "ensembl_gene_id",sort = F)
      
      # change the colnames
      #colnames(genes_table)[4] = "ENTREZID"
      
      # remove the duplicates
      genes_table = genes_table[!duplicated(genes_table$GENEID), ]
      genes_table = genes_table[!duplicated(genes_table$ENTREZID), ]
      
      # select fits with known genes
      dge_samples_name_sel = dge_samples_name[rownames(dge_samples_name) %in% genes_table$GENEID, ]
      
      # replace genes information
      dge_samples_name_sel$genes <- merge(x = dge_samples_name_sel$genes, y = genes_table[, c(1,4)], by = "GENEID" ,sort = F)
      
      # perform the GO analysis
      GSEA_GO(fit = dge_samples_name_sel, path = tmp_dir, filename = paste0(name, "GSEA_GO.xlsx"))
      
      # perform the KEGG analysis
      GSEA_KEGG(fit = dge_samples_name_sel, path = tmp_dir, filename = paste0(name, "GSEA_KEGG.xlsx"))
      
      # perform the Msig analysis
      GSEA_hallmark(fit = dge_samples_name_sel, path = tmp_dir, 
                    filename =  paste0(name, "GSEA_Msig.xlsx"), list_dbs = list_dbs)
      
      
    }
  } 
  
  
}


# create the GSEAresult object from fgsea result 
# adapted from DOSE:::GSEA_fgsea function
getGSEAResult <- function(fgseaRes){
  
  # convert to the gseaResult object
  p.adj <- fgseaRes$padj
  qvalues <- DOSE:::calculate_qvalue(fgseaRes$pval)
  # Description <- TERM2NAME(fgseaRes$pathway, USER_DATA)
  Description <- fgseaRes$pathway
  params <- list(pvalueCutoff = 0.05,  exponent = 1, 
                 minGSSize = 1, maxGSSize = length(geneList_GSEA)-1)
  res <- data.frame(ID = Description, Description = Description, 
                    setSize = fgseaRes$size, enrichmentScore = fgseaRes$ES, 
                    NES = fgseaRes$NES, pvalue = fgseaRes$pval, p.adjust = p.adj, 
                    qvalue = qvalues, stringsAsFactors = FALSE)
  res <- res[!is.na(res$pvalue), ]
  #res <- res[res$pvalue <= pvalueCutoff, ]
  #res <- res[res$p.adjust <= pvalueCutoff, ]
  idx <- order(res$p.adjust, -abs(res$NES), decreasing = FALSE)
  res <- res[idx, ]
  if (nrow(res) == 0) {
    message("no term enriched found!")
    return(new("gseaResult", result = res, geneSets = custom_pathways, 
               geneList = geneList_GSEA, params = params, readable = FALSE))
  } else{
    row.names(res) <- res$ID
    observed_info <- lapply(custom_pathways[res$Description], function(gs) DOSE:::gseaScores(geneSet = gs, 
                                                                                             geneList = geneList_GSEA, exponent = 1))
    ledge <- DOSE:::leading_edge(observed_info)
    res$rank <- ledge$rank
    res$leading_edge <- ledge$leading_edge
    res$core_enrichment <- sapply(ledge$core_enrichment, paste0, 
                                  collapse = "/")
    gseaResult_custom <- new("gseaResult", result = res, geneSets = custom_pathways, geneList = geneList_GSEA, 
                             params = params, readable = FALSE)
    
    # return the object
    return(gseaResult_custom)
  }
  
  
  
}


# perform the GSEA analyses for the custom pathways
getGSEA_custom <- function(custom_pathways, geneList_GSEA, Dir_custom, name){
  
  # perform the GSEA analysis
  fgseaRes <- fgsea(pathways = custom_pathways, stats = geneList_GSEA,  nPermSimple = 5000)
  
  # get the corresponding gseaResult object
  gseaResult_custom <- getGSEAResult(fgseaRes = fgseaRes)
  
  # create the custom GSEA output dir
  plotDir_GSEA <- create_dir(path = file.path(Dir_custom, name))
  
  # plot the enrichment
  for(enrich in names(custom_pathways)){
    
    # message for the pathway analysis
    print(paste0(date(), ": Analysis of ", enrich, " in progress..."))
    
    # define the filename
    filename <- gsub(pattern = " ", replacement = "_", enrich)
    filename = paste0("GSEA_", filename, "_", name)
    
    # save the enrichment in the pdf
    saveFigures(fileName = filename, ggplot = plotEnrichment(custom_pathways[[enrich]], geneList_GSEA) + 
                  labs(title = enrich), dirPlot = plotDir_GSEA, A4 = T)
    
    # create the gseaplot2 figure
    gsea_plot2 <- gseaplot2(gseaResult_custom, geneSetID = enrich, title = enrich)
    
    # save the figure in files
    saveFigures(fileName = paste0("gseaplot2_", filename), ggplot = gsea_plot2, 
                dirPlot = plotDir_GSEA, A4 = T)
    
    print(paste0(date(), ": Analysis of ", enrich, " done."))
    
    
  }
  
  # save the fGSEA results in excel file
  write_xlsx(fgseaRes, path = file.path(plotDir_GSEA, paste0("GSEA_custom_result_", name, ".xlsx")))
  
  # return the fGSEA result 
  return(fgseaRes)
}

# create GSEAplot2 for the Federica's paper
saveGseaPlot2_paper <- function(gseaResult_custom, geneSetID, Dir_custom){
  
  # update the theme
  updated_theme <- theme(plot.title = element_text(hjust = 0.2, size = 30),
                         axis.title = element_text(size = 22),
                         axis.text = element_text(size = 20))
  
  # create the plot
  plot <- gseaplot2(x = gseaResult_custom, geneSetID = geneSetID, title = geneSetID)
  
  # update the plot
  plot[[1]] = plot[[1]] + updated_theme
  plot[[3]] = plot[[3]] + updated_theme
  
  # save the plot in the files
  saveFigures(fileName = paste0("gseaplot2_GSEA_", gsub(pattern = " ", replacement = "_", geneSetID), "_paper_fig"),
              ggplot = plot, dirPlot = Dir_custom, A4 = T)
  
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


## create the object -----------------------------------------

# create the output directory
out_dir <- create_dir("Output/DEA")

# create the output directory for the plot
out_dir_plot <- create_dir("Output/DEA/Plot")

# create the output directory for the RDS file
out_dir_rds <- create_dir("Output/DEA/Rds")

# load the dgeList object
dge <- readRDS(file = "../Snakemake/results/ensdb102_dgel.rds")

# get mouse gene information
mouse_genes <- getMouseGene()

# Palette with 20 colors (+black and white) that do not conflict so much, adapted from https://sashat.me/2017/01/11/list-of-20-simple-distinct-colors/
myPalette2 <-  c('#e6194b', '#4363d8', '#3cb44b', '#984EA3', '#f58231', '#ffe119', '#F781BF', '#808080', '#98BFDB', '#bcf60c', '#008080', '#e6beff', '#E5C494', '#000075', '#CD00CD', '#aaffc3', '#808000', '#9a6324', '#fffac8', '#800000', '#000000', '#ffffff')

# initialize the mart object
mart <- biomaRt::useMart(biomart = "ENSEMBL_MART_ENSEMBL",
                         dataset = "mmusculus_gene_ensembl")

# select the gene names
master_list_Crispr <- c("Baz1a", "Cd300lb", "Cd37", "Cd63", "Chd9", "Cnbp", "Dgkg",
                        "Dsp", "Epha7", "Erlin1", "Esco2", "Fgr", "Gas7", "Gfi1",
                        "Hipk3", "Hoxa9", "Hpgd", "Igf2bp3", "Inppl1", 
                        "Meis1", "Nipbl", "Nrg4", "Nxt2", "Olfm4", "Pbx3", "Pde3b",
                        "Pds5a", "Pecam1", "Rev1", "Rnf220", "Sgk3", "Sh3kbp1", 
                        "Slc38a1", "Tln1", "Tm7sf3", "Tsc22d2", "Vcam1")


# prepare the DGEList object -----------------------------------------

# display the density plots
dt_density <- stack(as.data.frame(dge$counts))
density_plot <- ggplot(dt_density, aes(x = log(values), colour = ind)) + 
  geom_density() + theme_bw()
saveFigures(fileName = "density_beforeFiltering", ggplot = density_plot, 
            dirPlot = out_dir_plot, A4 = T)

# create a new dge list to have the group for the comparisons
dge2 <- DGEList(counts = dge$counts, samples = dge$samples, genes = dge$genes, group = dge$samples$SampleGroup)
dge2$samples = dge2$samples[, !grepl(pattern = ".1", colnames(dge2$samples), fixed = T)]

# filter the genes based on the 10 reads
keep <- rowSums(dge2$counts) > 10

# display the density plots
dt_density <- stack(as.data.frame(dge$counts)[keep,])
density_plot <- ggplot(dt_density, aes(x = log(values), colour = ind)) + 
  geom_density() + theme_bw()
saveFigures(fileName = "density_Filtering_10reads", ggplot = density_plot, 
            dirPlot = out_dir_plot, A4 = T)

# filter the genes
keep_filter <- filterByExpr(dge2)

# display the density plots
dt_density <- stack(as.data.frame(dge$counts)[keep_filter,])
density_plot <- ggplot(dt_density, aes(x = log(values), colour = ind)) + 
  geom_density() + theme_bw()
saveFigures(fileName = "density_Filtering_EdgeRfunction", ggplot = density_plot, 
            dirPlot = out_dir_plot, A4 = T)


# filter the genes based on the filtering function
dge2 <- dge2[keep_filter, ]

# check the genes in the dge2 object
table(dge2$genes$GENEID %in% c(mouse_genes$ensembl_gene_id[mouse_genes$external_gene_name %in% c("Hoxa9", "Meis1", "Pds5a", "Pbx3")], "MLL-AF9"))
# FALSE  TRUE 
# 16593     4 

# perform the normalization
dge2 <- normLibSizes(dge2)



# perform the data exploration -----------------------------------------

# calculate the logCpm
log2cpm <- cpm(dge2, log = T, prior.count = 8)
png(file.path(out_dir_plot, "densities.png"))
plotDensities(log2cpm, legend = "topright")
abline(v=2)
dev.off()

# perform the PCA
savePCA(dge2, plotDir = out_dir_plot)
savePCA(dge2, plotDir = out_dir_plot, theme_bw = T, extensionName = "_paper")

# perform the PCA based on density cutoff
savePCA(dge2[rowSums(log2cpm > 1) >= 2,], plotDir = out_dir_plot, extensionName = "_log2cpm")



# Perform the differential expression analysis ----------------------------

# create the model matrix
moma <- model.matrix(~ 0 + SampleGroup, data=dge2$samples) # ~ 0 + SampleGroup
colnames(moma) <- sub("SampleGroup", "", colnames(moma))

## filtering of lowly expressed genes                                                                                       
## based on the figures plotDensity above                                                                                               
#dge2 <- dge2[rowSums(log2cpm > 1) >= 2,]                                                                                     
dge2$samples$lib.size <- colSums(dge2$counts)                                                                                 
dge2 <- calcNormFactors(dge2)                                                                                                
dge2 <- estimateDisp(dge2, design=moma)   
saveRDS(dge2, file= file.path(out_dir_rds,"EnsemblGenes.DGEList.filtered.rds"))  

# estimating the dispersion
dge2$common.dispersion
png(file.path(out_dir_plot, "plotBCV_dispersion.png"))
plotBCV(dge2)
dev.off()


# prepare the contrasts
contrasts.matrix <- makeContrasts(
  
  # Pds5a comparison
  Pds5avsRenilla = PDS5A_KO - Renilla_KO,
  
  # save the levels
  levels = moma
)

# save the contrast 
saveRDS(contrasts.matrix, file = "Output/DEA/Rds/contrasts.matrix_v2.rds")


## based on exact test ----------------------------

# perform the exact test
et <- exactTest(dge2)

# create the output for the exact test 
out_dir_ET <- create_dir(path = file.path(out_dir, "ET"))

# get the result of the comparison
et_res <- as.data.frame(topTags(et, n = nrow(et)))

# invert the FC 
et_res$logFC = 0 - et_res$logFC

# save the result in one excel file
write_xlsx(list("all" = et_res, 
                "FDR <= 5%" = et_res[et_res$FDR <= 0.05, ]), 
           path = file.path(out_dir_ET, "DEG_ET_PDS5AvsRenilla.xlsx"))


## based on glm test ----------------------------

# calculate the fit
fit <- glmQLFit(dge2, design = moma)

# save the fit 
saveRDS(fit, file = "Output/DEA/Rds/fit_glmQLFit_v2.rds")

# create the pdf 
pdf(file.path(out_dir_plot, "DE_analysis_glmQLFit_DEA.pdf"), width = 6, height = 6)

# prepare the variable
decideTestsDGE_glmQLFit = NULL
fits <- list()
for (i in 1:ncol(contrasts.matrix)) {
  
  # select the contrasts
  contr.name <- colnames(contrasts.matrix)[i]
  message("   Working on ... ", contr.name)
  ## Subset samples
  #dge.temp <- dge[, dge$samples$group %in% names(which(contrasts.matrix[,i] != 0))]
  
  ## Redo TMM normalization
  #dge.temp <- calcNormFactors(dge.temp) 
  ## After TMM normalization
  #log2cpm.temp <- edgeR::cpm(dge.temp, log=TRUE, normalized.lib.sizes=TRUE)
  
  # perform the differential expression test
  qlf <- glmQLFTest(fit, contrast = contrasts.matrix[, contr.name])
  
  # plot the MD
  plotMD(qlf)
  
  
  # DE genes
  print(table(de <- decideTestsDGE(qlf)))
  decideT =  table(de <- decideTestsDGE(qlf))
  
  if (length(decideT)!= 3) {
    if ('-1'%in%names(decideT)==F) {
      decideT['-1'] = 0
      
    } 
    
    if ('1'%in%names(decideT)==F) {
      decideT['1'] = 0
    } 
    
    decideT = decideT[c('-1','0','1')]
    
  }
  
  decideTestsDGE_glmQLFit = rbind(decideTestsDGE_glmQLFit, decideT)
  
  
  ## MA plot
  detags <- rownames(dge)[as.logical(de)]
  plotSmear(qlf, de.tags=detags, main=contr.name)
  abline(h=c(-1, 1), col=myPalette2[2])
  
  ## add results to list
  fits[[contr.name]] <- qlf
  rm(qlf)
  
  ## add info needed by Shiny app
  fits[[contr.name]]$contrasts <- contrasts.matrix[names(which(contrasts.matrix[,i] != 0)), i, drop=FALSE]
  
}
dev.off()

# save the fits
# Save for shiny-app
saveRDS(fits, file=file.path(out_dir_rds, "edgeR_fits_results_DEA_2.rds"))


# perform the pathway analysis -------------------------------------------------

# load the fits
fits <- readRDS(file = "Output/DEA/Rds/edgeR_fits_results_DEA_2.rds")


## perform the GSEA -------------------------------------------------

# perform the GSEA analysis
outDir_GSEA <- create_dir(file.path(out_dir, "GSEA2"))

# create the list of dbs
list_dbs <- paste0("Mm.", c("H", paste0("c", 2:7)))

# save the DEG in excel files
for(name in names(fits)){
  
  # print the message
  print(paste0(date(), ": start GSEA for ", name))
  
  # create the tmp directory
  tmp_dir <- create_dir(file.path(outDir_GSEA, name))
  
  # select the dge_samples_list
  dge_samples_name <- fits[[name]]
  
  # do the GSEA analysis
  getGSEA(dge_samples_name = dge_samples_name, mouse_genes = mouse_genes,
          tmp_dir = tmp_dir, name = name, list_dbs = list_dbs)
  
  #GSEA_hallmark(fit = dge_samples_name, list_dbs = list_dbs, filename = , path = tmp_dir)
  
  # remove genes with unknown associated proteins (names starting with Gm) 
  kept_genes <- mouse_genes$ensembl_gene_id[grep(pattern = "^Gm", mouse_genes$external_gene_name, invert = T)]
  dge_samples_name = dge_samples_name[rownames(dge_samples_name) %in% kept_genes, ]
  
  # update the tmp_dir
  tmp_dir = paste0(tmp_dir, "_wo_Gm_genes")
  
  # do the GSEA analysis
  getGSEA(dge_samples_name = dge_samples_name, mouse_genes = mouse_genes,
          tmp_dir = tmp_dir, name = name, list_dbs = list_dbs)
  
  print(paste0(date(), ": end GSEA for ", name))
}


## perform the ORA -------------------------------------------------

# create the ORA pathways
outDir_ORA <- create_dir(file.path(out_dir, "ORA"))

# save the DEG in excel files
for(name in names(fits)){
  
  # print the message
  print(paste0(date(), ": start ORA for ", name))
  
  # create the tmp directory
  tmp_dir <- create_dir(file.path(outDir_ORA, name))
  
  
  # select the DEG ensembl ID
  dge_DEG <- as.data.frame(topTags(fits[[name]], n = nrow(fits[[name]]), p.value = 0.05))
  
  # perform the ORA
  getORA(dge_DEG = dge_DEG, tmp_dir = tmp_dir, mart = mart, fits = fits)
  
  # perform for the Down genes
  down_dge_DEG <- dge_DEG[dge_DEG$logFC < 0, ]  
  getORA(dge_DEG = down_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Down")), mart = mart, fits = fits)
  
  # perform for the Up genes
  up_dge_DEG <- dge_DEG[dge_DEG$logFC > 0, ]  
  getORA(dge_DEG = up_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Up")), mart = mart, fits = fits)
  
  
  # remove genes with unknown associated proteins (names starting with Gm)
  kept_genes <- mouse_genes$ensembl_gene_id[grep(pattern = "^Gm", mouse_genes$external_gene_name, invert = T)]
  dge_DEG = dge_DEG[dge_DEG$GENEID %in% kept_genes, ]
  
  
  # update the tmp_dir
  tmp_dir = paste0(tmp_dir, "_wo_Gm_genes")
  
  # perform the ORA
  getORA(dge_DEG = dge_DEG, tmp_dir = tmp_dir, mart = mart, fits = fits)
  
  # perform for the Down genes
  down_dge_DEG <- dge_DEG[dge_DEG$logFC < 0, ]  
  getORA(dge_DEG = down_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Down")), mart = mart, fits = fits)
  
  # perform for the Up genes
  up_dge_DEG <- dge_DEG[dge_DEG$logFC > 0, ]  
  getORA(dge_DEG = up_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Up")), mart = mart, fits = fits)
  
  # print the message
  print(paste0(date(), ": end ORA for ", name))
  
}   





## perform the GSEA with Camera -------------------------------------------------
# source https://github.com/Ariwor/RNA-seq-edgeR-CAMERA/blob/master/DEA_edgeR_CAMERA.Rmd
# main source: https://bioconductor.org/packages/release/workflows/vignettes/RNAseq123/inst/doc/limmaWorkflow.html#gene-set-testing-with-camera

# create the index for the C5 Gene Set 
index_DEA <- ids2indices(Mm.c5, id=dge2$genes$ENTREZID)

# Additional preparation
# create the voom result
v_dge2 <- voom(dge2)

# Store statistically significant genes by p-value (can also do by logFC with the argument sort.by = "logFC")
#DEG_Pds5avsRenilla <- topTags(fits$Pds5avsRenilla, n=nrow(fits$Pds5avsRenilla), p.value = 0.05)
#entrez_ids_DEG_Pds5avsRenilla <- na.omit(DEG_Pds5avsRenilla$table$ENTREZID)
#DEG_Pds5avsRenilla_count_matrix <- matrix(nrow=length(entrez_ids_DEG_Pds5avsRenilla),ncol=ncol(log2cpm))

#for(i in 1:length(entrez_ids_DEG_Pds5avsRenilla)){
#  DEG_Pds5avsRenilla_count_matrix[i,] <- log2cpm[which(rownames(log2cpm)==entrez_ids_pval_lrt_1[i]),]
#}
#rownames(DEA_1_2_count_matrix) <- DEA_1_2_pval_lrt_1$table$SYMBOL
#colnames(DEA_1_2_count_matrix) <- headers_heatmap_new

# Use CAMERA
cam_result <- camera(y = v_dge2, index_DEA)
cam_result$pathway = rownames(cam_result)

# create the output directory for the Camera result
outDir_CAMERA <- create_dir(file.path(out_dir, "CAMERA"))

# save the result in excel files
write_xlsx(list("all" = cam_result, 
                "FDR <= 5%" = cam_result[cam_result$FDR <= 0.05, ]), 
           path = file.path(outDir_CAMERA, "CAMERA_result.xlsx"))


## prepare the custom GSEA -------------------------------------------------

### prepare the custom GSEA from first list of paper -------------------------------------------------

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


# add the list of target gene from Ferraro's poster
Ferraro_MYC_target <- read_xlsx(path = "External_Data/Ferraro_poster_2026/SF-9-Mouse_Human_MYC_AML_signature.xlsx", sheet = 1, col_names = T)
Ferraro_MYC_target_human <- Ferraro_MYC_target$Human
Ferraro_MYC_target_human = sapply(Ferraro_MYC_target_human, function(x) strsplit(x, split = " (", fixed = T)[[1]][1])
Ferraro_MYC_target_human = na.omit(Ferraro_MYC_target_human)
Ferraro_MYC_target_human = as.vector(Ferraro_MYC_target_human)

# convert to ensID genes
Ferraro_MYC_target_human_ensID <- unique(ortho$mmusculus_homolog_ensembl_gene[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(unique(Ferraro_MYC_target_human))])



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
                        "BM-MSC iBRD4 up" = BM_MSC_iBRD4_up_mmEnsID,
                        "Ferraro MYC" = Ferraro_MYC_target_human_ensID
)


### perform the custom GSEA -------------------------------------------------

# create the output directory for the custom GSEA
Dir_custom <- create_dir(path = "Output/DEA/GSEA_custom_v2") # based on GSEA formula
Dir_custom_DEG <- create_dir(path = "Output/DEA/GSEA_custom_v2_onlyDEG") # based on GSEA formula

# create the list of genes for GSEA
rank_val = fits$Pds5avsRenilla$table$logFC / abs(fits$Pds5avsRenilla$table$logFC) * -log10(fits$Pds5avsRenilla$table$PValue)
id_sort = order(rank_val, decreasing = T) #id_sort = order(fits[[name]]$table$logFC, decreasing = T)
table_GSEA = fits[[name]]$table[id_sort,]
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
               "Slany Meis1 repressed", "Slany Hoxa9 activated", "Ferraro MYC")
sapply(list_path, function(x)saveGseaPlot2_paper(gseaResult_custom, geneSetID = x, Dir_custom = create_dir(path = "Tmp")))





# select DEGs
DEGs_Pds5avsrenilla <- topTags(fits$Pds5avsRenilla, n = nrow(fits$Pds5avsRenilla), p.value = 0.05)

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
  


# export the DEG in one excel file -------------------------------------------------


# save the DEG in excel files
for(name in names(fits)){
  
  # print the message
  print(paste0(date(), ": output for ", name))
  
  # create the tmp_dir
  tmp_dir <- create_dir(file.path(out_dir, name))
  
  # select the dge_list
  dge_name <- fits[[name]]
  
  # select the toptags
  dge_DEG <- as.data.frame(topTags(dge_name, n = nrow(dge_name)))
  
  # add gene symbol information
  dge_DEG <- merge(x = dge_DEG, y = mouse_genes, by.x = "GENEID", by.y = "ensembl_gene_id", all.x = T, sort = F)
  
  # count the DEG down or up
  write_xlsx(list("all" = dge_DEG, 
                   "FDR <= 5%" = dge_DEG[dge_DEG$FDR <= 0.05, ]), 
              path = file.path(tmp_dir, paste0("DEGs_", name, ".xlsx"))) # done with filtered genes by function filterByExpr
  #write_xlsx(list("all" = dge_DEG, 
   #               "FDR <= 5%" = dge_DEG[dge_DEG$FDR <= 0.05, ]), 
    #         path = file.path(tmp_dir, paste0("DEGs_", name, "_2.xlsx"))) # done by filtering for dge2[rowSums(log2cpm > 1) >= 2,]
  
}





# comparison with the first RNAseq -------------------------------------------------

# create the output directory
out_dir_comp <- create_dir(path = file.path(out_dir, "Comparison_DEG"))

# read the RNAseq tables
list_RNAseq <- read_xlsx(path = "/Users/Jonathan/Documents/Jurg_team/Federica/mRNAseq_Pds5a_Renilla_2023/mRNAseq_PDS5a_experiment/Output/DEA/Result_removedSamples/Pds5avsRenilla_D3/DEGs_Pds5avsRenilla_D3.xlsx", sheet = 1)
list_RNAseq_sorted <- read_xlsx(path = "/Users/Jonathan/Documents/Jurg_team/Federica/28062024_mRNAseq_sorted_Pds5a_Renilla/mRNAseq_PDS5A_sorted_Renilla/Output/DEA/Pds5avsRenilla/DEGs_Pds5avsRenilla.xlsx", sheet = 1)
list_RNAseq_sorted_2 <- read_xlsx(path = "/Users/Jonathan/Documents/Jurg_team/Federica/28062024_mRNAseq_sorted_Pds5a_Renilla/mRNAseq_PDS5A_sorted_Renilla/Output/DEA/Pds5avsRenilla/DEGs_Pds5avsRenilla_2.xlsx", sheet = 1) # must use this one

# comparison for the RNAseq
inter_RNAseq <- intersect(list_RNAseq_sorted$SYMBOL[list_RNAseq_sorted$FDR <= 0.05], list_RNAseq_sorted_2$SYMBOL[list_RNAseq_sorted_2$FDR <= 0.05])

# draw the corresponding Venn diagram to compare with the Mouse
draw_VennDiagram(x = list(toupper(list_RNAseq_sorted$SYMBOL[list_RNAseq_sorted$FDR <= 0.05]),
                          toupper(list_RNAseq_sorted_2$SYMBOL[list_RNAseq_sorted_2$FDR <= 0.05])), 
                 category = c("DEG1_sorted", "DEG2_sorted"), 
                 filename = file.path(out_dir_comp, "VennDiagram_common_DEG_sortedCells.png"),
                 color = c("#0f9732", "#cf0606"))


draw_VennDiagram(x = list(na.omit(toupper(list_RNAseq$external_gene_name[list_RNAseq$FDR <= 0.05])),
                          na.omit(toupper(list_RNAseq_sorted_2$SYMBOL[list_RNAseq_sorted_2$FDR <= 0.05]))), 
                 category = c("DEG_unsorted", "DEG2_sorted"), 
                 filename = file.path(out_dir_comp, "VennDiagram_common_DEG_unsort_sort2.png"),
                 color = c("#0f9732", "#cf0606"))


draw_VennDiagram(x = list(na.omit(toupper(list_RNAseq$external_gene_name[list_RNAseq$FDR <= 0.05])),
                          na.omit(toupper(list_RNAseq_sorted$SYMBOL[list_RNAseq_sorted$FDR <= 0.05]))), 
                 category = c("DEG_unsorted", "DEG1_sorted"), 
                 filename = file.path(out_dir_comp, "VennDiagram_common_DEG_unsort_sort1.png"),
                 color = c("#0f9732", "#cf0606"))


# create the volcanoplot
volc <- getVolcanoplot(fits$Pds5avsRenilla)
saveFigures(fileName = "volcanoplot_Pds5avsRenilla", ggplot = volc, dirPlot = "Output/DEA/Plot/", A4 = T)

# create the volcanoplot based on the final crispr-cas9 list
volc <- getVolcanoplot(fits$Pds5avsRenilla, genes = master_list_Crispr)
saveFigures(fileName = "volcanoplot_final_crisprList_Pds5avsRenilla", ggplot = volc, dirPlot = "Output/DEA/Plot/", A4 = T)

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




## create the volcanoplot for the unsorted RNAseq dataset -------------------------------------------------

# load the fits for the unsorted dataset
fits_unsorted_onlyDay3 <- readRDS(file = "/Users/Jonathan/Documents/Jurg_team/Federica/mRNAseq_Pds5a_Renilla_2023/mRNAseq_PDS5a_experiment/Output/DEA/Only_day3/Rds/edgeR_fits_results_DEA.rds")

# convert as data.frame
dt_fits_uns_D3 <- as.data.frame(topTags(fits_unsorted_onlyDay3$Pds5avsRenilla_D3, 
                                        n = nrow(fits_unsorted_onlyDay3$Pds5avsRenilla_D3)))

# add SYMBOL columns to the genes table
dt_fits_uns_D3 = merge(x = dt_fits_uns_D3, y = mouse_genes[, c(1,3)], 
                       by.x = "ID", by.y = "ensembl_gene_id", sort = F)

# change the colnames
colnames(dt_fits_uns_D3)[9] = "SYMBOL"

# update the volcanoplot
volc <- getVolcanoplot(dt_fits_uns_D3, genes = c("Hoxa9", "Meis1", "Pds5a", "Pbx3", "KMT2A-MLLT3", "Pds5b"), title = "PDS5A vs Renilla")
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5avsRenilla_uns_3Days_2", ggplot = volc, dirPlot = "Output/DEA/Plot/")


# create heatmap for DEG against the Slany's list -------------------------------------------------


## load the gene lists -------------------------------------------------

# extract the DEGs
DEG_Pds5a_day3 <- topTags(fits$Pds5avsRenilla, n = nrow(fits$Pds5avsRenilla), p.value = 0.05)

# create the output directory for the heatmap
outdir_heatmap <- create_dir(path = "Output/DEA/Plot/Heatmap")

# Athimed's function to change the gene name of interest as bold
make_bold_names <- function(mat, rc_fun, rc_names) {
  bold_names <- rc_fun(mat)
  ids <- rc_names %>% match(rc_fun(mat))
  ids %>%
    walk(
      function(i)
        bold_names[i] <<-
        bquote(bold(.(rc_fun(mat)[i]))) %>%
        as.expression()
    )
  bold_names
}

# function to get the heatmap
getHeatmap <- function(cpm_table, list_genes, sampleCol = NA, fontsize_row = 6, genes = ""){
  
  
  # convert the list_genes to the ensembl_id
  list_genes = mouse_genes$ensembl_gene_id[toupper(mouse_genes$external_gene_name) %in% list_genes]
  
  # check if all genes are in the cpm_table
  list_genes = list_genes[list_genes %in% rownames(cpm_table)]
  
  # create the subtable
  subtable <- cpm_table[list_genes, ]
  
  # change the gene names (use symbol names)
  tmp_genes <- mouse_genes %>% dplyr::filter(ensembl_gene_id %in% rownames(subtable)) %>% dplyr::select(ensembl_gene_id,external_gene_name) %>% distinct
  rownames(tmp_genes) = tmp_genes$ensembl_gene_id
  tmp_genes <- tmp_genes[rownames(subtable), ] 
  rownames(subtable) = tmp_genes$external_gene_name
  # removed duplicated genes
  subtable = subtable[!duplicated(rownames(subtable)),]

  # source from https://github.com/Madrak1984/scrnaseq_amandine_d10_d60_remapping_starsolo/blob/main/Src/Athimed_code/LSC_GMP_figures.R
  # line 592
  # draw the heatmap
  heatmap <- pheatmap::pheatmap(subtable, 
                                scale = "row",
                                color=colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100),
                                border_color= 'white',
                                fontsize_row=fontsize_row,
                                cellheight=10,
                                cellwidth=10,
                                annotation_col = sampleCol,
                                labels_row = make_bold_names(subtable, rownames, genes))
  
  
  # return the heatmap
  return(heatmap)
  
}

# create the gene list of interest
genes_hiC <- c("Hoxa9", "Hoxa10", "Meis1", "Pax5", "Pbx3", "Hoxa1", "Hoxa2", 
               "Pbx2", "Erg", "Spi", "Jun", "Nfil3", "Cebpa", "Gata1", "Gata2", 
               "Ctcf", "Myb", "Runx1", "Runx2", "Mef2c", "Myc", "Flt3", "Npm1")


# select the DEGs in common wth HOXA9_activated and MEIS1_induced
list_Hoxa9_act_DEG <- intersect(toupper(DEG_Pds5a_day3$table$SYMBOL), toupper(hoxa9_activated$gene_short_name))
list_Meis1_ind_DEG <- intersect(toupper(DEG_Pds5a_day3$table$SYMBOL), toupper(Meis1_induced$...5))
list_Meis1_Hoxa9_DEG <- intersect(list_Hoxa9_act_DEG, list_Meis1_ind_DEG)
list_Hoxa9_rep_DEG <- intersect(toupper(DEG_Pds5a_day3$table$SYMBOL), toupper(hoxa9_repressed$gene_short_name))
list_Meis1_rep_DEG <- intersect(toupper(DEG_Pds5a_day3$table$SYMBOL), toupper(Meis1_repressed$...5))
list_Meis1_Hoxa9_rep_DEG <- intersect(list_Hoxa9_rep_DEG, list_Meis1_rep_DEG)

# create the sampleCol
sampleCol <- dge2$samples %>% select(group)
sampleCol$group = sapply(as.vector(sampleCol$group), function(x)strsplit(x, split = "_")[[1]][1])
#sampleCol$group = rep(c("1.sgPDS5A", "2.sgRenilla"), each = 3)

# create the table for the cpm
cpm_table <- cpm(dge2)

# create the table for the rpkm
rpkm_table <- rpkm(dge2)

# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_Meis1.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_Hoxa9_DEG, sampleCol = sampleCol, genes = genes_hiC)
dev.off()

# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_activated.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Hoxa9_act_DEG, sampleCol = sampleCol, fontsize_row = 1, genes = genes_hiC)
dev.off()


# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Meis1_induced.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_ind_DEG, sampleCol = sampleCol, fontsize_row = 3, genes = genes_hiC)
dev.off()


# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_Meis1_rep.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_Hoxa9_rep_DEG, sampleCol = sampleCol, fontsize_row = 10, genes = genes_hiC)
dev.off()

# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_repressed.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Hoxa9_rep_DEG, sampleCol = sampleCol, fontsize_row = 1, genes = genes_hiC)
dev.off()


# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Meis1_repressed.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_rep_DEG, sampleCol = sampleCol, fontsize_row = 9, genes = genes_hiC)
dev.off()



# new genes list for the heatmap
# provided by Menghan 
# see the email form the 5 november 2024, gene list in the excel file named candidates_downDEGs.xlsx
updates_genes <- c("Snhg8", "Rps4x", "Tfap4", "Npm1", "Mrpl38","Chchd4", "Nsun2", "Acy1",
           "Set", "Ntmt1", "Pwp2", "Myc", "Flt3", "Rasa4", "Ppargc1b", "Dtd1",
           "Calr3", "Neurl2", "Epha2", "Bzw2", "Asrgl1", "Dars2", 
           "Ccnd1", "Acat3", "Mif", "Ass1", "Suclg2", 
           "Pomt1", "Mtfp1", "Npm3",  "Gcat", "Atp23", "Ybx3", "Pbk",
           "Trub1")
updates_genes <- unique(updates_genes)

# second list for the heatmap
Ctrl_genes <- c("Meis1", "Hoxa9", "Pds5a", "Pds5b", "Pbx3", "Flt3", "Myc")

# save the heatmap for the poster
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_poster.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = toupper(updates_genes), 
           sampleCol = sampleCol, genes = genes_hiC, fontsize_row = 12)
dev.off()
getHeatmap(cpm_table = cpm_table, list_genes = toupper(updates_genes), 
           genes = genes_hiC, fontsize_row = 12)


# save the heatmap for the poster
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_poster_rpkm.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = rpkm_table, list_genes = toupper(updates_genes), 
           sampleCol = sampleCol, genes = genes_hiC, fontsize_row = 12)
dev.off()


# save the heatmap for the poster
pdf(file = file.path(outdir_heatmap, "Heatmap_DEG_poster_ctrl_genes.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = toupper(Ctrl_genes), 
           sampleCol = sampleCol, fontsize_row = 12)
dev.off()



# selection of top 40 down genes in Slany's lists (MMEIS1 and HOXA9)
common_Meis1_Hoxa9_Slany <- intersect(c(Meis1_induced_ensID, Meis1_repressed_ensID),
                                      c(hoxa9_activated_ensID, hoxa9_repressed_ensID))

# get the ranked list of down genes based on FDR
DEG_fits_sorted <- as.data.frame(topTags(fits_sorted$Pds5avsRenilla, n = nrow(fits_sorted$Pds5avsRenilla), p.value = 0.05, sort.by ="PValue"))

# select only down DEG
DEG_fits_sorted_down <- DEG_fits_sorted %>% dplyr::filter(logFC < 0)

# select down gene list with Slany lists
DEG_fits_sorted_down_Slany <- DEG_fits_sorted_down[DEG_fits_sorted_down$GENEID %in% common_Meis1_Hoxa9_Slany,]

# select gene list with Slany list
DEG_fits_sorted_Slany <- DEG_fits_sorted[DEG_fits_sorted$GENEID %in% common_Meis1_Hoxa9_Slany,]


# save the heatmap for the paper
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_paper.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = toupper(DEG_fits_sorted_down_Slany$SYMBOL[1:40]), 
           sampleCol = sampleCol, genes = genes_hiC, fontsize_row = 12)
dev.off()
getHeatmap(cpm_table = cpm_table, list_genes = toupper(updates_genes), 
           genes = genes_hiC, fontsize_row = 12)



# select the table for the excel files
genes_Pds5a_day3 <- as.data.frame(topTags(fits$Pds5avsRenilla, n = nrow(fits$Pds5avsRenilla)))

# add information from the Slany's pathways
genes_Pds5a_day3$Slany_Hoxa9_act <- genes_Pds5a_day3$GENEID %in% Slany_Hoxa9_act$ensembl_gene_id
genes_Pds5a_day3$Slany_Hoxa9_rep <- genes_Pds5a_day3$GENEID %in% Slany_Hoxa9_rep$ensembl_gene_id
genes_Pds5a_day3$Slany_Meis1_ind <- genes_Pds5a_day3$GENEID %in% Slany_Meis1_ind$ensembl_gene_id
genes_Pds5a_day3$Slany_Meis1_rep <- genes_Pds5a_day3$GENEID %in% Slany_Meis1_rep$ensembl_gene_id


# create the list to save the table for the excel files
selected_table <- genes_Pds5a_day3[toupper(genes_Pds5a_day3$SYMBOL) %in% toupper(updates_genes), ]
list_sel_genes <- list("all_genes" = genes_Pds5a_day3,
                       "sel_genes" = selected_table)

# export in excel files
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
writeData(wb, sheet = sheet, x = list_sel_genes$all_genes, headerStyle = header_st)

# add format
conditionalFormatting(wb, 
                      sheet = sheet, 
                      cols = 2:(ncol(list_sel_genes$all_genes)),
                      rows = 2:(nrow(list_sel_genes$all_genes)+1),
                      type = "contains",
                      rule = "TRUE", 
                      style = trueStyle)

## create the sheet for the Up-Up DEGs
sheet = "selected genes"
addWorksheet(wb, sheet)

# write the data in the excel file
writeData(wb, sheet = sheet, x = list_sel_genes$sel_genes, headerStyle = header_st)

# add format
conditionalFormatting(wb, 
                      sheet = sheet, 
                      cols = 2:(ncol(list_sel_genes$sel_genes)),
                      rows = 2:(nrow(list_sel_genes$sel_genes)+1),
                      type = "contains",
                      rule = "TRUE", 
                      style = trueStyle)

# save in the excel file
openxlsx::saveWorkbook(wb, file = file.path(outdir_heatmap, "list_selected_genes_paper_fig4D_scRNAseq_pathways.xlsx"), overwrite = T)



### create the heatmap for the unsorted 3D dataset -------------------------------------------------

# load the dge file from the unsorted 3D dataset
dge_onlyDay3 <- readRDS(file = "/Users/Jonathan/Documents/Jurg_team/Federica/mRNAseq_Pds5a_Renilla_2023/mRNAseq_PDS5a_experiment/Output/DEA/Only_day3/Rds/EnsemblGenes_removedSamples.DGEList.filtered.rds")

# create the table for the cpm
cpm_table_D3_uns <- cpm(dge_onlyDay3)

# create the sampleCol object
sampleCol_uns_3D <- dge_onlyDay3$samples %>% select(group)
sampleCol_uns_3D$group = sapply(as.vector(sampleCol$group), function(x)strsplit(x, split = "_")[[1]][1])

# save the heatmap for the poster
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_poster_uns_3D.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table_D3_uns, list_genes = toupper(updates_genes), 
           sampleCol = sampleCol_uns_3D, genes = genes_hiC, fontsize_row = 12)
dev.off()

# save the heatmap for the poster
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_poster_uns_3D_Ctrl.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table_D3_uns, list_genes = toupper(Ctrl_genes), 
           sampleCol = sampleCol_uns_3D, fontsize_row = 12)
dev.off()



# create the data frame to save all information -------------------------------------------------

# select all genes
all_genes <- unique(list_RNAseq$GENEID, list_RNAseq_sorted_2$GENEID)

# create the data.frame
dt_genes_result <- data.frame("Genes" = all_genes, 
                              "RN2" = F,
                              "HA_HOXA9_RN2" = F)

# update the count for the dt_genes_result
dt_genes_result$RN2[dt_genes_result$Genes %in% list_RNAseq$GENEID[list_RNAseq$FDR <= 0.05 & list_RNAseq$logFC > 0]] = "Up"
dt_genes_result$RN2[dt_genes_result$Genes %in% list_RNAseq$GENEID[list_RNAseq$FDR <= 0.05 & list_RNAseq$logFC < 0]] = "Down"
dt_genes_result$HA_HOXA9_RN2[dt_genes_result$Genes %in% list_RNAseq_sorted_2$GENEID[list_RNAseq_sorted_2$FDR <= 0.05 & list_RNAseq_sorted_2$logFC > 0]] = "Up"
dt_genes_result$HA_HOXA9_RN2[dt_genes_result$Genes %in% list_RNAseq_sorted_2$GENEID[list_RNAseq_sorted_2$FDR <= 0.05 & list_RNAseq_sorted_2$logFC < 0]] = "Down"

# add the results from the pathways
dt_genes_result$Meis1_induced_result = NA
dt_genes_result$Meis1_repressed_result = NA
dt_genes_result$Hoxa9_activated_result = NA
dt_genes_result$Hoxa9_repressed_result = NA

# merge with gene information
dt_genes_result = merge(x = dt_genes_result, y = mouse_genes[, c(1,3)], 
                        by.x = "Genes", by.y = "ensembl_gene_id")

# update the results from the pathways
dt_genes_result$Meis1_induced_result = toupper(dt_genes_result$external_gene_name) %in% toupper(Meis1_induced$...5)
dt_genes_result$Meis1_repressed_result = toupper(dt_genes_result$external_gene_name) %in% toupper(Meis1_repressed$...5)
dt_genes_result$Hoxa9_activated_result = toupper(dt_genes_result$external_gene_name) %in% toupper(hoxa9_activated$gene_short_name)
dt_genes_result$Hoxa9_repressed_result = toupper(dt_genes_result$external_gene_name) %in% toupper(hoxa9_repressed$gene_short_name)


# save the dt_genes_result in excel and rds files
write_xlsx(list("common DEGs" = dt_genes_result[(dt_genes_result$RN2 != "FALSE") & (dt_genes_result$HA_HOXA9_RN2 != "FALSE"), ],
                "HOXA9-MEIS1 act, DEGs" = dt_genes_result[(dt_genes_result$RN2 != "FALSE") & (dt_genes_result$HA_HOXA9_RN2 != "FALSE") & ((dt_genes_result$Meis1_induced_result)|(dt_genes_result$Hoxa9_activated_result)), ],
                "HOXA9-MEIS1 rep, DEGs" = dt_genes_result[(dt_genes_result$RN2 != "FALSE") & (dt_genes_result$HA_HOXA9_RN2 != "FALSE") & ((dt_genes_result$Meis1_repressed_result)|(dt_genes_result$Hoxa9_repressed_result)), ]), 
           path = file.path(out_dir_comp, "dt_genes_result.xlsx"))
saveRDS(dt_genes_result, file = file.path(out_dir_comp, "dt_genes_result.rds"))


# reduce the size of the heatmap
# select only the Up DEGs
list_Meis1_Hoxa9_DEG_red <- intersect(c(list_Meis1_Hoxa9_DEG, "FLT3"), 
                                    toupper(dt_genes_result$external_gene_name[(dt_genes_result$RN2 == "Down") & (dt_genes_result$HA_HOXA9_RN2 == "Down")]))


# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_activated_final.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_Hoxa9_DEG_red, sampleCol = sampleCol, fontsize_row = 8, genes = genes_hiC)
dev.off()

  
# select genes based on FC < -0.5
DEG_FC_Pds5a_day3 <- list_RNAseq_sorted_2 %>% filter(logFC < -0.5) %>% filter(FDR <= 0.05) %>% select(SYMBOL)

# create the heat for the Meis1 induced
#list_Meis1_DEG_red <- intersect(list_Meis1_ind_DEG, 
 #         toupper(dt_genes_result$external_gene_name[(dt_genes_result$RN2 == "Down") & (dt_genes_result$HA_HOXA9_RN2 == "Down")]))
list_Meis1_DEG_red <- intersect(list_Meis1_ind_DEG, 
                                toupper(DEG_FC_Pds5a_day3$SYMBOL))
                                
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Meis1_induced_final.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_DEG_red, sampleCol = sampleCol, fontsize_row = 8, genes = genes_hiC)
dev.off()

# create the heat for the Meis1 induced and HOXA9 activated
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_Meis1_activated_final.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_Hoxa9_DEG, sampleCol = sampleCol, fontsize_row = 7, genes = genes_hiC)
dev.off()


# reduce the size of the heatmap
# select only the Up DEGs
list_Meis1_Hoxa9_rep_DEG_red <- intersect(list_Meis1_Hoxa9_rep_DEG, 
                                      toupper(dt_genes_result$external_gene_name[(dt_genes_result$RN2 == "Up") & (dt_genes_result$HA_HOXA9_RN2 == "Up")]))


# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_Meis1_rep_final.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_Hoxa9_rep_DEG_red, sampleCol = sampleCol, fontsize_row = 12, genes = genes_hiC)
dev.off()


# reduce the size of the heatmap
# select only the Up DEGs
list_Meis1_rep_DEG_red <- intersect(list_Meis1_rep_DEG, 
                                      toupper(dt_genes_result$external_gene_name[(dt_genes_result$RN2 == "Up") & (dt_genes_result$HA_HOXA9_RN2 == "Up")]))


# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Meis1_repressed_final.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Meis1_rep_DEG_red, sampleCol = sampleCol, fontsize_row = 12, genes = genes_hiC)
dev.off()



# reduce the size of the heatmap
# select only the Up DEGs
list_Hoxa9_rep_DEG_red <- intersect(list_Hoxa9_rep_DEG, 
                                    toupper(dt_genes_result$external_gene_name[(dt_genes_result$RN2 == "Up") & (dt_genes_result$HA_HOXA9_RN2 == "Up")]))

# select genes based on FC < -0.5
DEG_FC_Pds5a_day3_up <- list_RNAseq_sorted_2 %>% filter(logFC > 0.75) %>% filter(FDR <= 0.05) %>% select(SYMBOL)

list_Hoxa9_rep_DEG_red <- intersect(toupper(DEG_FC_Pds5a_day3_up$SYMBOL), list_Hoxa9_rep_DEG_red)

# save the heatmap for DEG common with HOXA9 and Meis1
pdf(file =  file.path(outdir_heatmap, "Heatmap_DEG_Hoxa9_repressed_final.pdf"), width = 10, height = 10)
getHeatmap(cpm_table = cpm_table, list_genes = list_Hoxa9_rep_DEG_red, sampleCol = sampleCol, fontsize_row = 8, genes = genes_hiC)
dev.off()




# comparison between the DEGs
list_DEGs <- list("all" = dt_genes_result$external_gene_name,
                  "Up" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$RN2)],
                  "Down" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$RN2)])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RNAseq_RN2_alone", ggplot = venn, dirPlot = out_dir_comp)

# do a pie chart
data <- data.frame("Group" = c("Undysregulated", "Up", "Down"),
                   "Count" = c(9755, 1390, 2202))
data <- data %>% 
  arrange(desc(Group)) %>%
  mutate(prop = Count / sum(data$Count) *100) %>%
  mutate(ypos = cumsum(prop)- 0.5*prop )
piechart <- ggplot(data, aes(x="", y=prop, fill=Group)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar("y", start=0) +
  theme_void() + geom_text(aes(y = ypos, label = Count), size= 6) + 
  scale_fill_manual(values = c("blue", "green4", "red3")) + ggtitle("RN2",) +
  theme(legend.title = element_blank(), plot.title = element_text(hjust = 0.5))
piechart
saveFigures("piechart_DEGs_RNAseq_RN2_alone", ggplot = piechart, dirPlot = out_dir_comp)




list_DEGs <- list("all" = dt_genes_result$external_gene_name,
                  "Up" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$HA_HOXA9_RN2)],
                  "Down" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$HA_HOXA9_RN2)])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RNAseq_HA-Hoxa9_RN2_alone", ggplot = venn, dirPlot = out_dir_comp)



# do a pie chart
data <- data.frame("Group" = c("Undysregulated", "Up", "Down"),
                   "Count" = c(nrow(list_RNAseq_sorted_2[list_RNAseq_sorted_2$FDR > 0.05,]), 
                               1995, 
                               2241))
data <- data %>% 
  arrange(desc(Group)) %>%
  mutate(prop = Count / sum(data$Count) *100) %>%
  mutate(ypos = cumsum(prop)- 0.5*prop )
piechart <- ggplot(data, aes(x="", y=prop, fill=Group)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar("y", start=0) +
  theme_void() + geom_text(aes(y = ypos, label = Count), size= 6) + 
  scale_fill_manual(values = c("blue", "green4", "red3")) + ggtitle("HA-HOXA9 RN2",) +
  theme(legend.title = element_blank(), plot.title = element_text(hjust = 0.5))
piechart
saveFigures("piechart_DEGs_RNAseq_HA-HOXA9_RN2_alone", ggplot = piechart, dirPlot = out_dir_comp)



# comparison between the RNAseq datasets
list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[!grepl(pattern = "FALSE", x = dt_genes_result$RN2)],
                  "HA-HOXA9_RN2" = dt_genes_result$external_gene_name[!grepl(pattern = "FALSE", x = dt_genes_result$HA_HOXA9_RN2)])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RNAseq", ggplot = venn, dirPlot = out_dir_comp)

list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$RN2)],
                  "HA-HOXA9_RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$HA_HOXA9_RN2)])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RNAseq_up", ggplot = venn, dirPlot = out_dir_comp)

list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$RN2)],
                  "HA-HOXA9_RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$HA_HOXA9_RN2)])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RNAseq_down", ggplot = venn, dirPlot = out_dir_comp)

list_DEGs <- list("RN2_down" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$RN2)],
                  "HA-HOXA9_RN2_down" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$HA_HOXA9_RN2)],
                  "RN2_up" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$RN2)],
                  "HA-HOXA9_RN2_up" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$HA_HOXA9_RN2)])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RNAseq_down_up", ggplot = venn, dirPlot = out_dir_comp)



# comparison with the Slany list genes for Hoxa9
list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[!grepl(pattern = "FALSE", x = dt_genes_result$RN2)],
                  "Hoxa9_rep" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_repressed_result],
                  "Hoxa9_act" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_activated_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RN2_Hoxa9", ggplot = venn, dirPlot = out_dir_comp)

list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$RN2)],
                  "Hoxa9_rep" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_repressed_result],
                  "Hoxa9_act" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_activated_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RN2_Hoxa9_Up", ggplot = venn, dirPlot = out_dir_comp)


list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$RN2)],
                  "Hoxa9_rep" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_repressed_result],
                  "Hoxa9_act" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_activated_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RN2_Hoxa9_Down", ggplot = venn, dirPlot = out_dir_comp)



list_DEGs <- list("HA-HOXA9_RN2" = dt_genes_result$external_gene_name[!grepl(pattern = "FALSE", x = dt_genes_result$HA_HOXA9_RN2)],
                  "Hoxa9_rep" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_repressed_result],
                  "Hoxa9_act" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_activated_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_HA-RN2_Hoxa9", ggplot = venn, dirPlot = out_dir_comp)

list_DEGs <- list("HA-HOXA9_RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$HA_HOXA9_RN2)],
                  "Hoxa9_rep" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_repressed_result],
                  "Hoxa9_act" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_activated_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_HA-RN2_Hoxa9_Up", ggplot = venn, dirPlot = out_dir_comp)


list_DEGs <- list("HA-HOXA9_RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$HA_HOXA9_RN2)],
                  "Hoxa9_rep" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_repressed_result],
                  "Hoxa9_act" = dt_genes_result$external_gene_name[dt_genes_result$Hoxa9_activated_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_HA-RN2_Hoxa9_Down", ggplot = venn, dirPlot = out_dir_comp)




# comparison with the Slany list genes for Meis1
list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[!grepl(pattern = "FALSE", x = dt_genes_result$RN2)],
                  "Meis1_rep" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_repressed_result],
                  "Meis1_ind" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_induced_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RN2_Meis1", ggplot = venn, dirPlot = out_dir_comp)

list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$RN2)],
                  "Meis1_rep" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_repressed_result],
                  "Meis1_ind" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_induced_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RN2_Meis1_Up", ggplot = venn, dirPlot = out_dir_comp)


list_DEGs <- list("RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$RN2)],
                  "Meis1_rep" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_repressed_result],
                  "Meis1_ind" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_induced_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_RN2_Meis1_Down", ggplot = venn, dirPlot = out_dir_comp)



list_DEGs <- list("HA-HOXA9_RN2" = dt_genes_result$external_gene_name[!grepl(pattern = "FALSE", x = dt_genes_result$HA_HOXA9_RN2)],
                  "Meis1_rep" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_repressed_result],
                  "Meis1_ind" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_induced_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_HA-RN2_Meis1", ggplot = venn, dirPlot = out_dir_comp)

list_DEGs <- list("HA-HOXA9_RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Up", x = dt_genes_result$HA_HOXA9_RN2)],
                  "Meis1_rep" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_repressed_result],
                  "Meis1_ind" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_induced_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_HA-RN2_Meis1_Up", ggplot = venn, dirPlot = out_dir_comp)


list_DEGs <- list("HA-HOXA9_RN2" = dt_genes_result$external_gene_name[grepl(pattern = "Down", x = dt_genes_result$HA_HOXA9_RN2)],
                  "Meis1_rep" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_repressed_result],
                  "Meis1_ind" = dt_genes_result$external_gene_name[dt_genes_result$Meis1_induced_result])
venn <- ggVennDiagram(list_DEGs, label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
venn
saveFigures("comparisons_DEGs_HA-RN2_Meis1_Down", ggplot = venn, dirPlot = out_dir_comp)



# export the count to file for GEO submission -----------------------------

# extract the count information
count <- as.data.frame(dge$counts)

# extract the gene information
genes <- dge$genes

# merge the count with the gene information
counts_RNAseq <- cbind(genes[,c(8,2)], count)

# change ID to genes
colnames(counts_RNAseq)[1:2] = c("genes", "external_gene_name")

# write in text files
write.table(counts_RNAseq, file = "Output/counts_RNAseq_mm10_HA_sgPds5a.txt", 
            quote = F, sep = "\t", row.names = F)



# analyze pathways involved in cell cycle and DNA reparation from KEGG -----------------------------
# source of code come from differential_expression_analysis.R file in RNA-seq_TPO-Evi1High_HE_2022 git repository
# lines 1886-1904
# original source from clusterprofiler webpage (https://yulab-smu.top/biomedical-knowledge-mining-book/022-kegg.html)


# select gene list for Pds5a vs Renilla
geneList <- getGeneListforGSEA(fits$Pds5avsRenilla)

# select the list of DEGs
list_DEG_pathview <- as.data.frame(topTags(fits$Pds5avsRenilla,
                                           n = nrow(fits$Pds5avsRenilla))) %>% dplyr::filter(FDR <= 0.05)

# convert the gene id
geneList_convert <- as.data.frame(MS_convertGene(names(geneList), organism_code = "mmu", organism_name = "mouse", orthology = T, output = "matrix"))

# keep only DEG
geneList_convert_DEG <- geneList_convert[geneList_convert$entrez_ID %in% list_DEG_pathview$ENTREZID, ]

# select only the genes identified by MS_convertGene
geneList2 = geneList[geneList_convert_DEG$entrez_ID]
names(geneList2) = geneList_convert_DEG$KEGG_ID



# create the output directory for the analysis with pathview
outDir_Pathview <- create_dir(path = "Output/DEA/Pathview")

# create the pathway plot for the cell cycle
pathview(gene.data = geneList2, pathway.id = "04110", species = "ko", limit = list(gene=round(max(abs(geneList2))), cpd=1),
         gene.idtype = "KEGG", kegg.dir = outDir_Pathview)

# create the pathway plot for the DNA replication
pathview(gene.data = geneList2, pathway.id = "03030", species = "ko", limit = list(gene=round(max(abs(geneList2))), cpd=1),
         gene.idtype = "KEGG", kegg.dir = outDir_Pathview)

# create the pathway plot for the p53 signialinbg pathway
pathview(gene.data = geneList2, pathway.id = "04115", species = "ko", limit = list(gene=round(max(abs(geneList2))), cpd=1),
         gene.idtype = "KEGG", kegg.dir = outDir_Pathview)

# create the pathway plot for the AML
pathview(gene.data = geneList2, pathway.id = "05221", species = "ko", limit = list(gene=round(max(abs(geneList2))), cpd=1),
         gene.idtype = "KEGG", kegg.dir = outDir_Pathview)


# create the pathway plot for the apoptose
pathview(gene.data = geneList2, pathway.id = "04210", species = "ko", limit = list(gene=round(max(abs(geneList2))), cpd=1),
         gene.idtype = "KEGG", kegg.dir = outDir_Pathview)

# create the pathway plot for the ferroptose
pathview(gene.data = geneList2, pathway.id = "04216", species = "ko", limit = list(gene=round(max(abs(geneList2))), cpd=1),
         gene.idtype = "KEGG", kegg.dir = outDir_Pathview)

# create the pathway plot for the necroptose
pathview(gene.data = geneList2, pathway.id = "04217", species = "ko", limit = list(gene=round(max(abs(geneList2))), cpd=1),
         gene.idtype = "KEGG", kegg.dir = outDir_Pathview)



## create the GSEAplot2 -----------------------------

# create the custom pathway for the pathways exploration
# load the hallmark myc target list
KEGG_cell_cycle_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$KEGG_CELL_CYCLE]
KEGG_apoptosis_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$KEGG_APOPTOSIS]
REACTOME_cell_cycle_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$REACTOME_CELL_CYCLE]
REACTOME_cell_cycle_mitotic_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$REACTOME_CELL_CYCLE_MITOTIC]
REACTOME_cell_cycle_checkpoints_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$REACTOME_CELL_CYCLE_CHECKPOINTS]
REACTOME_G2_M_DNA_damage_checkpoint_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$REACTOME_G2_M_DNA_DAMAGE_CHECKPOINT]
AMUNDSON_DNA_DAMAGE_RESPONSE_TP53_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$AMUNDSON_DNA_DAMAGE_RESPONSE_TP53]
KYNG_DNA_DAMAGE_DN_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c2$KYNG_DNA_DAMAGE_DN]
HALLMARK_DNA_REPAIR_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.H$HALLMARK_DNA_REPAIR]
GO_CELLULAR_RESPONSE_TO_DNA_DAMAGE_STIMULUS_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_CELLULAR_RESPONSE_TO_DNA_DAMAGE_STIMULUS]
GO_DNA_DAMAGE_RESPONSE_DETECTION_OF_DNA_DAMAGE_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_DNA_DAMAGE_RESPONSE_DETECTION_OF_DNA_DAMAGE]
GO_INTRA_S_DNA_DAMAGE_CHECKPOINT_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_INTRA_S_DNA_DAMAGE_CHECKPOINT]
GO_DAMAGED_DNA_BINDING_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_DAMAGED_DNA_BINDING]
GO_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS]
GO_MITOTIC_G2_DNA_DAMAGE_CHECKPOINT_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_MITOTIC_G2_DNA_DAMAGE_CHECKPOINT]
GO_POSITIVE_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_POSITIVE_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS]
GO_G2_DNA_DAMAGE_CHECKPOINT_mmEnsID <- mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% Mm.c5$GO_G2_DNA_DAMAGE_CHECKPOINT]



# create the custom pathways
custom_pathways_cycle <- list("KEGG cell cycle" = KEGG_cell_cycle_mmEnsID,
                        "KEGG apoptosis" = KEGG_apoptosis_mmEnsID,
                        "REACTOME cell cycle" = REACTOME_cell_cycle_mmEnsID,
                        "REACTOME cell cycle mitotic" = REACTOME_cell_cycle_mitotic_mmEnsID,
                        "REACTOME cell cycle checkpoints" = REACTOME_cell_cycle_checkpoints_mmEnsID,
                        "Amundson DNA damage response TP53" = AMUNDSON_DNA_DAMAGE_RESPONSE_TP53_mmEnsID,
                        "KYNG DNA damage Dn" = KYNG_DNA_DAMAGE_DN_mmEnsID,
                        "hallmark DNA repair" = HALLMARK_DNA_REPAIR_mmEnsID,
                        "GO cellular response to DNA damage stimulus" = GO_CELLULAR_RESPONSE_TO_DNA_DAMAGE_STIMULUS_mmEnsID,
                        "GO DNA damage response detection of DNA damage" = GO_DNA_DAMAGE_RESPONSE_DETECTION_OF_DNA_DAMAGE_mmEnsID,
                        "GO intra S DNA damage checkpoint" = GO_INTRA_S_DNA_DAMAGE_CHECKPOINT_mmEnsID,
                        "GO damaged DNA binding" = GO_DAMAGED_DNA_BINDING_mmEnsID,
                        "GO regulation of response to DNA damage stimulus" = GO_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS_mmEnsID,
                        "GO mitotic G2 DNA damage checkpoint" = GO_MITOTIC_G2_DNA_DAMAGE_CHECKPOINT_mmEnsID,
                        "GO positive regulation of response to DNA damage stimulus" = GO_POSITIVE_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS_mmEnsID,
                        "GO G2 DNA damage checkpoint" = GO_G2_DNA_DAMAGE_CHECKPOINT_mmEnsID
)
custom_pathways_cycle_entrez <- list("KEGG cell cycle" = Mm.c2$KEGG_CELL_CYCLE,
                              "KEGG apoptosis" = Mm.c2$KEGG_APOPTOSIS,
                              "REACTOME cell cycle" = Mm.c2$REACTOME_CELL_CYCLE,
                              "REACTOME cell cycle mitotic" = Mm.c2$REACTOME_CELL_CYCLE_MITOTIC,
                              "REACTOME cell cycle checkpoints" = Mm.c2$REACTOME_CELL_CYCLE_CHECKPOINTS
)


# create the output directory for the analysis with pathview
outDir_Pathview <- create_dir(path = "Output/DEA/GSEA_Pathway_cellCycle")

# get the name 
name = "Pds5avsRenilla"

# create the list of genes for GSEA
rank_val = fits$Pds5avsRenilla$table$logFC / abs(fits$Pds5avsRenilla$table$logFC) * -log10(fits$Pds5avsRenilla$table$PValue)
id_sort = order(rank_val, decreasing = T) #id_sort = order(fits[[name]]$table$logFC, decreasing = T)
table_GSEA = fits[[name]]$table[id_sort,]
# add entrezId
#table_GSEA = fits[[name]]$table
#table_GSEA$EntrezId = fits[[name]]$genes$ENTREZID
geneList_GSEA = rank_val[id_sort] # geneList_GSEA = table_GSEA$logFC
names(geneList_GSEA) = rownames(table_GSEA)


# stack list to data.frame
custom_pathways_cycle_stacked <- stack(custom_pathways_cycle)
custom_pathways_cycle_stacked <- data.frame("gs_name" = custom_pathways_cycle_stacked$ind,
                                   "ncbi_gene" = custom_pathways_cycle_stacked$values)

# perform the GSEA
GSEA_custom_pathways_cycle <- GSEA(geneList_GSEA, TERM2GENE = custom_pathways_cycle_stacked)


# create the figures
for(pathway in unique(custom_pathways_cycle_stacked$gs_name)){
  
  # print message
  print(paste0(date(), "; do the gseaplot2 for the pathway: ", pathway))

  # define the filename
  filename <- gsub(pattern = " ", replacement = "_", pathway)
  filename = paste0("GSEA_", filename, "_", name)

  # create the gseaplot
  gseaplot_fig <- gseaplot2(GSEA_custom_pathways_cycle, 
                            geneSetID = pathway, title = pathway)
  
  # save the figure in files
  saveFigures(fileName = paste0("gseaplot2_", filename), ggplot = gseaplot_fig, 
              dirPlot = outDir_Pathview, A4 = T)
  
}

