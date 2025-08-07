#ArchR

#Set seed:

set.seed(42)

#Calling libraries:

library(readr)
library(ArchR)
library(dplyr)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg19)

#Set threads to 1(windows set default threads to 1):

addArchRThreads(threads = 1)

#Week 1:

#Task 1: Preprocessing and quality control:

#Task 1.1: Set reference genome to hg19:

addArchRGenome("hg19")

#Task 1.2:
#Read the downloaded fragment files: 

ATAC_files <- list.files(pattern = "*.tsv.gz", full.names = TRUE)
names(ATAC_files) <- c("BMMC_D5T1", "CD34_D7T1", "CD34_D8T1")

#Create an arrow file:

ArrowFile <- createArrowFiles(inputFiles = ATAC_files, 
                              sampleNames = names(ATAC_files), 
                              filterFrags = 1000, filterTSS = 4, 
                              addTileMat = TRUE, 
                              addGeneScoreMat = TRUE)

#Task 1.3: Identify doublets:

Doubletscore <- addDoubletScores(input = ArrowFile, k = 10, 
                                 knnMethod = "UMAP", 
                                 LSIMethod = 1)

#Create ArchR Project:

Projatac <- ArchRProject(ArrowFiles = ArrowFile, outputDirectory = "ATACseqProject",
                         copyArrows = TRUE)
Projatac

#Task 1.4:
#Add Metadata:
#Removing unwanted column from the names:

Type <- gsub("_D5T1|_D7T1|_D8T1", "", Projatac$Sample)
head(Type)

#Adding metadata "Type":

Projatac$Type <- Type

#Adding metadata "Donor":

D5 <- gsub("BMMC_D5T1", "D5", Projatac$Sample)
D6 <- gsub("CD34_D7T1", "D6", D5)
Donor <- gsub("CD34_D8T1", "D7", D6)
Projatac$Donor <- Donor

#Adding metadata "Sex":

Female <- gsub("BMMC_D5T1", "F", Projatac$Sample)
Sex <- gsub("CD34_D7T1|CD34_D8T1", "M", Female)
Projatac$Sex <- Sex

#Task 1.5:
#Plotting fragment length distribution of all samples:

plot1 <- plotFragmentSizes(ArchRProj = Projatac)

#Plotting distribution of TSS enrichment scores in each sample (line graph):

plot2 <- plotTSSEnrichment(ArchRProj = Projatac)

#Plotting distribution of TSS enrichment scores in each sample (ridges):

plot3 <- plotGroups(ArchRProj = Projatac, groupBy = "Sample", 
                    colorBy = "cellColData", name = "TSSEnrichment", plotAs = "ridges")

#Task 1.6:
#Filtering TSS enrichment scores:

idxPass <- which(Projatac$TSSEnrichment <= 25)

#Filtering doublets:
Projatac2 <- filterDoublets(Projatac)

#Week 2:

#Task 2: Dimensionality Reduction:

#Task 2.1: Performing Iterative Latent Semantic Indexing:

Projatac3 <- addIterativeLSI(
  ArchRProj = Projatac2,
  useMatrix = "TileMatrix", 
  name = "IterativeLSI", 
  iterations = 2, 
  clusterParams = list( 
    resolution = c(0.2), 
    sampleCells = 10000, 
    n.start = 10
  ), 
  varFeatures = 25000, 
  dimsToUse = 1:30
)

#Task 2.2:
#Computing Data Visualizing with UMAP coordinates:

Projatac3 <- addUMAP(
  ArchRProj = Projatac3, 
  reducedDims = "IterativeLSI", 
  name = "UMAP", 
  nNeighbors = 30, 
  minDist = 0.5, 
  metric = "cosine"
)

#Plotting UMAP coloring by Sample:

plot4 <- plotEmbedding(ArchRProj = Projatac3, colorBy = "cellColData", 
                       name = "Sample", embedding = "UMAP")

#Plotting UMAP coloring by TSS Enrichment Score:

plot5 <- plotEmbedding(ArchRProj = Projatac3, colorBy = "cellColData", 
                       name = "TSSEnrichment", embedding = "UMAP")

#Plotting UMAP coloring by Number of Fragments:

plot6 <- plotEmbedding(ArchRProj = Projatac3, colorBy = "cellColData",
                       name = "nFrags", embedding = "UMAP")

#Task 2.3:
#Computing batch effect correction tool, Harmony:

Projatac3 <- addHarmony(
  ArchRProj = Projatac3,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  groupBy = "Sample",
  force = TRUE
)

#Plotting UMAP to visualize the batch effect correction:

Projatac3 <- addUMAP(
  ArchRProj = Projatac3, 
  reducedDims = "Harmony", 
  name = "UMAPHarmony", 
  nNeighbors = 30, 
  minDist = 0.5, 
  metric = "cosine"
)

plot7 <- plotEmbedding(ArchRProj = Projatac3, colorBy = "cellColData", 
                       name = "Sample", embedding = "UMAPHarmony")

plot7_1 <- plotEmbedding(ArchRProj = Projatac3, colorBy = "cellColData",
                         name = "TSSEnrichment", embedding = "UMAPHarmony")

plot7_2 <- plotEmbedding(ArchRProj = Projatac3, colorBy = "cellColData", 
                         name = "nFrags", embedding = "UMAPHarmony")

#Task 3: Clustering:

Projatac3 <- addClusters(
  input = Projatac3,
  reducedDims = "Harmony",
  method = "Seurat",
  name = "Clusters",
  resolution = 0.8
)

#Plotting UMAP coloring by clusters:

plot8 <- plotEmbedding(ArchRProj = Projatac3, colorBy = "cellColData", 
                       name = "Clusters", embedding = "UMAPHarmony")

#Representing number of cells in each clusters:

table(Projatac3$Clusters)

#Calculating Sample Proportion in each clusters:

CM <- confusionMatrix(paste0(Projatac3$Clusters), paste0(Projatac3$Sample))
CM

#Task 4: Peaks:

#Task 4.1: 
#Preparing the data for peak calling: creating Pseudo-bulk replicates:

Projatac4 <- addGroupCoverages(ArchRProj = Projatac3, groupBy = "Clusters")

#Peak calling using Tile matrix:

ProjatacTmp <- addReproduciblePeakSet(
  ArchRProj = Projatac4, 
  groupBy = "Clusters",
  peakMethod = "Tiles",
  method = "p"
)

#Adding Peak Matrix to the project:

Projatac5 <- addPeakMatrix(ProjatacTmp)

#Task 4.2: Cluster marker peaks:
#Task 4.2.1: Identifying cluster-specific peaks using reasonable cut-offs:

MarkersPeaks <- getMarkerFeatures(
  ArchRProj = Projatac5, 
  useMatrix = "PeakMatrix", 
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

MarkerList <- getMarkers(MarkersPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1")

#Task 4.2.2: Creating Heatmap showing the accesibility in the marker peaks:

heatmapPeaks <- markerHeatmap(
  seMarker = MarkersPeaks, 
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5",
  transpose = TRUE
)

draw(heatmapPeaks, heatmap_legend_side = "bot", annotation_legend_side = "bot")

#Task 4.2.3: Creating browser plots around the given genes:

MarkerGenes <- c("CD19", "CD34", "CD3D", "CD69")

plot9 <- plotBrowserTrack(
  ArchRProj = Projatac5, 
  groupBy = "Clusters", 
  geneSymbol = MarkerGenes,
  upstream = 50000,
  downstream = 50000
)

#Week 3:

#Task 5: Gene activity:

#Task 5.1: Compute gene activity scores:

getAvailableMatrices(Projatac5)

#Task 5.2: Identifying cluster marker genes using reasonable cut-off values:

MarkersGeneScore <- getMarkerFeatures(
  ArchRProj = Projatac5, 
  useMatrix = "GeneScoreMatrix", 
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

MarkerGSList <- getMarkers(MarkersGeneScore, cutOff = "FDR <= 0.01 & Log2FC >= 1")

MarkerGSList$C1

#Task 5.3:
#First five marker genes:

MarkerGenes_1 <- c("PLEKHG1", "CLLU1OS", "ICOSLG", "CLLU1", "CD74")

#Plotting UMAP for the first 5 marker genes without smoothing using MAGIC:

plot10 <- plotEmbedding(
  ArchRProj = Projatac5, 
  colorBy = "GeneScoreMatrix", 
  name = MarkerGenes_1, 
  embedding = "UMAPHarmony",
  quantCut = c(0.01, 0.95),
  imputeWeights = NULL
)

#Rearrange for plot gridding:

cowplot1 <- lapply(plot10, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 3),cowplot1))

#Plotting UMAP for the first five marker genes with smoothing using MAGIC:

Projatac5 <- addImputeWeights(Projatac5)

plot11 <- plotEmbedding(
  ArchRProj = Projatac5, 
  colorBy = "GeneScoreMatrix", 
  name = MarkerGenes_1, 
  embedding = "UMAPHarmony",
  imputeWeights = getImputeWeights(Projatac5)
)

#Rearrange for plot gridding:

cowplot2 <- lapply(plot11, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 3),cowplot2))

#Task 6: Transcription factor motif activity:

#Task 6.1: Computing TF motif activity:

Projatac6 <- addMotifAnnotations(ArchRProj = Projatac5, motifSet = "cisbp", name = "Motif")

#Task 6.2: Plot UMAP embeddings for marker TFs: 

EnrichMotifs <- peakAnnoEnrichment(
  seMarker = MarkersPeaks,
  ArchRProj = Projatac6,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5"
)

df <- data.frame(TF = rownames(EnrichMotifs), mlog10Padj = assay(EnrichMotifs)[,1])
df <- df[order(df$mlog10Padj, decreasing = TRUE),]
df$rank <- seq_len(nrow(df))

#Most variable TFs:

head(df)

#First 2 most variable gene:

TF_motif <- c("BCL11A", "SPI1")

#Plotting UMAP for top 2 marker TFs:

plot12 <- plotEmbedding(
  ArchRProj = Projatac6, 
  colorBy = "GeneScoreMatrix", 
  name = TF_motif, 
  embedding = "UMAPHarmony",
  quantCut = c(0.01, 0.95),
)

#Task 6.3: Plotting distribution of marker TFs in different clusters:

heatmap_dis <- plotEnrichHeatmap(EnrichMotifs, n = 7, transpose = TRUE)

ComplexHeatmap::draw(heatmap_dis, heatmap_legend_side = "bot", 
                     annotation_legend_side = "bot")


#Task 8: Integration with gene expression:

#Task 8.1: 
#Integrating the annotated scRNA-seq data from project 1 to the scATAC-seq data - Unconstrained Integration:

Projatac7 <- addGeneIntegrationMatrix(
  ArchRProj = Projatac6, 
  useMatrix = "GeneScoreMatrix",
  matrixName = "GeneIntegrationMatrix",
  reducedDims = "Harmony",
  seRNA = Merged_Datasets.integrated,
  addToArrow = FALSE,
  groupRNA = "singlr_labels",
  nameCell = "predictedCell_Un",
  nameGroup = "predictedGroup_Un",
  nameScore = "predictedScore_Un"
)

#Plotting UMAP for the Unconstrained integration: 

int_plot <- plotEmbedding(
  Projatac7, 
  colorBy = "cellColData", 
  name = "predictedGroup_Un",
)

#Linking gene expression to the accessibility:

Projatac8 <- addGeneIntegrationMatrix(
  ArchRProj = Projatac7, 
  useMatrix = "GeneScoreMatrix",
  matrixName = "GeneIntegrationMatrix",
  reducedDims = "Harmony",
  seRNA = Merged_Datasets.integrated,
  addToArrow = TRUE,
  force = TRUE,
  groupRNA = "singlr_labels",
  nameCell = "predictedCell_Un",
  nameGroup = "predictedGroup_Un",
  nameScore = "predictedScore_Un"
)

#Plotting scATAC-seq data in UMAP:

Projatac8 <- addImputeWeights(Projatac8)

#List of highlighted marker genes from Table 2:

markerGenes_int  <- c(
  "CD34", #Early Progenitor
  "GATA1", #Erythroid
  "CD19", #B-Cells
  "CD3D", #T-cells
  "CD14", #Monocytes
  "TBX21", #NK
  "CD38" #LMPP
)

#Plotting UMAP for highlighted marker genes overlaying the gene expression levels:

plot12 <- plotEmbedding(
  ArchRProj = Projatac8, 
  colorBy = "GeneIntegrationMatrix", 
  name = markerGenes_int, 
  continuousSet = "horizonExtra",
  embedding = "UMAPHarmony",
  imputeWeights = getImputeWeights(Projatac8)
)

#Rearrange for plot gridding:

cowplot3 <- lapply(plot12, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})

do.call(cowplot::plot_grid, c(list(ncol = 3), cowplot3))

#Task 8.2: Computing coefficient correlation between the gene expression from scRNA-seq data and the gene activity from scATAC-seq data:

#Task8.3: Assigning cell type labels to clusters:

CM1 <- as.matrix(confusionMatrix(Projatac8$Clusters, Projatac8$predictedGroup_Un))
labelOld <- rownames(CM1)
labelOld 

labelNew <- colnames(CM1)[apply(CM1, 1, which.max)]
labelNew

Projatac8$Clusters2 <- mapLabels(Projatac8$Clusters, newLabels = labelNew, 
                                 oldLabels = labelOld)
getCellColData(Projatac8)

#Task 8.4: Peak-gene linkage:
#Task 8.4.1: Computing peak-gene linkage:

Projatac9 <- addPeak2GeneLinks(
  ArchRProj = Projatac8,
  reducedDims = "Harmony"
)

#Task 8.4.2: Plotting side by side heatmap  of candidate regulatory element accessibility and gene expression

plot13 <- plotPeak2GeneHeatmap(ArchRProj = Projatac9, groupBy = "Clusters2")

#Task 8.4.3: Plotting browser plots for highlighted marker genes in table 2:

plot14 <- plotBrowserTrack(
  ArchRProj = Projatac9, 
  groupBy = "Clusters2", 
  geneSymbol = markerGenes_int, 
  upstream = 50000,
  downstream = 50000,
  loops = getPeak2GeneLinks(Projatac9)
)

#Week 4:

#Task 9: Differential accessibility:
#Task 9.1: Computing differential peak accessibility between T cells and Monocytes:


MarkerTest <- getMarkerFeatures(
  ArchRProj = Projatac9, 
  useMatrix = "PeakMatrix",
  groupBy = "Clusters2",
  testMethod = "wilcoxon",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  useGroups = "T_cells",
  bgdGroups = "Monocyte"
)

#Create MA plot of differential accessibility:

ma_plot <- markerPlot(seMarker = MarkerTest, name = "T_cells", 
                      cutOff = "FDR <= 0.1 & abs(Log2FC) >= 1", plotAs = "MA")


#Create Volcano plot of differential accessibility:

volcano_plot <- markerPlot(seMarker = MarkerTest, name = "T_cells", 
                           cutOff = "FDR <= 0.1 & abs(Log2FC) >= 1", plotAs = "Volcano")

#Task 9.2: TF motif enrichment:
#Computing TF motif enrichment in differential accessibility peaks for T-Cells:

motifsUp1 <- peakAnnoEnrichment(
  seMarker = MarkerTest,
  ArchRProj = Projatac9,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5"
)

#TFs enriched in peaks specific to T-Cells:

df <- data.frame(TF = rownames(motifsUp1), mlog10Padj = assay(motifsUp1)[,1])
df <- df[order(df$mlog10Padj, decreasing = TRUE),]
df$rank <- seq_len(nrow(df))

head(df)

#Computing TF motif enrichment in differential accessibility peaks for Monocytes:

motifsUp <- peakAnnoEnrichment(
  seMarker = MarkerTest,
  ArchRProj = Projatac9,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= -0.5"
)

#TFs enriched in peaks specific to Monocytes:

df <- data.frame(TF = rownames(motifsUp), mlog10Padj = assay(motifsUp)[,1])
df <- df[order(df$mlog10Padj, decreasing = TRUE),]
df$rank <- seq_len(nrow(df))

head(df)


#Plotting heatmap for the identified TFs of Monocytes:

heatmapEM <- plotEnrichHeatmap(motifsUp, n = 7, transpose = TRUE)

ComplexHeatmap::draw(heatmapEM, heatmap_legend_side = "bot", 
                     annotation_legend_side = "bot")

#Plotting heatmap for the identified TFs of T-Cells:

heatmapET <- plotEnrichHeatmap(motifsUp1, n = 100, transpose = TRUE)

ComplexHeatmap::draw(heatmapET, heatmap_legend_side = "bot", 
                     annotation_legend_side = "bot")


#Task 10: Footprinting:
#Task 10.1: Obtaining footprints for the top motifs from enrichment analysis:

motifPositions <- getPositions(Projatac9)

motifs <- c("RUNX2", "ENSG00000250096", "RUNX3", "RUNX1", "ETV2", "ELK4", "CBFB")
markerMotifs <- unlist(lapply(motifs, function(x) grep(x, names(motifPositions), value = TRUE)))


Projatac10 <- addGroupCoverages(ArchRProj = Projatac9, groupBy = "Clusters2")

footprint <- getFootprints(
  ArchRProj = Projatac10, 
  positions = motifPositions[markerMotifs], 
  groupBy = "Clusters2"
)

#Task 10.2: Normalization for Tn5 Bias:
#Task 10.2.1: Performing Normalization for Tn5 Bias:

plotFootprints(
  seFoot = footprint,
  ArchRProj = Projatac10, 
  normMethod = "Divide",
  plotName = "Footprints-Divide-Bias",
  addDOC = FALSE,
  smoothWindow = 5
)

#Task 11: Co-accessibility:
#Task 11.1: Computing co-accessibility of the peaks:

Projatac11 <- addCoAccessibility(
  ArchRProj = Projatac10,
  reducedDims = "Harmony"
)

CA <- getCoAccessibility(
  ArchRProj = Projatac11,
  corCutOff = 0.5,
  resolution = 1,
  returnLoops = FALSE
)

metadata(CA)[[1]]

#Task 11.2: Identifying potential enhancers:

plot_co <- plotBrowserTrack(
  ArchRProj = Projatac11, 
  groupBy = "Clusters2", 
  geneSymbol = markerGenes_int,
  upstream = 50000,
  downstream = 50000,
  loops = getCoAccessibility(Projatac11)
)

