#Data Pre-processing and Analysis

#Task 1: Pre-processing steps
#Task 1.1: Loading the data 

BMMC_D1T1 <- readRDS("~/SingleCell Bioinfo Project/scbi_ds1/GSM4138872_scRNA_BMMC_D1T1.rds")
BMMC_D1T2 <- readRDS("~/SingleCell Bioinfo Project/scbi_ds1/GSM4138873_scRNA_BMMC_D1T2.rds")
CD34_D2T1 <- readRDS("~/SingleCell Bioinfo Project/scbi_ds1/GSM4138874_scRNA_CD34_D2T1.rds")
CD34_D3T1 <- readRDS("~/SingleCell Bioinfo Project/scbi_ds1/GSM4138875_scRNA_CD34_D3T1.rds")

#Importing the Package 'Seurat'

library(Seurat)

#Constructing Seurat Object

BMMC_D1T1 <- CreateSeuratObject(counts = BMMC_D1T1)

BMMC_D1T2 <- CreateSeuratObject(counts = BMMC_D1T2)

CD34_D2T1 <- CreateSeuratObject(counts = CD34_D2T1)

CD34_D3T1 <- CreateSeuratObject(counts = CD34_D3T1)

#Task 1.2: Adding corresponding meta-data the data

BMMC_D1T1 <- Seurat::AddMetaData(BMMC_D1T1, metadata = "D1", col.name = "Donor")
BMMC_D1T2 <- Seurat::AddMetaData(BMMC_D1T2, metadata = "D1", col.name = "Donor")
CD34_D2T1 <- Seurat::AddMetaData(CD34_D2T1, metadata = "D2", col.name = "Donor")
CD34_D3T1 <- Seurat::AddMetaData(CD34_D3T1, metadata = "D3", col.name = "Donor")

BMMC_D1T1 <- Seurat::AddMetaData(BMMC_D1T1, metadata = "T1", col.name = "Replicate")
BMMC_D1T2 <- Seurat::AddMetaData(BMMC_D1T2, metadata = "T2", col.name = "Replicate")
CD34_D2T1 <- Seurat::AddMetaData(CD34_D2T1, metadata = "T1", col.name = "Replicate")
CD34_D3T1 <- Seurat::AddMetaData(CD34_D3T1, metadata = "T1", col.name = "Replicate")

BMMC_D1T1 <- Seurat::AddMetaData(BMMC_D1T1, metadata = "F", col.name = "Sex")
BMMC_D1T2 <- Seurat::AddMetaData(BMMC_D1T2, metadata = "F", col.name = "Sex")
CD34_D2T1 <- Seurat::AddMetaData(CD34_D2T1, metadata = "M", col.name = "Sex")
CD34_D3T1 <- Seurat::AddMetaData(CD34_D3T1, metadata = "F", col.name = "Sex")

#Task 1.3: Finding number of cells and genes in the sample and expression-matrix, respectively

BMMC_D1T1
BMMC_D1T2
CD34_D2T1
CD34_D3T1

#Week - 2

#Task 2: Pre-Processing steps
#Task 2.1: 
#Quality Control - Calculating percentage of mitochondrial genes 

BMMC_D1T1[["percent_1.mt"]] <- PercentageFeatureSet(BMMC_D1T1, pattern = "^MT-")

BMMC_D1T2[["percent_2.mt"]] <- PercentageFeatureSet(BMMC_D1T2, pattern = "^MT-")

CD34_D2T1[["percent_3.mt"]] <- PercentageFeatureSet(CD34_D2T1, pattern = "^MT-")

CD34_D3T1[["percent_4.mt"]] <- PercentageFeatureSet(CD34_D3T1, pattern = "^MT-")

BMMC_D1T1[["percent_1.mt"]]
BMMC_D1T2[["percent_2.mt"]]
CD34_D2T1[["percent_3.mt"]]
CD34_D3T1[["percent_4.mt"]]

#plotting Violon plot to visualize QC metrics

library(ggplot2)

V1_plot <- VlnPlot(BMMC_D1T1, features = c("nFeature_RNA", "nCount_RNA", "percent_1.mt"), ncol = 3)
ggsave(filename = "V1_plot.png", plot = V1_plot, width = 7, height = 3.5)

V2_plot <- VlnPlot(BMMC_D1T2, features = c("nFeature_RNA", "nCount_RNA", "percent_2.mt"), ncol = 3)
ggsave(filename = "V2_plot.png", plot = V2_plot, width = 7, height = 3.5)

V3_plot <- VlnPlot(CD34_D2T1, features = c("nFeature_RNA", "nCount_RNA", "percent_3.mt"), ncol = 3)
ggsave(filename = "V3_plot.png", plot = V3_plot, width = 7, height = 3.5)

V4_plot <- VlnPlot(CD34_D3T1, features = c("nFeature_RNA", "nCount_RNA", "percent_4.mt"), ncol = 3)
ggsave(filename = "V4_plot.png", plot = V4_plot, width = 7, height = 3.5)

#Filtering the data
#Parameters used for filtering, why, and how? - Parameters used for filtering the data are nFeature_RNA, nCount_RNA. We are selecting these parameters to remove the outliers that will make the downstream analysis effective.

BMMC_D1T1 <- subset(BMMC_D1T1, subset = nFeature_RNA > 500 & nFeature_RNA < 2000 & nCount_RNA > 1200 & nCount_RNA < 3000)

BMMC_D1T2 <- subset(BMMC_D1T2, subset = nFeature_RNA > 500 & nFeature_RNA < 2000 & nCount_RNA > 1200 & nCount_RNA < 3000)

CD34_D2T1 <- subset(CD34_D2T1, subset = nFeature_RNA > 300 & nFeature_RNA < 3900)

CD34_D3T1 <- subset(CD34_D3T1, subset = nFeature_RNA > 300 & nFeature_RNA < 2800 & nCount_RNA > 300 & nCount_RNA < 5100)

#Task 2.2 (A)
#Merging all four samples into one dataset - without batch-correction

Merged_Datasets <- merge(x = BMMC_D1T1, y = list(BMMC_D1T2, CD34_D2T1, CD34_D3T1))
View(Merged_Datasets@meta.data)
saveRDS(Merged_Datasets, file = "Merged_Datasets.rds")

#Normalizing merged data
#Which normalization is used by Seurat by default? - The global-scaling normalization method named 'LogNormalize' has been used by the Seurat by default for the normalization. 

library(DoubletFinder)

Merged_Datasets <- NormalizeData(Merged_Datasets)

#Feature selection of merged data

Merged_Datasets <- FindVariableFeatures(Merged_Datasets, selection.method = "vst", nfeatures = 2000)

#Scaling the merged data

all.genes <- rownames(Merged_Datasets)
Merged_Datasets <- ScaleData(Merged_Datasets, features = all.genes)

#Performing Linear Dimensional Reduction - PCA

Merged_Datasets <- RunPCA(Merged_Datasets, features = VariableFeatures(object = Merged_Datasets))
print(Merged_Datasets[["pca"]], dims = 1:5, nfeatures = 5)

#Determining the dimension of dataset

EM_plot <- ElbowPlot(Merged_Datasets)
ggsave(filename = "EM_plot.png", plot = EM_plot, width = 7, height = 4)

#Task 3.2 Performing Clustering for merged dataset

Merged_Datasets <- FindNeighbors(Merged_Datasets, dims = 1:10)
Merged_Datasets <- FindClusters(Merged_Datasets, resolution = 0.3)

#Performing Non-Dimensional Reduction

Merged_Datasets <- RunUMAP(Merged_Datasets, dims = 1:10)
DIM_plot <- DimPlot(Merged_Datasets, reduction = "umap")
ggsave(filename = "DIM_plot.png", plot = DIM_plot, width = 7, height = 4)

#Performing DoubletFinder to examine the doublets present in the merged dataset

sweep.res.list_merged <- paramSweep_v3(Merged_Datasets, PCs = 1:10, sct = FALSE)
sweep.stats_merged <- summarizeSweep(sweep.res.list_merged, GT = FALSE)
bcmvn_merged <- find.pK(sweep.stats_merged)
GG_plot <- ggplot(bcmvn_merged,aes(pK, BCmetric, group = 1)) +
  geom_point() +
  geom_line()
ggsave(filename = "GG_plot.png", plot = GG_plot, width = 7, height = 4)
annotations <- Merged_Datasets@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.075*nrow(Merged_Datasets@meta.data))
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
Merged_Datasets <- doubletFinder_v3(Merged_Datasets, PCs = 1:10, pN = 0.25, pK = 0.09, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
Merged_Datasets <- subset(Merged_Datasets, cells = rownames(Merged_Datasets@meta.data)[which(Merged_Datasets@meta.data
                                                                                             $DF.classifications_0.25_0.09_1183 == "Singlet")])
table(Merged_Datasets@meta.data$DF.classifications_0.25_0.09_1183)
View(Merged_Datasets@meta.data)

#Normalizing data

Merged_Datasets <- NormalizeData(Merged_Datasets)

#Visualizing clusters

DM1_plot <- DimPlot(Merged_Datasets, label = TRUE)
ggsave(filename = "DM1_plot.png", plot = DM1_plot, width = 7, height = 4)

#Splitting the data

Merged_Datasets.list <- SplitObject(Merged_Datasets, split.by = "orig.ident")

#Normalizing and identifying variable features

for (i in 1:length(Merged_Datasets.list)) {
  Merged_Datasets.list[[i]] <- NormalizeData(object = Merged_Datasets.list[[i]])
  Merged_Datasets.list[[i]] <- FindVariableFeatures(object = Merged_Datasets.list[[i]])
}

#Selecting features that are repeatedly variable across datasets

Features <- SelectIntegrationFeatures(object.list = Merged_Datasets.list)

#Task 2.2 (B) Performing Seurat Integration Method as Batch Correction
#Is Batch-Correction necessary? If yes, name the parameters and explain (with the necessary plots)
#Why a correction for this parameter may be necessary. 

Anchors <- FindIntegrationAnchors(object.list = Merged_Datasets.list, anchor.features = Features)

Merged_Datasets.integrated <- IntegrateData(anchorset = Anchors)
DefaultAssay(Merged_Datasets.integrated) <- "integrated"

#Performing integrated analysis

Merged_Datasets.integrated <- ScaleData(Merged_Datasets.integrated, verbose = FALSE)
Merged_Datasets.integrated <- RunPCA(Merged_Datasets.integrated, npcs = 30, verbose = FALSE)
Merged_Datasets.integrated <- RunUMAP(Merged_Datasets.integrated, reduction = "pca", dims = 1:30)
#saveRDS(Merged_Datasets.integrated, file = "Merged_Datasets1.rds")

#Visualizing

plot1 <- DimPlot(Merged_Datasets.integrated, reduction = "umap", group.by = "orig.ident")
plot2 <- DimPlot(Merged_Datasets.integrated, reduction = "umap", label = TRUE, repel = TRUE)
Int_DM_plot <- plot1 + plot2
ggsave(filename = "Int_DM_plot.png", plot = Int_DM_plot, width = 7, height = 4)

#Visualizing two conditions side-by-side

Two_DM_plot <- DimPlot(Merged_Datasets.integrated, reduction = "umap",
                       split.by = "orig.ident")
ggsave(filename = "Two_DM_plot.png", plot = Two_DM_plot, width = 7, height = 4)

saveRDS(Merged_Datasets.integrated, file = "Merged_Int_Datasets.rds")
View(Merged_Datasets.integrated@meta.data)
Merged_Datasets.integrated <- Merged_Int_Datasets

#Week 3

#Importing the library: SingleR

library(SingleR)

#Automatic Annotation

Ref <- HumanPrimaryCellAtlasData()
Ref
colData(Ref)

#Creating a column for the cell types in our integrated dataset

Results <- SingleR(test = as.SingleCellExperiment(Merged_Datasets.integrated),
                   ref = Ref, labels = Ref$label.main)

Results

Merged_Datasets.integrated$singlr_labels <- Results$labels
Merged_Datasets.integrated[[]]

#Plotting UMAP for the automatic annotation
Cells_plot <- DimPlot(Merged_Datasets.integrated, reduction = 'umap', 
                      group.by = 'singlr_labels', label = TRUE)
ggsave(filename = "Cells_plot.png", plot = Cells_plot, width = 7, height = 4)


DefaultAssay(Merged_Datasets.integrated) <- "RNA"

#Finding markers for each clusters in our integrated dataset - Differential expression

Int_cluster.markers <- FindAllMarkers(Merged_Datasets.integrated, min.pct = 0.20)

View(Int_cluster.markers)

#Cluster 0

CLP <- FeaturePlot(Merged_Datasets.integrated, features = 'IL7R', label = TRUE)
ggsave(filename = 'CLP.png', plot = CLP, width = 7, height = 4)

#Cluster 1

GMP <- FeaturePlot(Merged_Datasets.integrated, features = 'ELANE', label = TRUE)
ggsave(filename = 'GMP.png', plot = GMP, width = 7, height = 4)

#Cluster 2

BASO <- FeaturePlot(Merged_Datasets.integrated, features = 'GATA2', label = TRUE)
ggsave(filename = 'BASO.png', plot = BASO, width = 7, height = 4)

#Cluster 3, 6

CD4 <- FeaturePlot(Merged_Datasets.integrated, features = c('CD3D', 'CD3E'), label = TRUE)
ggsave(filename = 'CD4.png', plot = CD4, width = 7, height = 4)

#Cluster 4

LMPP <- FeaturePlot(Merged_Datasets, features = c('CD34', 'CD38', 'CA1',
                                                  'KIT', 'CSF3R'), label = TRUE)
ggsave(filename = 'LMPP.png', plot = LMPP, width = 7, height = 4)

#Cluster 5

ERY <- FeaturePlot(Merged_Datasets.integrated, features = c('GATA1', 'HBB', 'HBA1', 'HBA2'),
                   label = TRUE)
ggsave(filename = 'ERY.png', plot = ERY, width = 7, height = 4)

#Cluster 7, 9

pDC <- FeaturePlot(Merged_Datasets.integrated, features = c('IRF4', 'IRF7', 'IRF8'), label = TRUE)
ggsave(filename = 'pDC.png', plot = pDC, width = 7, height = 4)

#Cluster 8

HSC <- FeaturePlot(Merged_Datasets.integrated, features = c('CD34', 'CD38', 'KIT'), label = TRUE)
ggsave(filename = 'HSC.png', plot = HSC, width = 7, height = 4)

#Cluster 10, 12, 13

B_Cell <- FeaturePlot(Merged_Datasets.integrated, features = c('CD19', 'CD38'), label = TRUE)
ggsave(filename = 'B_Cell.png', plot = B_Cell, width = 7, height = 4)

#Cluster 11

CD14 <- FeaturePlot(Merged_Datasets.integrated, features = c('CD14', 'CCL3', 'CCL4'), label = TRUE)
ggsave(filename = 'CD14.png', plot = CD14, width = 7, height = 4)

#Naming the clusters with corresponding cell types

Merged_Datasets.integrated <- RenameIdents(Merged_Datasets.integrated, c("0" = "CLP", "1" = "GMP", "2" = "BASO", 
                                                                         "3" = "CD4", "4" = "LMPP", "5" = "ERY",
                                                                         "6" = "CD4", "7" = "pDC",
                                                                         "8" = "HSC", "9" = "pDC", "10" = "B_Cell",
                                                                         "11" = "CD14", "12" = "B_Cell", "13" = "B_Cell"))

#Plotting UMAP for the manually annotated clusters

Cluster_plot <- DimPlot(Merged_Datasets.integrated, reduction = "umap", label = TRUE,
                        pt.size = 0.5) + NoLegend()
ggsave(filename = 'Cluster_plot.png', plot = Cluster_plot, width = 7, height = 4)

#Plotting Violon plot for the 3 specific marker genes: CD34, MZB1, ELANE

CD34_plot <- VlnPlot(Merged_Datasets.integrated, features = "CD34")
ggsave(filename = 'CD34_plot.png', plot = CD34_plot, width = 7, height = 4)

MZB1_plot <- VlnPlot(Merged_Datasets.integrated, features = "MZB1")
ggsave(filename = 'MZB1_plot.png', plot = MZB1_plot, width = 7, height = 4)

ELANE_plot <- VlnPlot(Merged_Datasets.integrated, features = "ELANE")
ggsave(filename = 'ELANE_plot.png', plot = ELANE_plot, width = 7, height = 4)


saveRDS(Merged_Datasets.integrated, file = "Merged_Int_Datasets.rds")
