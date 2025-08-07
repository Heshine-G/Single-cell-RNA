#spatial Transcriptomics

set.seed(17)

#Importing the libraries:

library(Seurat)
library(dplyr)
library(SCDC)
library(ggplot2)
library(readr)

#Week 1

#Task 1: Spatial Transcriptomics Data in Seurat
#Task 1.1: Loading the data

#Read in the image files
image1 <- Read10X_Image("Section_1/spatial/") 
image2 <- Read10X_Image("Section_2/spatial/") 

#Read the data 1
spatial_data1 <- Load10X_Spatial(data.dir = "Section_1/", 
                           "V1_Mouse_Brain_Sagittal_Posterior_filtered_feature_bc_matrix.h5", 
                           slice = "slice1",image = image1 ) 

#Set the ident for data 1
spatial_data1 <- SetIdent(spatial_data1,value = "slice1")

#Read the data 2
spatial_data2 <- Load10X_Spatial(data.dir = "Section_2/", 
                           "V1_Mouse_Brain_Sagittal_Posterior_Section_2_filtered_feature_bc_matrix.h5", 
                           slice = "slice2",image = image2 ) 

#Set the ident for data 2
spatial_data2 <- SetIdent(spatial_data2,value = "slice2") 

#Task 1.2
#Inspecting the Seurat object
spatial_data1
spatial_data2

#Inspecting the gene expression data
spatial_data1@assays
spatial_data2@assays

#Inspecting the tissue images
spatial_data1@images
spatial_data2@images

#Visualizing gene expression of 2 random genes in the data
sp1_gene <- SpatialFeaturePlot(spatial_data1, features = c("Mrpl15", "Xkr4"), 
                               pt.size.factor = 1, alpha = c(0.1, 1))
sp2_gene <- SpatialFeaturePlot(spatial_data2, features = c("Lypla1", "Gm1992"),  
                               pt.size.factor = 1, alpha = c(0.1, 1))

#Task 2: Data Preprocessing:
#Task 2.1: Filtering:

#Quality Control - Calculating percentage of mitochondrial genes 
spatial_data1$percent.mito <- PercentageFeatureSet(spatial_data1, pattern = "^mt-")
spatial_data2$percent.mito <- PercentageFeatureSet(spatial_data2, pattern = "^mt-")

plot1 <- SpatialFeaturePlot(spatial_data1, "nCount_Spatial")
plot2 <- SpatialFeaturePlot(spatial_data2, "nCount_Spatial")

plot3 <- SpatialFeaturePlot(spatial_data1, "percent.mito")
plot4 <- SpatialFeaturePlot(spatial_data2, "percent.mito")

#plotting Violon plot to visualize QC metrics
vln_plot1 <- VlnPlot(spatial_data1, features = c("nFeature_Spatial", 
                                                 "nCount_Spatial", "percent.mito"), 
                     pt.size = 0.1, ncol = 3) + NoLegend() 

vln_plot2 <- VlnPlot(spatial_data2, features = c("nFeature_Spatial", 
                                                 "nCount_Spatial", "percent.mito"), 
                     pt.size = 0.1, ncol = 3) + NoLegend()

#Filtering
spatial_data1 <- subset(spatial_data1, subset = nFeature_Spatial < 8500 & 
                          nCount_Spatial < 50200 & percent.mito < 29)
spatial_data2 <- subset(spatial_data2, subset = nFeature_Spatial < 8500 & 
                          nCount_Spatial < 50200 & percent.mito < 29)

#Plotting Violin plot to visualize the filtered datasets
vln_plot3 <- VlnPlot(spatial_data1, features = c("nFeature_Spatial", 
                                                 "nCount_Spatial", "percent.mito"), 
                     pt.size = 0.1, ncol = 3) + NoLegend() 

vln_plot4 <- VlnPlot(spatial_data2, features = c("nFeature_Spatial", 
                                                 "nCount_Spatial", "percent.mito"), 
                     pt.size = 0.1, ncol = 3) + NoLegend()

#Task 2.2: Apply SCTransform
#Apply SCTransform - Normalizing the data
spatial_data1 <- SCTransform(spatial_data1, assay="Spatial", verbose = FALSE)
spatial_data2 <- SCTransform(spatial_data2, assay="Spatial", verbose = FALSE)

#Task 3: Dimensionality reduction, clustering and visualization
#Task 3.1: Dimensionality Reduction
#Performing Linear Dimensional Reduction - PCA
spatial_data1 <- RunPCA(spatial_data1, assay = "SCT", verbose = FALSE) 
spatial_data2 <- RunPCA(spatial_data2, assay = "SCT", verbose = FALSE) 

#Determining the dimension of dataset
elbow_plot1 <- ElbowPlot(spatial_data1, ndims = 50) 

elbow_plot2 <- ElbowPlot(spatial_data2, ndims = 50) 

#Task 3.2: Clustering
#Performing Clustering 
spatial_data1 <- FindNeighbors(spatial_data1, reduction = "pca", dims = 1:42) 
spatial_data2 <- FindNeighbors(spatial_data2, reduction = "pca", dims = 1:42) 

spatial_data1 <- FindClusters(spatial_data1, verbose = FALSE)
spatial_data2 <- FindClusters(spatial_data2, verbose = FALSE)

spatial_data1 <- RunUMAP(spatial_data1, reduction = "pca", dims = 1:41)
spatial_data2 <- RunUMAP(spatial_data2, reduction = "pca", dims = 1:42)

#Visualizing the cluster in Dimplot
dimplot1 <- SpatialDimPlot(spatial_data1, label = TRUE, label.size = 3)
sdim_plot1 <- DimPlot(spatial_data1, reduction = "umap",label = TRUE)

dimplot2 <- SpatialDimPlot(spatial_data2, label = TRUE, label.size = 3)
sdim_plot2 <- DimPlot(spatial_data2, reduction = "umap",label = TRUE)

dimplot1+sdim_plot1
dimplot2+sdim_plot2

#Week 2

#Task 4: Differential Expression Analysis
#Task 4.1: DEG analysis based on clustering
de_markers <- FindAllMarkers(spatial_data1)
SFeat_Plot1 <- SpatialFeaturePlot(object = spatial_data1, 
                                  features = rownames(de_markers)[1:3], 
                                  alpha = c(0.1, 1), ncol = 3)

#Task 4.2: DEG analysis based on spatial patterning
spatial_data1 <- FindSpatiallyVariableFeatures(spatial_data1, assay = "SCT", 
                                               features = VariableFeatures(spatial_data1)
                                               [1:20], selection.method = "markvariogram")

#3 spatially variable features
top.features <- head(SpatiallyVariableFeatures(spatial_data1, 
                                               selection.method = "markvariogram"), 3)
Top3_feat <- SpatialFeaturePlot(spatial_data1, features = top.features, 
                                ncol = 3, alpha = c(0.1, 1))

#Task 5: Merging the data
#Task 5.1: Merging without Batch Correction
merged.data <- merge(spatial_data1, spatial_data2)

#Necessary Pre-Processing steps
#SCTransform
merged.data <- SCTransform(merged.data, assay="Spatial", verbose = FALSE)

#Dimensionality Reduction 
merged.data<- RunPCA(merged.data, assay = "SCT", verbose = FALSE)
elbow_plot3 <- ElbowPlot(merged.data, ndims = 50)

#clustering
merged.data <- FindNeighbors(merged.data, dims = 1:43)
merged.data <- FindClusters(merged.data, verbose = FALSE)
merged.data <- RunUMAP(merged.data, reduction = "pca", dims = 1:43)

#dimplot
dimplot3 <- DimPlot(merged.data, reduction = "umap", label = TRUE)

#Spatial DimPlot
sdim_plot3 <- SpatialDimPlot(merged.data, label = TRUE, label.size = 3)

#Task 5.2: Merging with Batch Correction
mergedata_int.list <- list(spatial_data1, spatial_data2)

#SCTransform
mergedata_int.list <- lapply(X = mergedata_int.list, FUN = function(x) {
  x <- SCTransform(x, assay = "Spatial")
})

#Intergration
features <- SelectIntegrationFeatures(object.list = mergedata_int.list)
mergedata_int.list <- PrepSCTIntegration(object.list = mergedata_int.list, 
                                         anchor.features = features)
immune.anchors <- FindIntegrationAnchors(object.list = mergedata_int.list,
                                         normalization.method = "SCT", 
                                         anchor.features = features)
immune.integrated.sct <- IntegrateData(anchorset = immune.anchors, normalization.method = "SCT")

#Dimensionality Reduction
immune.integrated.sct <- RunPCA(immune.integrated.sct, assay = "integrated")
Elbow_plot4 <- ElbowPlot(immune.integrated.sct, ndims = 50) 
immune.integrated.sct <- RunUMAP(immune.integrated.sct, reduction = "pca", dims = 1:43)

#Clustering
immune.integrated.sct <- FindNeighbors(immune.integrated.sct, reduction = "pca", dims = 1:43)
immune.integrated.sct <- FindClusters(immune.integrated.sct)

#Dimplot
dimplot4 <- DimPlot(immune.integrated.sct, reduction = "umap", label = TRUE)

#Spatial dimplot
sdim_plot4 <- SpatialDimPlot(immune.integrated.sct, label = TRUE, label.size = 3)