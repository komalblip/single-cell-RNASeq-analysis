## scRNASeq pipeline tutorial

##=======================================================================================================================

#1. Setting up the script and loading the data

## Setting up the environment
rm(list = ls(all.names = TRUE)) # all the objects including hidden objects will be cleared
gc() # free up memory and report memory usage

# Loading relevant packages
library(Seurat)
library(tidyverse)

# set input path
path <- "C:/single-cell-RNASeq" 
setwd(path)

# creating a folder for figures
dir.create("figures", showWarnings = FALSE)

list.files(path) #Check whether the file containing the dataset is displayed
set.seed(42)

# Import data

# Data retrieved from GEO accession number: GSE335819, sample ID: GSM9821637

nsiim_sm <- Read10X_h5(filename = "GSM9821637_29125sample_filtered_feature_bc_matrix.h5") 
str(nsiim_sm) # checking the multiple modalities (list of matrices)
# the above step shows that the object is a list of matrices containing data
cts <- nsiim_sm #assigning the object to counts
# the cts object is of the type 'Large dgMatrix' which is sparse matrix
## Note: a sparse matrix represents 0s as dots in order to save memory and enable faster processing

##====================================================================================================================================

#2. Creating Seurat object

## Initializing Seurat object (raw, not normalized)

nsiim_seu <- CreateSeuratObject(counts = cts, project = 'NSIIM', min.cells = 3, min.features = 200)

# the above step converts the count matrix to Seurat object
# The above step enables specifying of counts, project name, and selection of min cells and min features to be considered

str(nsiim_seu)

##====================================================================================================================================


#3. Quality Control

# We want to remove the cells with very low number of unique genes detected as they are probably droplets
# We also want to remove the cells with very high number of unique genes as they are probably doublets
# we want to filter cells with high percentage of mitochondrial genes

## percent mt ## Calculating the percentage of mitochondrial genes for each cell

nsiim_seu[['percent_mt']] <- PercentageFeatureSet(nsiim_seu, pattern = '^MT-') #'MT' in humans and 'mt' in mouse
View(nsiim_seu@meta.data) 

#Low nFeatureRNA for a cell indicates that it may be dead or an empty droplet
#High nCount_RNA and/or nFeature_RNA indicates the cell may be a doublet or multiplet

## Visualizing the QC matrix

qc_plot <- VlnPlot(nsiim_seu, features = c("nCount_RNA", "nFeature_RNA", "percent_mt"), ncol = 3) #Visualize different metadata metrics

qc_plot

# Visualizing the regression line to see whether there is a linear relationship between metrics
scatter_plotqc <- FeatureScatter(nsiim_seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = 'lm')

scatter_plotqc

# We are seeing the number of genes against their respective unique features

#4. # Filtering========================================================================================================================================

# cells in the lower right corner have a high molecule count but low number of unique features
# cells in the top left corner of the plot have high number of genes, but they are not deeply sequenced enough
# hence we need to filter the cells in the lower right and top left of the scatter plot

nsiim_seu <- subset(nsiim_seu, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent_mt < 5)

#5. Normalization=============================================================================================================================================

nsiim_seu <- NormalizeData(nsiim_seu)
str(nsiim_seu)

#6. Identifying highly variable features=============================================================================================================================================

# this step calculates the genes that have high cell-to-cell variation in the dataset

nsiim_seu <- FindVariableFeatures(nsiim_seu, selection.method = 'vst', nfeatures = 2000)

# Identify the top 10 HVGs
top10 <- head(VariableFeatures(nsiim_seu), 10)
top10_plot <- VariableFeaturePlot(nsiim_seu)
LabelPoints(plot = top10_plot, points = top10, repel = TRUE)

#7. Scaling=============================================================================================================================================

# this step removes unwanted sources of variation

all_genes <- rownames(nsiim_seu)
nsiim_seu <- ScaleData(nsiim_seu, features = all_genes)
View(nsiim_seu@assays$RNA)

#8. Dimensionality reduction=============================================================================================================================================

## PCA: it allows to summarize the gene expression data across any genes into principal components (PCs). this narrows down the gene expression data
nsiim_seu <- RunPCA(nsiim_seu, features = VariableFeatures(nsiim_seu))
print(nsiim_seu[['pca']], dims = 1:5, nFeatures = 5)

heatmap_pca <- DimHeatmap(nsiim_seu, dims = 1, cells = 500, balanced = TRUE)

heatmap_pca

dim_plotpca <- DimPlot(nsiim_seu, reduction = "pca") + NoLegend() #Visualizing the first few principle components

dim_plotpca

# PC1 can be used to group cells with a similar gene expression profile

## Determine dimensionality of data

elbow_dimplot <- ElbowPlot(nsiim_seu)
elbow_dimplot


#9. Clustering=============================================================================================================================================

# Clustering is an exploratory data analysis technique that help us get an idea about the structure of the data

nsiim_seu <- FindNeighbors(nsiim_seu, dims = 1:15)
nsiim_seu <- FindClusters(nsiim_seu, resolution = c(0.1, 0.3, 0.5, 0.7, 1))
View(nsiim_seu@meta.data)

# K-nearest neighbours using FindNeighbors() will compute the clusters using first 15 PCs
# Graph clustering using FindClusters() will assign each cell a number, depending on the cluster they belong to

Cluster_plot <- DimPlot(nsiim_seu, group.by = 'RNA_snn_res.0.1', label = TRUE)

Cluster_plot

Idents(nsiim_seu) <- 'RNA_snn_res.0.1' # set identity of clusters

#10. UMAP Dimensionality reduction method=============================================================================================================================================

# non-linear dimensionality reduction methods 

nsiim_seu <- RunUMAP(nsiim_seu, dims = 1:15)
umap_plot <- DimPlot(nsiim_seu, reduction = 'umap')
umap_plot

#11. Finding markers=============================================================================================================================================

# marker genes are genes that are expressed significantly more in one cluster
# these genes help identify the biological identity of each cluster
# since different cell types express different sets of genes

markers <- FindAllMarkers(
  nsiim_seu, only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
head(markers)

# Saving output file
write.csv(markers,
          "cluster_markers.csv",
          row.names = FALSE)

#11. Saving the data

saveRDS(nsiim_seu, file = "nsiim_seu.RDS")
