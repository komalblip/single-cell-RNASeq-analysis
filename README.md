# Single-Cell RNA-Seq Analysis of Glioblastoma (GSE301788)

## Overview
This project performs an end-to-end single-cell RNA sequencing (scRNA-seq) analysis in R using Seurat on a publicly available glioblastoma (GBM) dataset of subventricular-zone origin (**GEO Accession: [GSE301788]((https://ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301788)**)). The workflow covers quality control, normalization, dimensionality reduction, graph-based clustering, marker gene identification, and transcriptional state scoring (AddModuleScore).

---

## Biological Question
What distinct malignant cell states and tumor microenvironment subpopulations exist within subventricular-zone glioblastoma (GSE301788), and how do their transcriptional signatures vary across clusters?

---

## Dataset
- *Source:* Gene Expression Omnibus (GEO) — Accession: [GSE301788](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301788)
- *Context:* Single-cell transcriptomic profiling of human glioblastoma (GBM) of subventricular-zone origin
- *Data Format:* Feature-barcode count matrix processed into a Seurat object

---

## Workflow & Methods
1. *Quality Control & Filtering:* Filtered low-quality cells and potential doublets based on detected gene counts (nFeature_RNA), total UMI counts (nCount_RNA), and mitochondrial transcript percentage (percent.mt).
2. *Normalization & Feature Selection:* Applied log-normalization (NormalizeData), identified highly variable genes (FindVariableFeatures), and scaled expression values (ScaleData).
3. *Dimensionality Reduction & Clustering:* Performed Principal Component Analysis (RunPCA), constructed a shared nearest-neighbor (SNN) graph (FindNeighbors), ran graph-based clustering (FindClusters), and generated UMAP embeddings (RunUMAP).
4. *Marker Gene Identification & State Scoring:* Identified cluster-specific markers via Wilcoxon rank-sum testing (FindAllMarkers) and evaluated transcriptional program activity across clusters using AddModuleScore.

---

## Key Results

> Update image paths below to match your exact filenames in plots/.

### 1. Quality Control & Cellular Clustering (UMAP)
![QC Violin Plot](plots/qc_violin_plot.png)
![UMAP Clusters](plots/umap_clusters.png)
* *Takeaway:* Post-QC cells resolved into transcriptionally distinct clusters on UMAP, separating malignant tumor populations from surrounding microenvironment compartments.

### 2. Cluster Markers & Transcriptional State Scoring
![Marker DotPlot](plots/marker_dotplot.png)
![Module Score FeaturePlot](plots/module_score_umap.png)
* *Takeaway:* Differential marker profiling and AddModuleScore highlighted distinct lineage and transcriptional states across GBM subpopulations.

---

## Repository Structure

```text
single-cell-RNASeq-analysis/
├── data/                 # Raw/processed count matrices and metadata
├── scripts/
│   └── seurat_analysis.R # Main R analysis script (rename to match your file)
├── results/              # Cluster marker tables and module score exports
├── plots/                # QC plots, UMAP embeddings, marker plots, and module score visuals
└── README.md


