# data source: https://www.10xgenomics.com/resources/datasets/10-k-human-pbm-cs-multiome-v-1-0-chromium-controller-1-standard-2-0-0         

install.packages("Seurat")
install.packages("patchwork")
install.packages("hdf5r")
#git clone https://github.com/mojaveazure/seurat-disk
install.packages("D:/Biomac_training/Biomac_training_Single_cell/training_data_seurat/seurat-disk", repos = NULL, type = "source")

# load libraries
library(Seurat)
library(SeuratObject)
library(tidyverse)
library(hdf5r)
library(patchwork)
library(SeuratDisk)
#.mtx star_solo generated
mtx_star <- ReadMtx(mtx = "", features = "feature.tsv", cells = "barcodes.tsv")
Seurat_star  <- CreateSeuratObject(counts = mtx_star )

setwd("D:/Biomac_training/Biomac_training_Single_cell/training_data_seurat")


# Load the test dataset ##Non-Small Cell Lung Cancer
test.m.sparse <- Read10X_h5(filename = '20k_NSCLC_DTC_3p_nextgem_intron_Multiplex_count_raw_feature_bc_matrix.h5')
str(test.m.sparse)
cts <-  test.m.sparse$`Gene Expression`



# Initialize the Seurat object with the raw (non-normalized data).
test.m.sparse.seurat.obj <- CreateSeuratObject(counts = cts, project = "NSCLC", min.cells = 3, min.features = 200)
str(test.m.sparse.seurat.obj)
test.m.sparse.seurat.obj

# 1. QC -------
View(test.m.sparse.seurat.obj@meta.data)
# % MT reads
test.m.sparse.seurat.obj[["percent.mt"]] <- PercentageFeatureSet(test.m.sparse.seurat.obj, pattern = "^MT-")
View(test.m.sparse.seurat.obj@meta.data)

VlnPlot(test.m.sparse.seurat.obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
FeatureScatter(test.m.sparse.seurat.obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = 'lm')

##alternative

FeatureScatter(
  test.m.sparse.seurat.obj, 
  feature1= "nCount_RNA", feature2 = "nFeature_RNA"
)

# 2. Filtering -----------------
test.m.sparse.seurat.obj <- subset(test.m.sparse.seurat.obj, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & 
                             percent.mt < 5)

# 3. Normalize data ----------

test.m.sparse.seurat.obj <- NormalizeData(test.m.sparse.seurat.obj)
str(nsclc.seurat.obj)


# 4. Identify highly variable features --------------
test.m.sparse.seurat.obj <- FindVariableFeatures(test.m.sparse.seurat.obj, selection.method = "vst", nfeatures = 2000)

# Identify the 20 most highly variable genes
top20 <- head(VariableFeatures(test.m.sparse.seurat.obj), 20)
view(top20)
# plot variable features with and without labels (highly variables features)
plot1 <- VariableFeaturePlot(test.m.sparse.seurat.obj)
LabelPoints(plot = plot1, points = top20, repel = TRUE)


# 5. Scaling -------------
all.genes <- rownames(test.m.sparse.seurat.obj)
test.m.sparse.seurat.obj <- ScaleData(test.m.sparse.seurat.obj, features = all.genes)

str(test.m.sparse.seurat.obj)

# 6. Perform Linear dimensionality reduction --------------
test.m.sparse.seurat.obj <- RunPCA(test.m.sparse.seurat.obj, features = VariableFeatures(object = test.m.sparse.seurat.obj))

# visualize PCA results
print(test.m.sparse.seurat.obj[["pca"]], dims = 1:5, nfeatures = 5)
DimHeatmap(test.m.sparse.seurat.obj, dims = 1, cells = 500, balanced = TRUE)


# determine dimensionality of the data
ElbowPlot(test.m.sparse.seurat.obj)

##cluster the cells
# 7. Clustering ------------
test.m.sparse.seurat.obj <- FindNeighbors(test.m.sparse.seurat.obj, dims = 1:15)

# understanding resolution
test.m.sparse.seurat.obj <- FindClusters(test.m.sparse.seurat.obj, resolution = c(0.1))
View(test.m.sparse.seurat.obj@meta.data)

DimPlot(test.m.sparse.seurat.obj, group.by = "RNA_snn_res.0.1", label = TRUE)

# setting identity of clusters
Idents(test.m.sparse.seurat.obj)
Idents(test.m.sparse.seurat.obj) <- "RNA_snn_res.0.1"
Idents(test.m.sparse.seurat.obj)

# non-linear dimensionality reduction --------------
# If you haven't installed UMAP, you can do so via reticulate::py_install(packages =
# 'umap-learn')
test.m.sparse.seurat.obj <- RunUMAP(test.m.sparse.seurat.obj, dims = 1:15)
# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
DimPlot(test.m.sparse.seurat.obj, reduction = "umap")

#save the file for re-analysis
saveRDS(test.m.sparse.seurat.obj, file = "practice.rds")

##finding differentially expressed features (cluster biomarkers)

# install.packages("devtools")
devtools::install_github("immunogenomics/presto")

library(presto)

#find all markers of cluster 2
cluster2.markers <- FindMarkers(test.m.sparse.seurat.obj, ident.1 = 2)

head(cluster2.markers, n= 100)

#find all markers distinguishing cluster 5 from clusters 0 and 3
cluster5.markers <- FindMarkers(test.m.sparse.seurat.obj, ident.1 = 2, ident.2 = c(0,3))

head(cluster5.markers, n= 5)

#find markers for every cluster compared to all remaining cells, report only the positive ones
test.m.sparse.seurat.obj.markers <- FindAllMarkers(test.m.sparse.seurat.obj, only.pos = TRUE)

test.m.sparse.seurat.obj.markers %>% 
  group_by(cluster) %>% 
  dplyr::filter(avg_log2FC > 1)
