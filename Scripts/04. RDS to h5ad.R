install.packages("SeuratObject")
suppressPackageStartupMessages({
  library(Seurat)
  library(anndataR)
})

#Loading Seurat object
seurat_obj <- readRDS("C:/Users/Asus/Documents/R Project Work/seurat_EMT_DEG.rds")

#Check
Assays(seurat_obj)
Layers(seurat_obj[["RNA"]])
Reductions(seurat_obj)

#Convert using anndataR
adata <- anndataR::as_AnnData(
  x = seurat_obj,
  assay_name = "RNA",
  layers_mapping = c(
    counts = "counts",
    data   = "data"
  ),
  x_mapping = "counts",
  obsm_mapping = c(
    X_pca  = "pca",
    X_umap = "umap"
  ),
  output_class = "InMemory"
)

#Write to h5ad
file.remove("seurat_EMT_DEG.h5ad")

anndataR::write_h5ad(
  object = adata,
  path = "seurat_EMT_DEG.h5ad",
  compression = "gzip"
)


