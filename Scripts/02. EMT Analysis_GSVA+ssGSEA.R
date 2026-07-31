# Load required libraries
library(GSVA)
library(Seurat)

seurat_cytotrace2 <- readRDS("C:/Users/Asus/Downloads/GSE311789 Dataset/seurat_cytotrace2.rds")
epi_genes <- c("EPCAM", "CDH1", "OCLN", "CLDN1", "CLDN3", "CLDN4", "KRT8", "KRT18", "KRT19")
mes_genes <- c("VIM", "CDH2", "FN1", "SNAI1", "SNAI2", "ZEB1", "ZEB2", "TWIST1")

gene_sets <- list(
  Epithelial = epi_genes,
  Mesenchymal = mes_genes
)

expr_mat <- as.matrix(
  GetAssayData(
    seurat_cytotrace2,
    layer = "data"
  )
)

gc()

#Create the ssgseaParam object
param <- ssgseaParam(
  exprData = expr_mat,
  geneSets = gene_sets,
  minSize = 1,
  maxSize = Inf,
  alpha = 0.25,
  normalize = TRUE
)

# Run ssGSEA
gsva_scores <- gsva(param)

summary(gsva_scores)

# EMT classification
threshold <- 0.2

cell_states <- setNames(
  rep(NA, ncol(gsva_scores)),
  colnames(gsva_scores)
)

for (cell in colnames(gsva_scores)) {
  epi <- gsva_scores["Epithelial", cell]
  mes <- gsva_scores["Mesenchymal", cell]

  if (epi == 0 && mes == 0) {
    cell_states[cell] <- "Not participated in EMT"
  } else if ((epi - mes) > threshold) {
    cell_states[cell] <- "Epithelial"
  } else if ((mes - epi) > threshold) {
    cell_states[cell] <- "Mesenchymal"
  } else {
    cell_states[cell] <- "Hybrid"
  }
}

seurat_cytotrace2$EMT_state_ssGSEA <- cell_states
table(seurat_cytotrace2$EMT_state_ssGSEA)
scRNA_annotated_SingleR<-readRDS("C:/Users/Asus/Downloads/GSE311789 Dataset/scRNA_annotated_SingleR.rds" )
table(scRNA_annotated_SingleR$SingleR_label)

DimPlot(
  seurat_cytotrace2,
  group.by = "EMT_state_ssGSEA",
  reduction = "umap",
  label = TRUE
)

colnames(seurat_cytotrace2@meta.data)
