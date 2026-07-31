#Using FindAllMarkers() in which cell type KLF5 is highly expressed

sc_combined <- readRDS("C:/Users/Asus/Documents/R Project Work/scRNA_annotated_SingleR.rds")
#Making sure identities are clusters:
Idents(sc_combined) <- "seurat_clusters"

 

markers[markers$gene == "KLF5", ]

sc_combined$SingleR_label

table(sc_combined$seurat_clusters, sc_combined$SingleR_label)

Idents(sc_combined) <- "seurat_clusters"

#UMAP showing KLF5 expression
FeaturePlot(
  sc_combined,
  features = "KLF5",
  reduction = "umap",
  cols = c("lightgrey", "red"))
  
VlnPlot(sc_combined, features = "KLF5", group.by = "seurat_clusters")

FeaturePlot(sc_combined, features = "ELF3")
VlnPlot(sc_combined, features = "ELF3")

FeaturePlot(sc_combined, features = "ONECUT2")
VlnPlot(sc_combined, features = "ONECUT2")
