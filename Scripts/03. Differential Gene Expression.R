seurat_cytotrace2 <- readRDS("C:/Users/Asus/Downloads/GSE311789 Dataset/seurat_cytotrace2.rds")
Idents(seurat_cytotrace2) <- "EMT_state_ssGSEA"
table(Idents(seurat_cytotrace2))

#Differential expression: Hybrid vs Epithelial

deg_hybrid_vs_epi <- FindMarkers(
  seurat_cytotrace2,
  ident.1 = "Hybrid",
  ident.2 = "Epithelial",
  assay = "RNA",
  slot = "data",
  logfc.threshold = 0.25,
  min.pct = 0.1
)


dim(deg_hybrid_vs_epi)
head(deg_hybrid_vs_epi)

#Add gene names explicitly
deg_hybrid_vs_epi$gene <- rownames(deg_hybrid_vs_epi)

#statistical filtering 
deg_hybrid_vs_epi_sig <- subset(
  deg_hybrid_vs_epi,
  p_val_adj < 0.05 & abs(avg_log2FC) > 0.5
)

dim(deg_hybrid_vs_epi_sig)

#UP vs DOWN genes
up_in_hybrid <- subset(deg_hybrid_vs_epi_sig, avg_log2FC > 0)
down_in_hybrid <- subset(deg_hybrid_vs_epi_sig, avg_log2FC < 0)

#up_in_hybrid = hybrid EMT programs
#down_in_hybrid = epithelial programs being lost

#Volcano plot
library(ggplot2)

ggplot(deg_hybrid_vs_epi, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(alpha = 0.4) +
  theme_minimal()

#Check known EMT markers (reality check)
emt_check_genes <- c("VIM", "FN1", "CDH1", "EPCAM", "ZEB1", "SNAI1")
deg_hybrid_vs_epi[emt_check_genes, ]

write.csv(deg_hybrid_vs_epi_sig, "DEG_Hybrid_vs_Epithelial.csv", row.names = FALSE)

#Extract the gene list
deg_genes <- deg_hybrid_vs_epi_sig$gene
length(deg_genes)

#subset the Seurat object:
seurat_deg <- subset(seurat_cytotrace2, features = deg_genes)

dim(seurat_deg)

#Make sure raw counts are present
GetAssayData(seurat_deg, layer = "counts")[1:5, 1:5]

saveRDS(seurat_deg, "seurat_EMT_DEG.rds")

expr <- GetAssayData(seurat_deg, layer = "data")
saveRDS(expr, "deg_expression_matrix.rds")