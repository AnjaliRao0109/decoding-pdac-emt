library(Seurat)
library(tidyverse)

sc1 <- Read10X("C:/Users/Asus/Downloads/GSE311789 Dataset/GSM9332044_SC01")
sc2 <- Read10X("C:/Users/Asus/Downloads/GSE311789 Dataset/GSM9332045_SC02")
sc3 <- Read10X("C:/Users/Asus/Downloads/GSE311789 Dataset/GSM9332046_SC03")
sc4 <- Read10X("C:/Users/Asus/Downloads/GSE311789 Dataset/GSM9332047_SC04")
sc5 <- Read10X("C:/Users/Asus/Downloads/GSE311789 Dataset/GSM9332048_SC05")
sc6 <- Read10X("C:/Users/Asus/Downloads/GSE311789 Dataset/GSM9332049_SC06")

#Create Seurat Objects
obj_sc1 <- CreateSeuratObject(sc1, project="SC", min.cells=3, min.features=200)
obj_sc1$sample_id <- "SC01"

obj_sc2 <- CreateSeuratObject(sc2, project="SC", min.cells=3, min.features=200)
obj_sc2$sample_id <- "SC02"

obj_sc3 <- CreateSeuratObject(sc3, project="SC", min.cells=3, min.features=200)
obj_sc3$sample_id <- "SC03"

obj_sc4 <- CreateSeuratObject(sc4, project="SC", min.cells=3, min.features=200)
obj_sc4$sample_id <- "SC04"

obj_sc5 <- CreateSeuratObject(sc5, project="SC", min.cells=3, min.features=200)
obj_sc5$sample_id <- "SC05"

obj_sc6 <- CreateSeuratObject(sc6, project="SC", min.cells=3, min.features=200)
obj_sc6$sample_id <- "SC06"

#Merge only scRNA
sc_combined <- merge(
  obj_sc1,
  y = list(obj_sc2, obj_sc3, obj_sc4, obj_sc5, obj_sc6),
  add.cell.ids = c("SC01","SC02","SC03","SC04","SC05","SC06"),
  project = "SC_GSE311789"
)

dim(sc_combined)

#Verification
table(sc_combined$sample_id)
head(colnames(sc_combined))
View(sc_combined@meta.data)

#Save the Data
saveRDS(sc_combined, file="C:/Users/Asus/Downloads/GSE311789 Dataset/Combined_311789.RDS" )

##QC metrics

sc_combined[["percent.mt"]] <- PercentageFeatureSet(
  sc_combined,
  pattern = "^MT-"
)
View(sc_combined@meta.data)

#Check Distributions
VlnPlot(
  sc_combined,
  features = c("nFeature_RNA","nCount_RNA","percent.mt"),
  group.by = "sample_id",
  ncol = 3
)

#QC Cut Offs
sc_combined <- subset(
  sc_combined,
  subset = nFeature_RNA >= 300 &
    nFeature_RNA <= 8000 &
    nCount_RNA   >= 500 &
    nCount_RNA   <= 60000 &
    percent.mt   < 25
)

VlnPlot(
  sc_combined,
  features = c("nFeature_RNA","nCount_RNA","percent.mt"),
  ncol = 3
)

#Normal scRNA preprocessing
sc_combined <- NormalizeData(sc_combined)
sc_combined <- FindVariableFeatures(sc_combined, nfeatures = 2000)
sc_combined <- ScaleData(sc_combined)
sc_combined <- RunPCA(sc_combined)
sc_combined <- FindNeighbors(sc_combined, dims = 1:20) #Before PCA was 30, it is reduced to 20
sc_combined <- FindClusters(sc_combined, resolution = 0.5)
sc_combined <- RunUMAP(sc_combined, dims = 1:20)

DimPlot(sc_combined, label = TRUE)
DimPlot(sc_combined, group.by = "sample_id")

sc_combined <- JoinLayers(
  object = sc_combined,
  assay = "RNA"
)
Layers(sc_combined[["RNA"]])

#USE SINGLER AFTER CLUSTERING

#Install & load packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "SingleR",
  "SingleCellExperiment",
  "scran",
  "scater",
  "celldex",
  "scrapper"
), force = TRUE)

#Convert Seurat → SingleCellExperiment
sce <- as.SingleCellExperiment(sc_combined)

#Provide a reference database
library(celldex)
ref <- HumanPrimaryCellAtlasData()

#Run SingleR
library(SingleR)
pred <- SingleR(
  test = sce,
  ref = ref,
  labels = ref$label.main,
  clusters = sce$seurat_clusters
)

pred$labels

#Adding annotations back to Seurat
sc_combined$SingleR_label <- pred$labels[match(
  sc_combined$seurat_clusters,
  rownames(pred)
)]

#Visualization
#DimPlot(sc_combined, group.by = "SingleR_label", label = TRUE)
DimPlot(
  sc_combined,
  group.by="SingleR_label",
  label=TRUE,
  repel=TRUE
)

table(sc_combined$SingleR_label)
cell_counts <- table(sc_combined$SingleR_label)
cell_percent <- round(100*cell_counts/sum(cell_counts),2)
cell_percent

#SAVE THE DATA
saveRDS(sc_combined, file="C:/Users/Asus/Downloads/GSE311789 Dataset/scRNA_annotated_SingleR.rds" )


