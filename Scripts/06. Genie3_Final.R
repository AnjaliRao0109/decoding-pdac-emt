#Loading Seurat object
library(Seurat)
library(GENIE3)

seurat_obj <- readRDS("C:/Users/Asus/Documents/R Project Work/seurat_EMT_DEG.rds")

#Extracting full RNA gene names
all_genes <- rownames(seurat_obj)

#Loading TF list correctly
tf_raw <- read.table("C:/Users/Asus/Downloads/Homo_sapiens_TF.txt", sep = "\t", header = TRUE, stringsAsFactors = FALSE)
tf <- intersect(tf_raw$Symbol, all_genes)
length(tf)

#Loading top 30 genes
top_genes_df <- read.csv( "C:/Users/Asus/Downloads/top_genes.csv", stringsAsFactors = FALSE)
top_genes <- intersect(top_genes_df[,1], all_genes)
top_genes <- top_genes[1:30]
length(top_genes)

#Concatenating TFs and targets
genes_use <- unique(c(tf, top_genes))
length(genes_use)

#Subseting Seurat object FIRST
seurat_subset <- subset(seurat_obj, features = genes_use)

#extracting expression matrix
expr_matrix <- GetAssayData(seurat_subset, assay = "RNA", layer = "data")
expr_dense <- as.matrix(expr_matrix)
dim(expr_dense)

#Genie3
weightMat <- GENIE3(expr_dense, regulators = tf, targets = top_genes, nCores = 4, nTrees = 500)

saveRDS(weightMat, file = "GENIE3_weightMat_EMT.rds")
dim(weightMat)

linkList <- getLinkList(weightMat)
head(linkList)

sum(linkList$regulatoryGene[1:100] == "ELF3")

#Identifying top regulators quantitatively
library(dplyr)

reg_summary <- linkList %>%
  group_by(regulatoryGene) %>%
  summarise(
    total_weight = sum(weight),
    max_weight = max(weight),
    n_targets = n()
  ) %>%
  arrange(desc(total_weight))

head(reg_summary, 10)

#Deciding how many top edges to consider: 200 edges
top_edges <- linkList[1:200, ]

#Counting regulator frequency
library(dplyr)

reg_counts <- top_edges %>%
  group_by(regulatoryGene) %>%
  summarise(n_occurrences = n()) %>%
  arrange(desc(n_occurrences))

#Keeping regulators appearing more than 5 times
reg_filtered <- reg_counts %>%
  filter(n_occurrences > 5)

#Exporting to Excel
install.packages("writexl")
library(writexl)

write_xlsx(reg_filtered, "Regulators_more_than_5_occurrences.xlsx")

library(igraph)
library(ggraph)
library(dplyr)

# Select top regulators
top_regulators <- reg_summary$regulatoryGene[1:5]

# Filter edges
edges <- top_edges %>%
  filter(regulatoryGene %in% top_regulators)

# Create graph
graph <- graph_from_data_frame(edges, directed = TRUE)

# Plot
ggraph(graph, layout = "fr") +
  geom_edge_link(aes(width = weight), color = "gold", alpha = 0.7) +
  geom_node_point(aes(color = name %in% top_regulators), size = 4) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3) +
  scale_edge_width(range = c(0.2, 2)) +
  theme_void() +
  ggtitle("GENIE3 Inferred Gene Regulatory Network")