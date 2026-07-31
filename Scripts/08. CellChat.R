library(CellChat)
seurat_cytotrace2 <- readRDS("C:/Users/Asus/Downloads/GSE311789 Dataset/seurat_cytotrace2.rds")
table(
  seurat_cytotrace2$EMT_state_ssGSEA,
  seurat_cytotrace2$SingleR_label
)

seurat_cytotrace2$cellchat_group <- ifelse(
  seurat_cytotrace2$EMT_state_ssGSEA == "Hybrid",
  "Hybrid_EMT",
  seurat_cytotrace2$SingleR_label
)

table(seurat_cytotrace2$cellchat_group)

#Creating CellChat Object
library(CellChat)

cellchat <- createCellChat(
  object = seurat_cytotrace2,
  group.by = "cellchat_group"
)

#Loading Database
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB

#Preparing signaling data
cellchat <- subsetData(cellchat)

devtools::install_github('immunogenomics/presto')

#Identifying overexpressed genes
cellchat <- identifyOverExpressedGenes(cellchat)

#Identifying overexpressed ligand–receptor interactions
cellchat <- identifyOverExpressedInteractions(cellchat)

#Computing communication probability
cellchat <- computeCommunProb(cellchat)

#Filtering weak interactions
cellchat <- filterCommunication(cellchat, min.cells = 10)

#Infering signaling pathways
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

#Visualize communication network

#Overall communication between groups
  netVisual_circle(
    cellchat@net$count,
    vertex.weight = as.numeric(table(cellchat@idents)),
    weight.scale = TRUE
  )

#Focusing on Hybrid EMT cells
  netVisual_bubble(
    cellchat,
    targets.use = "Hybrid_EMT",
    remove.isolate = FALSE
  )
  
#Check strongest signaling pathways
cellchat@netP$pathways

#signals sent FROM Hybrid EMT cells
df.hybrid <- subsetCommunication(
  cellchat,
  sources.use = "Hybrid_EMT"
)

#signals sent TO Hybrid EMT cells
df.hybrid.targets <- subsetCommunication(
  cellchat,
  targets.use = "Hybrid_EMT"
)

#Cells receiving signals from Hybrid EMT
unique(df.hybrid$target)

#Cells sending signals to Hybrid EMT
unique(df.hybrid.targets$source)

#Counting strength of interactions to see which interactions are strongest:
table(df.hybrid$target)
table(df.hybrid.targets$source)

#Plotting Hybrid EMT communication only
  
  netVisual_bubble(
    cellchat,
    sources.use = "Hybrid_EMT",
    remove.isolate = FALSE
  )

netVisual_bubble(
  cellchat,
  targets.use = "Hybrid_EMT",
  remove.isolate = FALSE
)

#Filtering EMT Pathways from CellChat
emt_pathways <- c("TGFb", "NOTCH", "IL6", "TNF", "EGF", "PDGF", "FGF", "VEGF", "CXCL")
emt_pathways

intersect(emt_pathways, cellchat@netP$pathways)

netVisual_aggregate(cellchat, signaling = "TGFb", layout = "circle")
netVisual_aggregate(cellchat, signaling="NOTCH", layout = "circle")
netVisual_aggregate(cellchat, signaling="IL6", layout = "circle")
netVisual_aggregate(cellchat, signaling="TNF", layout = "circle")
netVisual_aggregate(cellchat, signaling="EGF", layout = "circle")
netVisual_aggregate(cellchat, signaling="PDGF", layout = "circle")
netVisual_aggregate(cellchat, signaling="FGF", layout = "circle")
netVisual_aggregate(cellchat, signaling="VEGF", layout = "circle")
netVisual_aggregate(cellchat, signaling="CXCL", layout = "circle")

#Specifically check regulation of Hybrid EMT
  
netVisual_bubble(
    cellchat,
    targets.use = "Hybrid_EMT",
    signaling = emt_pathways,
    remove.isolate = FALSE
  )

#Extracting EMT interaction as a table
emt_interactions <- subsetCommunication(cellchat, signaling = emt_pathways)

head(emt_interactions)

write.csv(
  emt_interactions,
  file = "emt_interactions.csv",
  row.names = FALSE
)

Layers(seurat_cytotrace2)
