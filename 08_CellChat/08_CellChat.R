Sys.setenv(RETICULATE_PYTHON="/usr/bin/python3")

library(Seurat)
library(SeuratData)
library(tidyverse)
library(CellChat)
library(NMF)
library(ggalluvial)
library(patchwork)
library(ggplot2)
library(svglite)
options(stringsAsFactors = FALSE)


saveRDS(cellchat, file = "all_cellchat.rds")
cellchat <- readRDS("总_cellchat_c01.rds")

test.seu <- readRDS("注释_Fib_xin.rds")
head(test.seu)
#分组
ifnb.list <- SplitObject(test.seu, split.by = "celltype") #分离seurat矩阵
head(test.seu)
Fibroblasts <- ifnb.list$Fibroblasts


#cellchat <- createCellChat(test.seu@assays$RNA@data, meta = test.seu@meta.data, group.by = "celltype_major_Fib_c01")

cellchat <- createCellChat(object=test.seu,group.by = "celltype")
CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
cellchat@DB <- CellChatDB.use 
cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 4)
options(future.globals.maxSize = 16 * 1024^3) 
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat) 
#cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat,  type = "triMean", raw.use = TRUE, population.size = TRUE) 

cellchat <- filterCommunication(cellchat, min.cells = 10)
df.net <- subsetCommunication(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
df.netp <- subsetCommunication(cellchat, slot.name = "netP")
cellchat <- aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")


# 计算聚合细胞-细胞通信网络
# 互作网络整合,可以设置soure和target，不设置就是默认全部
cellchat <- aggregateNet(cellchat)
# 可视化
groupSize <- as.numeric(table(cellchat@idents)) 
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

# 从所有信号通路对聚合细胞-细胞通信网络的信号作用分析
gg1 <- netAnalysis_signalingRole_scatter(cellchat);gg1
# 对特定细胞间通讯网络的信号作用分析
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("COMPLEMENT"));gg2
gg1 + gg2

ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht1
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
ht2
ht1 + ht2
class(ht1)

par(mfrow = c(1,1))
h1 <- netVisual_heatmap(cellchat.DW,color.heatmap = c("white", "#b2182b"))
h2 <- netVisual_heatmap(cellchat.DW, measure = "weight",color.heatmap = c("white", "#b2182b"))
h1+h2

mat <- cellchat@net$weight
## 每个细胞群的细胞数
groupSize <- table(cellchat@idents)


par(mfrow = c(4,5), xpd=T)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, arrow.width = 0.2,
                   arrow.size = 0.1, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
# save as TIL/net_strength_individual.pdf

pheatmap::pheatmap(cellchat@net$count, border_color = "black", 
                   cluster_cols = F, fontsize = 10, cluster_rows = F,
                   display_numbers = T,number_color="black",number_format = "%.0f")


ht2

ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", font.size = 6,width = 6,height = 10)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", font.size = 6,width = 6,height = 10)
ht1 + ht2

ht3 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", font.size = 6,width = 6,height = 12)
ht4 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", font.size = 6,width = 6,height = 12)
ht3 + ht4

ht5 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", font.size = 6,width = 6,height = 12)
ht6 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", font.size = 6,width = 6,height = 12)
ht5 + ht6

ht7 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", font.size = 6,width = 6,height = 12)
ht8 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", font.size = 6,width = 6,height = 12)
ht7 + ht8


ht1 + ht3 + ht5 

saveRDS(cellchat ,"IM_cellchat.rds")



library(NMF)
library(ggalluvial)
selectK(cellchat, pattern = "outgoing")

# 当输出模式的数量为5时，Cophenetic值和Silhouette值都开始突然下降。
nPatterns = 4
cellchat <- identifyCommunicationPatterns(cellchat, 
                                          pattern = "outgoing", 
                                          k = nPatterns)
# river plot
netAnalysis_river(cellchat, pattern = "outgoing")
# dot plot
netAnalysis_dot(cellchat, pattern = "outgoing")


mat.in <- cellchat@netP$pattern$incoming$pattern
apply(mat.in, 2, function(x) names(sort(x, decreasing=TRUE))[1:5])

# Outgoing
mat.out <- cellchat@netP$pattern$outgoing$pattern
apply(mat.out, 2, function(x) names(sort(x, decreasing=TRUE))[1:5])
head(mat.out)

cellchat <- mergeCellChat(cco.list, add.names = names(cco.list), cell.prefix = TRUE)

gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "count")
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
p <- gg1 + gg2
ggsave("Overview_number_strength.pdf", p, width = 6, height = 4)


## 通路信号强度对比分析
gg3 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
gg4 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
p <- gg3 + gg4
ggsave("Compare_pathway_strengh.pdf", p, width = 10, height = 6)



cellchat@netP$pathways  

pathways.show <- c("IGF")  

par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")
# save as TIL/CXCL_circle.pdf

par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord")
# save as TIL/CXCL_chord.pdf

#计算配体受体对选定信号通路的贡献值（在这里就是查看哪条信号通路对TGFb贡献最大）
netAnalysis_contribution(cellchat, signaling = pathways.show)
pairLR.TGFb <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE) #提取对TGFb有贡献的所有配体受体 
# save as TIL/CXCL_LR_contribution.pdf


levels(cellchat@idents)
# show all the significant interactions (L-R pairs)
#需要指定受体细胞和配体细胞
p = netVisual_bubble(cellchat, sources.use = c(1,2,3,4,5,6,7,8,9,10,11), 
                     targets.use = c(9), remove.isolate = FALSE)
ggsave("Mye_Lymph_bubble03.pdf", p, width = 3.5, height = 26) #髓系对淋巴的调节
# save as TIL/Mye_Lymph_bubble.pdf

netVisual_bubble(cellchat, sources.use = c(1), targets.use = c(1,2,3,4,5,6,7), 
                 signaling = c("CXCL","VISFATIN","CCL","ANNEXIN"), remove.isolate = FALSE)

## Plot the signaling gene expression distribution
plotGeneExpression(cellchat, signaling = c("IGF"))
ggsave("TGFb_GeneExpression_vln.pdf", p, width = 8, height = 8)
plotGeneExpression(cellchat, signaling = c("IGF"), type = "dot")
ggsave("TGFb_GeneExpression_dot.pdf", p, width = 8, height = 6)


# Compute the network centrality scores
DFU_H <- netAnalysis_computeCentrality(DFU_H, 
                                          slot.name = "netP") 
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, 
                                  width = 6, height = 2, font.size = 10)


gg1 <- netAnalysis_signalingRole_scatter(cellchat);gg1
# 对特定细胞间通讯网络的信号作用分析
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("IGF"));gg2
gg1 + gg2


num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}

patchwork::wrap_plots(plots = gg)


# 可视化从left样本到right样本的发出与接收信号差异变化
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "c01", signaling.exclude = "IGF")

gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Macrophages", signaling.exclude = c("IGF"))

patchwork::wrap_plots(plots = list(gg1,gg2))



par(mfrow=c(1,1))
netVisual_heatmap(cellchat, color.heatmap = "Reds")


cellchat@netP$pathways
pathways.show <- "MIF"
# Compute the network centrality scores
cellchat <- netAnalysis_computeCentrality(cellchat, 
                                          slot.name = "netP") 
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, 
                                  width = 8, height = 2.5, font.size = 10)












