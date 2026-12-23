library(SCENIC
library(stringr)
library(Seurat)
library(patchwork)
library(SummarizedExperiment)
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(dplyr)
library(KernSmooth)
library(RColorBrewer)
library(plotly)
library(BiocParallel)
library(grid)
library(ComplexHeatmap)
library(data.table)
library(SCENIC)
library(qs)
library(BiocParallel)

register(MulticoreParam(workers = 6, progressbar = TRUE))
loom <- open_loom("E:\\...\\out_SCENIC.loom")

table(test.seu$celltype)
head(test.seu)
sce <- test.seu[,test.seu$celltype %in% c('c01')]

regulons_incidMat <- get_regulons(loom, column.attr.name="Regulons")
regulons_incidMat[1:4,1:4] 
# 将regulons_incidMat转换成一个含有不同regulon的列表
regulons <- regulonsToGeneLists(regulons_incidMat) 
class(regulons)

library(dplyr)

regulon_df <- do.call(
  rbind,
  lapply(names(regulons), function(tf) {
    data.frame(
      TF = tf,
      Target = regulons[[tf]],
      stringsAsFactors = FALSE
    )
  })
)
write.csv(
  regulon_df,
  file = "SCENIC_regulons_TF_target_1.csv",
  row.names = FALSE
)


# 在loom文件中提取名称为RegulonsAUC的信息
regulonAUC <- get_regulons_AUC(loom,column.attr.name='RegulonsAUC')
# 提取regulon的阈值
regulonAucThresholds <- get_regulon_thresholds(loom)
tail(regulonAucThresholds[order(as.numeric(names(regulonAucThresholds)))])
# 提取loom文件的嵌入信息(事实上按照之前的pyscenic分析时没有坐标信息的)
embeddings <- get_embeddings(loom)
embeddings
# 取交集
sub_regulonAUC <- regulonAUC[,match(colnames(sce),colnames(regulonAUC))]
dim(sub_regulonAUC)
head(sce) 
#确认是否一致
identical(colnames(sub_regulonAUC), colnames(sce))
# 构建细胞类型注释信息
cellTypes <- data.frame(row.names = colnames(sce), 
                        celltype = sce$celltype)
head(cellTypes)
sub_regulonAUC[1:4,1:4] 
table(sce$celltype)
# 根据自己需要的信息进行划分
selectedResolution <- "celltype"
cellsPerGroup <- split(rownames(cellTypes),cellTypes[,selectedResolution]) 
# 保留唯一/非重复的 regulon
sub_regulonAUC <- sub_regulonAUC[onlyNonDuplicatedExtended(rownames(sub_regulonAUC)),] 
dim(sub_regulonAUC)

# regulon特异性分数(Regulon Specificity Score, RSS)
selectedResolution <- "celltype"
rss <- calcRSS(AUC=getAUC(sub_regulonAUC), 
               cellAnnotation=cellTypes[colnames(sub_regulonAUC),selectedResolution]) 
rss=na.omit(rss) 
pdf('RSS_plot.pdf',width = 10, height = 20)
rssPlot <- plotRSS(rss,
                   labelsToDiscard = NULL, # 指定需要在热图中排除的行或列标签
                   zThreshold = 0.3, # 设定调控子的阈值，默认1
                   cluster_columns = FALSE, # 是否对列进行聚类
                   order_rows = T, # 是否对行进行排序
                   thr = 0.01, # 阈值参数，用于过滤 RSS 值。默认0.01
                   varName = "cellType",
                   col.low = '#330066',  
                   col.mid = '#66CC66',  
                   col.high= '#FFCC33',
                   revCol = F,
                   verbose = TRUE)
rssPlot$plot
dev.off()
i <- 'c01'
plotRSS_oneSet(rss, setName = i) 

write.csv(rss, file = "细胞转录因子.csv")


write.csv(rss, file = "细胞转录因子.csv")
head(sce)