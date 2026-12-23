# Figure 1B–C, S1A: integrate normalized expression matrices, ComBat and limma
source("config.R")
need(c("sva","limma","ggplot2"))
out <- module_dir("01_bulk")
if(anyNA(cfg$bulk_is_log2)) stop("Set bulk_is_log2 after checking source expression units.")
meta <- read_table(cfg$bulk_meta,c("sample","dataset","group"))

ms <- lapply(names(cfg$bulk_files), function(nm) {
  m <- read_matrix(cfg$bulk_files[[nm]])
  if(!cfg$bulk_is_log2[[nm]]) {
    if(any(m<0)) stop("Negative expression; confirm normalization: ",nm)
    m <- log2(m+1)
  }
  # No automatic group mapping by dataset. Use verified sample metadata.
  expected <- meta$sample[meta$dataset==nm]
  if(!setequal(colnames(m),expected)) stop("Mismatch in ",nm)
  m
})

common <- Reduce(intersect,lapply(ms,rownames))
if(!length(common)) stop("No common genes; harmonize symbols.")
mat <- do.call(cbind,lapply(ms,function(z) z[common,,drop=FALSE]))
if(anyDuplicated(colnames(mat))) stop("Sample IDs must be globally unique")
meta <- match_meta(mat,meta)
meta$group <- group_factor(meta$group,cfg$bulk_groups)
check_ids(meta$dataset,"dataset")
meta$dataset <- factor(meta$dataset)
stopifnot(!anyNA(meta$group),nlevels(meta$dataset)>1,all(table(meta$group)>=2))
print(table(meta$dataset,meta$group))
write.csv(as.data.frame.matrix(table(meta$dataset,meta$group)),file.path(out,"batch_group_table.csv"))

library(ggplot2)
library(ggrepel)
library(DESeq2)
library(Matrix)
library(dplyr)
write.csv(expr_mean, "batch_group_table.csv",row.names = T) 

setwd("E:\\..")

gene <- read.delim('Mm_NORM_CountsMatrix.txt', row.names = 1, sep = '\t')
gene <- read.csv('COUNT_xin.csv',header = T, row.names = 1)

gene <- read.csv('gene_count.csv',header = T)

expr_mean=aggregate(.~gene,mean,data=gene) #平均值
expr_max=aggregate(.~gene,max,data=gene) #最大值

gene <- gene[apply(gene, 1, sum) > 0, ]

head(gene)
str(Gene)

gene <- read.xlsx('中华1.xlsx', sheet = 1, rowNames = TRUE)

#将基因表达值矩阵作个转置，使行为样本，列为基因
Gene <- t(gene)

#我们使用 FactoMineR 包中的方法，实现 PCA 分析和聚类添加
library(FactoMineR)

#样本中基因表达值的 PCA 分析
gene.pca <- PCA(Gene, ncp = 2, scale.unit = TRUE, graph = FALSE)
plot(gene.pca)  #PCA 简图
pca_sample <- data.frame(gene.pca$ind$coord[ ,1:2])
head(pca_sample)
#write.csv(nodes,file = "nodes.csv",row.names = T)
#提取 PCA 前两轴的贡献度
pca_eig1 <- round(gene.pca$eig[1,2], 2)
pca_eig2 <- round(gene.pca$eig[2,2],2 )

#读取并合并样本分组信息
group <- read.delim('group.txt', row.names = 1, sep = '\t', check.names = FALSE)
group <- read.csv('group.csv',header = T, row.names = 1)
group <- group[rownames(pca_sample), ]
pca_sample <- cbind(pca_sample, group)

pca_sample$samples <- rownames(pca_sample)
head(pca_sample)  #作图数据中包含了样本坐标和分组信息


#aggregate 计算中心点


# 计算每组的中心点
centers <- pca_sample %>%
  group_by(group) %>%
  summarise(
    center_x = mean(Dim.1),
    center_y = mean(Dim.2)
  )

# 将中心点与原始数据合并，准备画线
lines <- pca_sample %>%
  left_join(centers, by = "group")

# 绘图
ggplot(pca_sample, aes(x = Dim.1, y = Dim.2, color = group)) +
  geom_point(size = 3) +  #根据样本坐标绘制二维散点图
  scale_color_manual(values = ggsci::pal_lancet()(4))+
  geom_segment(data = lines, aes(x = center_x, y = center_y, xend = Dim.1, yend = Dim.2),
               arrow = arrow(length = unit(0.2,"cm")), linetype = "dashed") +
  geom_point(data = centers, aes(x = center_x, y = center_y), shape = 4, size = 4, stroke = 1.5) +
  theme_minimal() +
  labs(title = "PCA Plot with Group Centers and Connecting Lines")


ggplot(pca_sample, aes(x = Dim.1, y = Dim.2, color = group)) +
  geom_point(size = 3) +
  geom_segment(data = lines, aes(x = center_x, y = center_y, xend = Dim.1, yend = Dim.2),
               arrow = arrow(length = unit(0.2,"cm")), linetype = "dashed") +
  geom_point(data = centers, aes(x = center_x, y = center_y), shape = 4, size = 4, stroke = 1.5) +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(title = "PCA Plot with Group Centers and Connecting Lines")

p1=ggplot(pca_sample, aes(x = Dim.1, y = Dim.2, color = group)) +
  geom_point(size = 3) +
  geom_segment(data = lines, aes(x = center_x, y = center_y, xend = Dim.1, yend = Dim.2),
               arrow = arrow(length = unit(0.2,"cm")), linetype = "dashed") +
  geom_point(data = centers, aes(x = center_x, y = center_y), shape = 4, size = 4, stroke = 1.5) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.line = element_line(color = "black")
  ) +
  labs(title = "PCA Plot with Group Centers")+  
  labs(x =  paste('PCA1:', pca_eig1, '%'), y = paste('PCA2:', pca_eig2, '%'), color = '')  #将 PCA 轴贡献度添加到坐标轴标题中

p1 <- p1 + 
  geom_text_repel(aes(label = samples), size = 3, show.legend = FALSE, 
                  box.padding = unit(0.5, 'lines'))

#ggplot2 绘制二维散点图
library(ggplot2)

p <- ggplot(data = pca_sample, aes(x = Dim.1, y = Dim.2)) +
  geom_point(aes(color = group), size = 1) +  #根据样本坐标绘制二维散点图
  scale_color_manual(values = ggsci::pal_lancet()(4)) +  #自定义颜色
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'), 
        legend.key = element_rect(fill = 'transparent')) +  #去除背景和网格线
  labs(x =  paste('PCA1:', pca_eig1, '%'), y = paste('PCA2:', pca_eig2, '%'), color = '')  #将 PCA 轴贡献度添加到坐标轴标题中

p
#标识样本名称，使用 ggplot2 的拓展包 ggrepel 来完成
library(ggrepel)

p <- p + 
  geom_text_repel(aes(label = samples), size = 3, show.legend = FALSE, 
                  box.padding = unit(0.5, 'lines'))
p

#添加 95% 置信椭圆，可用于表示对象分类，但只能适用于各组样本数大于 5 个的情况
p + stat_ellipse(aes(color = group), level = 0.95, show.legend = FALSE)

p + stat_ellipse(aes(fill = group), geom = 'polygon', level = 0.95, alpha = 0.1, show.legend = FALSE) +
  scale_fill_manual(values = c('#D6221E', '#3678AD','orange', 'purple'))

#多边形连接同类别对象边界的样式，适用于各组样本数大于 3 个的情况
library(plyr)
cluster_border <- ddply(pca_sample, 'group', function(df) df[chull(df[[1]], df[[2]]), ])

p + geom_polygon(data = cluster_border, aes(color = group), fill = NA, show.legend = FALSE)

p + geom_polygon(data = cluster_border, aes(fill = group), alpha = 0.2, show.legend = FALSE) +
  scale_fill_manual(values = c('orange', 'purple'))





