rm(list=ls())
library(Seurat)
library (ggplot2)  
library(dplyr)
library(glmGamPoi)
library(sctransform)


setwd("E:\\...")
dir='./GSE165816_RAW/' 
library(Matrix)
library(data.table)
samples=list.files( dir )

sceList = lapply(samples,function(pro){ 
  print(pro) 
  ct=fread(file.path( dir ,pro),data.table = F)
  ct[1:4,1:4]
  rownames(ct)=ct[,1]
  ct=ct[,-1]
  sce =CreateSeuratObject(counts =  ct ,
                          project =   gsub('_.*', '', gsub('\\.csv$', '', pro)) ,
                          min.cells = 5,
                          min.features = 300 )
  return(sce)
})


control_foot <- merge(sceList[[14]], 
            y = list(sceList[[18]],sceList[[20]],sceList[[24]],sceList[[25]],sceList[[27]],
                     sceList[[28]],sceList[[35]],sceList[[38]],sceList[[39]],sceList[[44]]), 
            add.cell.ids = c("FT1","FT2","FT3","FT4","FT5","FT6","FT7","FT8","FT9","FT10","FT11"), 
            project = "CF")
control_foot

control_fporearm <- merge(sceList[[1]], 
            y = c(sceList[[22]],sceList[[26]],sceList[[32]]), 
            add.cell.ids = c("FM1","FM2","FM3","FM4"), 
            project = "CFM")

DFU_H_foot <- merge(sceList[[3]], 
                      y = list(sceList[[7]],sceList[[11]],sceList[[12]],sceList[[19]],sceList[[23]],
                               sceList[[37]],sceList[[40]],sceList[[43]]), 
                      add.cell.ids = c("FT1","FT2","FT3","FT4","FT5","FT6","FT7","FT8","FT9"), 
                      project = "DFU_H")

DFU_H_fporearm <- merge(sceList[[16]], 
                          y = c(sceList[[17]],sceList[[21]]), 
                          add.cell.ids = c("FM1","FM2","FM3"), 
                          project = "DFU_H_fm")

DFU_nH_foot <- merge(sceList[[10]], 
                    y = list(sceList[[13]],sceList[[29]],sceList[[30]],sceList[[34]]), 
                    add.cell.ids = c("FT1","FT2","FT3","FT4","FT5"), 
                    project = "DFU_nH")

DFU_nH_fporearm <- merge(sceList[[15]], 
                        y = c(sceList[[31]]), 
                        add.cell.ids = c("FM1","FM2"), 
                        project = "DFU_nH_fm")


Diabetic_foot <- merge(sceList[[2]], 
                    y = list(sceList[[4]],sceList[[5]],sceList[[6]],sceList[[9]],sceList[[33]],
                             sceList[[36]],sceList[[41]]), 
                    add.cell.ids = c("FT1","FT2","FT3","FT4","FT5","FT6","FT7","FT8"), 
                    project = "DF")

Diabetic_fporearm <- merge(sceList[[8]], 
                         y = c(sceList[[42]]), 
                         add.cell.ids = c("FM1","FM2"), 
                         project = "DFM")


# 为每个 Seurat 对象添加分组信息  
control$GROUPS <- "control"  
DFU_H$GROUPS <- "DFU_H"  
DFU_nH$GROUPS <- "DFU_nH"  
Diabetic$GROUPS <- "Diabetic"

# 将两个对象放入列表进行合并  
sampleList <- list(control, DFU_H, DFU_nH, Diabetic)  
# 合并 Seurat 对象  
combined <- merge(sampleList[[1]], y = sampleList[-1]) 


saveRDS(PBMC,"注释.rds")

test.seu <- readRDS("注释.rds")


combined[["percent.mt"]] <- PercentageFeatureSet(combined,pattern = "^mt-")
test.seu[["percent.mt"]] <- PercentageFeatureSet(test.seu,pattern = "^MT-")

head(combined)
head(combined) 
head(scRNA@celltype)
p1<- VlnPlot(combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                    ncol = 3, 
                    group.by = "test.seu", 
                    pt.size = 0)
preQC_GM <- VlnPlot(GM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                    ncol = 3, 
                    group.by = "orig.ident", 
                    pt.size = 1)

test.seu <- subset(test.seu, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 10)

p2 <- VlnPlot(combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                     ncol = 3, 
                     group.by = "GROUPS", 
                     pt.size = 0)
postQC_GM <- VlnPlot(GM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                     ncol = 3, 
                     group.by = "orig.ident", 
                     pt.size = 0)


head(combined@meta.data)  

if(!require(harmony))devtools::install_github("immunogenomics/harmony")
test.seu <- combined
test.seu <-  test.seu%>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData()
test.seu <- RunPCA(test.seu, npcs = 50, verbose = FALSE)


#####run 到PCA再进行harmony，相当于降维########
test.seu=test.seu %>% RunHarmony("GROUPS", plot_convergence = TRUE)

test.seu <- test.seu %>% 
  RunUMAP(reduction = "harmony", dims = 1:30) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30) %>% 
  FindClusters(resolution = 0.3) %>% 
  identity()

test.seu <- test.seu %>% 
  RunTSNE(reduction = "harmony", dims = 1:30)

DimPlot(test.seu, reduction = "uamp", group.by = "orig.ident", pt.size=0.5)+theme(
  axis.line = element_blank(),
  axis.ticks = element_blank(),axis.text = element_blank()
)
p4 <- DimPlot(test.seu, reduction = "tsne", group.by = "ident",   pt.size=0.5, label = TRUE,repel = TRUE)+theme(
  axis.line = element_blank(),
  axis.ticks = element_blank(),axis.text = element_blank()
)
p3|p4

DimPlot(test.seu,label = T,ncol = 3)

test.seu <- JoinLayers(test.seu) #很重要

DefaultAssay(test.seu) <- "RNA"
all.markers  <- FindAllMarkers(test.seu, 
                               only.pos = TRUE, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.75)
significant.markers  <- all.markers [all.markers $p_val_adj < 0.2, ]
write.csv(mks, file = "top10.csv")

table(pbmc$celltype,pbmc$seurat_clusters)#####

mks1 = all.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
g1 = unique(mks$gene)

#3.markergene的五种可视化
library(ggplot2)
#热图
a=DoHeatmap(test.seu, features = g) + NoLegend()+
  scale_fill_gradientn(colors = c("#2fa1dd", "white", "#f87669"))

test.seu@assays$RNA@layers$scale.data <- scale(test.seu@assays$RNA@layers$data, scale = TRUE)
a=DoHeatmap(test.seu, features = g,size = 0.5,slot = "counts") + NoLegend()


c=DoHeatmap(PBMC, label = F , # 不加label
          features = g1, 
          slot = "counts",
          group.by = "celltype",  
          assay = "RNA",  
          group.colors = c("#C77CFF","#7CAE00","#00BFC4","#F8766D","#AB82FF","#90EE90","#00CD00","#008B8B","#FFA500"))+ #设置组别颜色
  scale_fill_gradientn(colors = c("navy","white","firebrick3"))#设置热图颜色

c=DoHeatmap(PBMC, label = F,   
            features = g1,   
            slot = "counts",  
            group.by = "celltype",  
            assay = "RNA",  
            group.colors = c("#C77CFF", "#7CAE00", "#00BFC4", "#F8766D", "#AB82FF", "#90EE90", "#00CD00", "#008B8B", "#FFA500")) +  
  scale_fill_gradientn(colors = c("navy", "white", "firebrick3"))  # 自定义填充比例



sum(g %in% rownames(GetAssayData(test.seu, slot = 'scale.data')))

data <- ScaleData(object = test.seu, features = rownames(test.seu))


test.seu <- ScaleData(test.seu,verbose = FALSE,features = rownames(test.seu),vars.to.regress = 'GROUPS')

###添加分组信息
sample <- c("control_foot","control_fporearm","DFU_H_foot","DFU_H_fporearm","DFU_nH_foot","DFU_nH_fporearm","Diabetic_foot","Diabetic_fporearm")
group <- c("control","control","DFU_H","DFU_H","DFU_nH","DFU_nH","Diabetic","Diabetic")
samples <- data.frame(sample, group)#创建数据框

rownames(samples)=samples$sample
cellper$sample <- samples[rownames(cellper),'sample']#R添加列
cellper$group <- samples[rownames(cellper),'group']#R添加列

###作图展示
pplist = list()
sce_groups = c('Smooth muscle cells','DiffKera','Fibroblasts','Endothelial cells','T cells',
               'Monocytes','BasalKera','Mast cells','Macrophage','B cells','Melano/Schwann','Neurons','Epithelial cells')
library(ggplot2)
library(dplyr)
library(ggpubr)
library(cowplot)  
for(group_ in sce_groups){
  cellper_  = cellper %>% select(one_of(c('sample','group',group_)))#选择一组数据
  colnames(cellper_) = c('sample','group','percent')#对选择数据列命名
  cellper_$percent = as.numeric(cellper_$percent)#数值型数据
  cellper_ <- cellper_ %>% group_by(group) %>% mutate(upper =  quantile(percent, 0.75), 
                                                      lower = quantile(percent, 0.25),
                                                      mean = mean(percent),
                                                      median = median(percent))#上下分位数
  print(group_)
  print(cellper_$median)
  
  pp1 = ggplot(cellper_,aes(x=group,y=percent)) + #ggplot作图
    geom_jitter(shape = 21,aes(fill=group),width = 0.25) + 
    stat_summary(fun=mean, geom="point", color="grey60") +
    theme_cowplot() +
    theme(axis.text = element_text(size = 10),axis.title = element_text(size = 10),legend.text = element_text(size = 10),
          legend.title = element_text(size = 10),plot.title = element_text(size = 10,face = 'plain'),legend.position = 'none') + 
    labs(title = group_,y='Percentage') +
    geom_errorbar(aes(ymin = lower, ymax = upper),col = "grey60",width =  1)
  
  ###组间t检验分析
  labely = max(cellper_$percent)
  compare_means(percent ~ group,  data = cellper_)
  my_comparisons <- list( c("GM", "BM") )
  pp1 = pp1 + stat_compare_means(comparisons = my_comparisons,size = 3,method = "t.test")
  pplist[[group_]] = pp1
}


plot_grid(pplist[['Smooth muscle cells']],
          pplist[['DiffKera']],
          pplist[['Fibroblasts']],
          pplist[['Endothelial cells']],
          pplist[['T cells']],
          pplist[['Monocytes']],
          pplist[['BasalKera']],
          pplist[['Mast cells']],
          pplist[['Macrophage']],
          pplist[['B cells']],
          pplist[['Melano/Schwann']],
          pplist[['Neurons']],
          pplist[['Epithelial cells']])


