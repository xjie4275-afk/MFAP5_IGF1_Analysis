
setwd("E:\\...")

set.seed(123)
library(glmnet)                   #引用包
inputFile="lesson_count.txt"       #输入文件

#引用包
library(e1071)
library(kernlab)
library(caret)

set.seed(123)
inputFile="diffGeneExp.txt"        #输入文件

#读取输入文件
data=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)
data=t(data)
group=gsub("(.*)\\-(.*)\\-(.*)\\-(.*)\\-(.*)", "\\5", row.names(data))

#SVM-RFE分析
Profile=rfe(x=rt,
            y=as.numeric(as.factor(y)),
            sizes = c(2,4,6,8, seq(10,40,by=3)),
            rfeControl = rfeControl(functions = caretFuncs, method = "cv"),
            methods="svmRadial")

#绘制图形
pdf(file="SVM-RFE.pdf", width=6, height=5.5)
par(las=1)
x = Profile$results$Variables
y = Profile$results$RMSE
plot(x, y, xlab="Variables", ylab="RMSE (Cross-Validation)", col="darkgreen")
lines(x, y, col="darkgreen")
#标注交叉验证误差最小的点
wmin=which.min(y)
wmin.x=x[wmin]
wmin.y=y[wmin]
points(wmin.x, wmin.y, col="blue", pch=16)
text(wmin.x, wmin.y, paste0('N=',wmin.x), pos=2, col=2)
dev.off()

#输出选择的基因
featureGenes=Profile$optVariables
write.table(file="SVM-RFE.gene.txt", featureGenes, sep="\t", quote=F, row.names=F, col.names=F)
rt1=t(data)
svmexp=rt1[lassoGene,,drop=F]
svmexp=as.data.frame(svmexp)
colnames(svmexp)=gsub("(.*?)\\-(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1\\-\\2\\-\\3\\-\\4", colnames(svmexp))
write.table(lassoexp, file="SVM.geneExp.txt", sep="\t", quote=F, row.names=T, col.names=T)


#读取输入文件
rt=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)

rt <- read.csv('8个基因.csv',header = T, check.names=F, row.names = 1)
rt=t(rt)


#构建模型
x=as.matrix(rt)
y <- ifelse(grepl("^C", row.names(rt)), "C", "T")

table(y)
fit=glmnet(x, y, family = "binomial", alpha=1)
pdf("lambda.pdf")
plot(fit, xvar = "lambda", label = TRUE)
dev.off()


cvfit=cv.glmnet(x, y, family="binomial", alpha=1,type.measure='deviance',nfolds = 10)
pdf(file="cvfit.pdf",width=6,height=5.5)
plot(cvfit)
dev.off()

#输出筛选的特征基因
coef=coef(fit, s = cvfit$lambda.min)
index=which(coef != 0)
lassoGene=row.names(coef)[index]
lassoGene=lassoGene[-1]
write.table(lassoGene, file="LASSO.gene.txt", sep="\t", quote=F, row.names=F, col.names=F)

rt1=t(rt)
lassoexp=rt1[lassoGene,,drop=F]
lassoexp=as.data.frame(lassoexp)
colnames(lassoexp)=gsub("(.*?)\\-(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1\\-\\2\\-\\3\\-\\4", colnames(lassoexp))
write.table(lassoexp, file="LASSO.geneExp.txt", sep="\t", quote=F, row.names=T, col.names=T)



#SVM分析
#引用包
library(e1071)
library(kernlab)
library(caret)



set.seed(123)
inputFile="diffGeneExp.txt"        #输入文件

#读取输入文件
data=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)

data <- read.csv('info_merge_12.csv',header = T, check.names=F, row.names = 1)

data=t(data)

group=ifelse(grepl("^CON", row.names(rt)), "CON", "SCI")

#SVM-RFE分析
Profile=rfe(x=data,
            y=as.numeric(as.factor(group)),
            sizes = c(2,4,6,8, seq(10,40,by=3)),
            rfeControl = rfeControl(functions = caretFuncs, method = "cv"),
            methods="svmRadial")

#绘制图形
pdf(file="SVM-RFE.pdf", width=6, height=5.5)
par(las=1)
x = Profile$results$Variables
y = Profile$results$RMSE
plot(x, y, xlab="Variables", ylab="RMSE (Cross-Validation)", col="darkgreen")
lines(x, y, col="darkgreen")
#标注交叉验证误差最小的点
wmin=which.min(y)
wmin.x=x[wmin]
wmin.y=y[wmin]
points(wmin.x, wmin.y, col="blue", pch=16)
text(wmin.x, wmin.y, paste0('N=',wmin.x), pos=2, col=2)
dev.off()

#输出选择的基因
featureGenes=Profile$optVariables
write.table(file="SVM-RFE.gene.txt", featureGenes, sep="\t", quote=F, row.names=F, col.names=F)
rt1=t(data)
svmexp=rt1[lassoGene,,drop=F]
svmexp=as.data.frame(svmexp)
colnames(svmexp)=gsub("(.*?)\\-(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1\\-\\2\\-\\3\\-\\4", colnames(svmexp))
write.table(lassoexp, file="SVM.geneExp.txt", sep="\t", quote=F, row.names=T, col.names=T)


#引用包
library(randomForest)
set.seed(123456)

inputFile="diffGeneExp.txt"       #输入文件

rf=randomForest(as.factor(y)~., data=rt, ntree=1000)
pdf(file="森林.pdf", width=6, height=6)
plot(rf, main="Random forest", lwd=2)
dev.off()

#找出误差最小的点
optionTrees=which.min(rf$err.rate[,1])
optionTrees
rf2=randomForest(as.factor(y)~., data=rt, ntree=optionTrees)

#查看基因的重要性
importance=importance(x=rf2)

#绘制基因的重要性图
pdf(file="GeneIm.pdf", width=6.2, height=5.8)
varImpPlot(rf2, main="")
dev.off()

#挑选疾病特征基因
rfGenes=importance[order(importance[,"MeanDecreaseGini"], decreasing = TRUE),]
rfGenes=names(rfGenes[rfGenes>2])     #挑选重要性评分大于2的基因
#rfGenes=names(rfGenes[1:30])         #挑选重要性评分最高的30个基因
write.table(rfGenes, file="随机森林Genes.txt", sep="\t", quote=F, col.names=F, row.names=F)

#输出重要基因的表达量
sigExp=t(data[,rfGenes])
sigExpOut=rbind(ID=colnames(sigExp),sigExp)
write.table(sigExpOut, file="imGeneExp.txt", sep="\t", quote=F, col.names=F)

rm(list = ls()) 

library(limma)  
library(neuralnet)
library(NeuralNetTools)
library(neuralnet);library(NeuralNetTools);library(ggplot2);library(ggpol)

expFile="LASSO.geneExp.txt"     #特征基因表达数据文件
diffFile="diff.txt"         #差异基因的文件


#读取表达文件，并对输入文件整理
rt=read.table(expFile, header=T, sep="\t", check.names=F)

rt <- read.csv('8个基因.csv',header = T, check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)

#读取差异基因的文件
diffRT=read.table(diffFile, header=T, sep="\t", check.names=F, row.names=1)

diffRT=read.csv('8个基因_deg.csv',header = T, check.names=F, row.names = 1)
diffRT=diffRT[row.names(data),]

#基因评分
dataUp=data[diffRT[,"logFC"]>0,]
dataDown=data[diffRT[,"logFC"]<0,]
dataUp2=t(apply(dataUp,1,function(x)ifelse(x>median(x),1,0)))
dataDown2=t(apply(dataDown,1,function(x)ifelse(x>median(x),0,1)))

#输出基因评分的结果
outTab=rbind(dataUp2, dataDown2)
outTab=rbind(id=colnames(outTab), outTab)
write.table(dataUp2, file="基因评分.txt", sep="\t", quote=F, col.names=T)
write.csv(dataUp2, file = '基因评分.csv')


#####构建模型
inputFile="基因评分.txt"       #输入文件
#读取输入文件
data=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)
data=as.data.frame(t(data))

data <- read.csv('基因评分.csv',header = T, check.names=F, row.names = 1)

data=as.data.frame(t(data))


#获取样品分组信息
group=gsub("(.*)\\-(.*)\\-(.*)\\-(.*)\\-(.*)", "\\5", row.names(data))
group=ifelse(grepl("^C", row.names(data)), "C", "T")


data$C=ifelse(group=="C", 1, 0)
data$T=ifelse(group=="T", 1, 0)
data

#data$label <- as.factor(group)
fit=neuralnet(Tlr2+Icam1~., data, hidden=5)


#神经网络模型
fit=neuralnet(C+T~., data, hidden=5)
fit$result.matrix
fit$weight
plot(fit)

pdf(file="神经网络模型.pdf", width=10, height=10)
plotnet(fit)
dev.off()

## 可视化模型中变量的重要性
olden(fit)+ggtitle("Variable importance using connection weights")

## 可视化模型的预测效果
mlppre <- predict(fit,data)
## 计算出预测的类别
mlpprelab <- apply(mlppre , 1, which.max)
## 可视化预测结果的## 可视化预测的混淆矩阵
ggplot() + geom_confmat(aes(x = data$label, y = mlpprelab),
                        normalize = TRUE, text.perc = TRUE)+
  labs(x = "Reference",y = "Prediction")+
  scale_fill_gradient2(low="darkblue", high="lightgreen")


#利用模型预测结果
net.predict=compute(fit, data)$net.result
net.prediction=c("CON", "SCI")[apply(net.predict, 1, which.max)]
predict.table=table(group, net.prediction)
predict.table
conAccuracy=predict.table[1,1]/(predict.table[1,1]+predict.table[1,2])
treatAccuracy=predict.table[2,2]/(predict.table[2,1]+predict.table[2,2])
paste0("Con accuracy: ", sprintf("%.3f", conAccuracy))
paste0("Treat accuracy: ", sprintf("%.3f", treatAccuracy))

#输出预测结果
colnames(net.predict)=c("CON", "SCI")
outTab=rbind(id=colnames(net.predict), net.predict)
write.table(outTab, file="neural.predict.txt", sep="\t", quote=F, col.names=F)


library(pROC)                   
inputFile="neural.predict.txt"      

rt=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)

y=gsub("(.*)\\-(.*)\\-(.*)\\-(.*)\\-(.*)", "\\5", row.names(rt))

y=ifelse(grepl("^CON", row.names(rt)), "CON", "SCI")
y=ifelse(y=="CON", 0, 1)

#绘制ROC曲线
roc1=roc(y, as.numeric(rt[,2]))
ci1=ci.auc(roc1, method="bootstrap")
ciVec=as.numeric(ci1)
pdf(file="ROC.pdf", width=5, height=5)
plot(roc1, print.auc=TRUE, col="red", legacy.axes=T, main="Train group")
text(0.39, 0.43, paste0("95% CI: ",sprintf("%.03f",ciVec[1]),"-",sprintf("%.03f",ciVec[3])), col="red")
dev.off()


install.packages("sparkline")
install.packages("Metrics")
install.packages("ggpol")
install.packages("visNetwork")
install.packages("sparkline")
if (!require("visTree")) install.packages("visTree")
library(visTree)  # 加载包
#本代码未设置验证集
library(readr)
library(VIM)
library(caret)
library(rpart)
library(rpart.plot)
library(Metrics)
library(stringr)
library(rpart)
library(tibble)
library(bitops)
library(rattle)
library(rpart.plot)
library(RColorBrewer)
library(tidyverse)
library(limma)
library(pheatmap)
library(visNetwork)
library(ggpol)
library(ggplot2)
library(sparkline)

data<-read.table(file="diffGeneExp.txt",sep = "\t",header = T,check.names=F, row.names=1)

data=t(data)
group=gsub("(.*)\\_(.*)", "\\2", row.names(data))

data <- read.csv('info_merge_12.csv',header = T, check.names=F, row.names = 1)

data=t(data)


group=ifelse(grepl("^CON", row.names(data)), "CON", "SCI")



dim(data)
colnames(data)
aggr(data)
set.seed(123)
data2<-as.data.frame(data)
#建模
mod1<-rpart(as.factor(group)~.,data = data2,method = "class",cp=0.000001)
#显示重要性
importances <- varImp(mod1)
importances %>%
  arrange(desc(Overall))

mod1$cp
#查看模型最低CP值
#Complexity parameter是决策树每一次分裂时候最小的提升量，用于平衡模型精确度于复杂度
plotcp(mod1)
#模型优化（取最低CP值）
mod1<-rpart(as.factor(group)~.,data = data2,method = "class",cp=0.00028)
visTree(mod1,main = "Decision Tree",height = "600px",
        colorY = c("greenYellow","hotPink","yellow"),legendWidth=0.2,legendNcol=2,  nodesFontSize = 16,edgesFontSize = 10,)




library(pROC)
library(tidyverse)
TrainRawData <- read.csv("8个基因.csv",row.names = 1,check.names = F)  # 行名为全部基因名，每列为样本名

colnames(TrainRawData) <- gsub('.', '-', colnames(TrainRawData), fixed = T)

TrainGroup <- read.csv("group.csv") # 为每个样本的分组信息（tumor和control）
colnames(TrainGroup) <- c('sample', 'group')
colnames(TrainGroup)

TrainData <- read.csv("Calb1.csv",row.names = 1)


HubGene <- data.frame(symbol = "Icam1	")
TrainData <- TrainRawData[HubGene$symbol, ] %>% t() %>% as.data.frame()
TrainData <- merge(TrainData, TrainGroup, by.x = "row.names", by.y = 'sample')
TrainData <- column_to_rownames(TrainData, var = 'Row.names')
TrainData[,1:1]
# ROC计算
roc <- roc (TrainData[,2], TrainData[,1],
           # controls=df[,2][df[,1]=="Good"],  # 可以设置实验组或对照组
           # cases=df[,2][df[,1]=="Poor"],
           smooth = F)       # 曲线是否光滑，当光滑时，无法计算置信区间
           
roc$auc
TrainData[, 1]
plot(roc, 
     main = paste0("ROC Curve for Disease Prediction of ", colnames(TrainData)[1]), # 设置主标题
     col = "red", # 设置曲线颜色
     lwd = 2,  # 线条宽度
     print.auc = T, # 打印AUC的值
     print.auc.x = 0.4, # AUC值得位置（x轴）
     print.auc.y = 0.5, # AUC值得位置（y轴）
     print.auc.pattern = 'AUC=%.3f', # AUC值得格式，表明保留三位小数
     print.auc.cex = 1.2,  # AUC值字体大小
     grid = c(0.5,0.2), # 网格线设置
     grid.col = "gray", # 网格线颜色
     xlab = "False Positive Rate (1 - Specificity)",  # x轴标签  
     ylab = "True Positive Rate (Sensitivity)",  # y轴标签 
     font.lab = 2,  # 轴标签字体样式  
     cex.axis = 1.2,  # 轴标签字体大小  
     cex.main = 1.5  # 主标题字体大小  
)          

# 定义基因列表
gene <- c("Tlr2")

# 循环处理每个基因
roc_plots <- lapply(gene, function(gene) {
  # 提取单个基因的数据并转换格式
  TrainData <- TrainRawData[gene, ] %>% t() %>% as.data.frame()
  TrainData <- merge(TrainData, TrainGroup, by.x = "row.names", by.y = 'sample')
  TrainData <- column_to_rownames(TrainData, var = 'Row.names')
  
  # 计算ROC曲线
  roc_obj <- roc(TrainData[,2], TrainData[,1], smooth = FALSE)
  
  # 打印AUC值
  print(paste0("AUC for ", gene, ": ", auc(roc_obj)))
  
  # 绘制ROC曲线
  plot(roc_obj,
       main = paste0("ROC Curve for Disease Prediction of ", gene),
       col = "red",
       lwd = 2,
       print.auc = TRUE,
       print.auc.x = 0.4,
       print.auc.y = 0.5,
       print.auc.pattern = 'AUC=%.3f',
       print.auc.cex = 1.2,
       grid = c(0.5,0.2),
       grid.col = "gray",
       xlab = "False Positive Rate (1 - Specificity)",
       ylab = "True Positive Rate (Sensitivity)",
       font.lab = 2,
       cex.axis = 1.2,
       cex.main = 1.5)
})



# 创建一个函数来计算并绘制单个基因的ROC曲线，并在图上标注AUC值
plot_roc <- function(gene) {
  # 提取单个基因的数据并转换格式
  TrainData <- TrainRawData[gene, ] %>% t() %>% as.data.frame()
  TrainData <- merge(TrainData, TrainGroup, by.x = "row.names", by.y = 'samples')
  TrainData <- column_to_rownames(TrainData, var = 'Row.names')
  
  # 计算ROC曲线
  roc_obj <- roc(TrainData[,2], TrainData[,1], smooth = FALSE)
  # 计算AUC值
  auc_value <- auc(roc_obj)
  # 打印AUC值
  print(paste0("AUC for ", gene, ": ", auc_value))
  # 绘制ROC曲线并返回绘图对象
  p <- ggroc(roc_obj, legacy.axes = TRUE, col = "red") +  # 设置曲线颜色为红色
    theme_classic() +
    # 改用 annotate 来画固定的线段
    annotate("segment", x = 0, y = 0, xend = 1, yend = 1, colour='grey', linetype = 'dotdash') +
    ggtitle(paste0("ROC Curve for ", gene)) +
    theme(plot.title = element_text(hjust = 0.5)) +
    annotate("text", x = .75, y = .25, label = paste0("AUC = ", round(auc_value, 3)), color="black", size=4)
  return(p)
}
library(patchwork)
gene <- c("Calb1", "Grin2b")
# 使用lapply生成所有基因的ROC曲线图
roc_plots <- lapply(genes, plot_roc)
#2行3列的布局

ggsave('heatmap_by_GSVA.pdf', width = 7, height = 5)  



combined_plot <- wrap_plots(roc_plots, ncol = 3, nrow = 2)
# 显示组合后的图像

dev.off()


print(combined_plot)

td=t(TrainRawData)

#两两相关性散点图 ggplot
Icam1 <- td[,"Icam1"]
Tlr2 <- td[,"Tlr2"]
MFAP4 <- td[,"MFAP4"]
CCDC80 <- td[,"CCDC80"]

cor.test (Icam1, Tlr2,method="spearman")

install.packages("ggplot2")
library(ggplot2)
p1 <- ggplot(td, aes(x = Icam1, y = Tlr2))
p2 <- p1 + geom_point() 
p3 <- p2 + geom_smooth(method="lm")
p3
library(ggpubr)

td_df <- as.data.frame(td)

ggscatter(td_df, x = "Icam1", y = "Tlr2", 
          color = "red3",fill = "lightgray",
          add = "reg.line", conf.int = TRUE, 
          add.params = list( color = "black",fill = "lightgray",fill = "lightgray"),
          cor.coef = T,
          cor.coeff.args = list(),
          cor.method = "pearson",
          cor.coef.coord = c(25, 40),
          cor.coef.size = 8)

colnames(td)


library(ggpubr)
ggscatter(td, x = "MFAP5", y = "MFAP4")

str(td)

library(AnnoProbe)
library(GEOquery)
library(ggplot2)
library(ggstatsplot)
library(patchwork)
library(reshape2)
library(stringr)
library(limma)
library(tidyverse)


# 多对一取均值
exp <- avereps(TrainData[,-c(1,2)],ID = TrainData$TGFB3) %>% 
  as.data.frame()

dat <- as.matrix(exp[,pd$geo_accession])
dim(dat)
fivenum(dat['CRP',])
fivenum(dat['GAPDH',])
dat[1:5, 1:6]
save(gse_number, dat, group_list, pd, file = 'step1_output.Rdata')














