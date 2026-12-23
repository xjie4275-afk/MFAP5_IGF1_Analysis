library(Seurat)
library(monocle3)
library(SeuratDisk)

cds <- readRDS('cds.rds')

head(test.seu)
test.seu$pseudotime <- cds@phenoData@data$Pseudotime
test.seu$celltype <- as.character(test.seu$celltype)

SaveH5Seurat(pbmc3k, file='pbmc3k.h5seurat')
Convert('pbmc3k.h5seurat', dest='h5ad', assay='RNA', overwrite=T)

write.csv(t(as.matrix(HAS2@assays$RNA@counts)), file = "pbmc3k.csv")

