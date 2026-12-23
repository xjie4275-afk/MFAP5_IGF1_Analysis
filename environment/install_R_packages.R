# Run explicitly in your own R 4.3.2 / Bioconductor 3.18 environment.
# Prefer restoring the actual original renv.lock rather than mixing versions.
# Rscript environment/install_R_packages.R --install
args <- commandArgs(trailingOnly=TRUE)
cran <- c("ggplot2","dplyr","tidyr","tibble","readxl","lme4","lmerTest","emmeans",
 "Seurat","igraph","WGCNA","glmnet","randomForest","e1071","pROC","pheatmap","FSA","afex","harmony","remotes")
bioc <- c("sva","limma","DESeq2","SummarizedExperiment","clusterProfiler","org.Hs.eg.db",
 "enrichplot","SingleCellExperiment","miloR","ComplexHeatmap","AnnotationDbi")
missing <- function(x) x[!vapply(x,requireNamespace,logical(1),quietly=TRUE)]
print(data.frame(package=c(cran,bioc,"CellChat"),installed=vapply(c(cran,bioc,"CellChat"),requireNamespace,logical(1),quietly=TRUE)))
if(!"--install" %in% args) quit(save="no",status=0)
options(repos=c(CRAN="https://cloud.r-project.org"))
if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager")
if(length(missing(cran))) install.packages(missing(cran))
if(length(missing(bioc))) BiocManager::install(missing(bioc),ask=FALSE,update=FALSE)
# Install CellChat from the actual recorded release/tag. Explicit opt-in:
if("--cellchat" %in% args&&!requireNamespace("CellChat",quietly=TRUE)){
 if(!requireNamespace("remotes",quietly=TRUE)) install.packages("remotes")
 remotes::install_github("jinworks/CellChat",ref="v2.1.2",upgrade="never")
}
cat("Missing after install: ",paste(missing(c(cran,bioc,"CellChat")),collapse=", "),"\n")
writeLines(capture.output(sessionInfo()),"environment/sessionInfo_actual.txt")
