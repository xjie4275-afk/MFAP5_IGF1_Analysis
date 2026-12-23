
library(Seurat)
out <- module_dir("07_fibroblast")
source("R/seurat_helpers.R")
obj <- read_rds(file.path(module_dir("05_scRNA"),"allcells_annotated.rds"))
expected <- colnames(obj)[obj$celltype==cfg$fibroblast_label]
if(length(expected)<5L) stop("Verify fibroblast_label")
if(cfg$fib_mode=="raw"){
  fib <- prepare_rna(subset(obj,cells=expected))
  fib <- cluster_rna(fib,cfg$fib_resolution,cfg$fib_integration)
  saveRDS(fib,file.path(out,"fibroblast_unannotated.rds"))
  write.csv(FindAllMarkers(fib,only.pos=TRUE),file.path(out,"fibroblast_markers.csv"),row.names=FALSE)
} else if(cfg$fib_mode=="clustered"){
  fib <- prepare_rna(read_rds(cfg$fib_clustered_rds))
} else if(cfg$fib_mode=="annotated"){
  fib <- prepare_rna(read_rds(cfg$fib_annotated_rds))
  fib <- use_annotation(fib,cfg$fib_annotation_column,"fib_cluster")
} else stop("fib_mode: raw, clustered, annotated")
if(!all(colnames(fib)%in%expected)) stop("Fibroblast barcode mismatch; use actual matched objects")
for(nm in c("sample","donor","group")) fib[[nm]] <- obj[[]][colnames(fib),nm]
if(cfg$fib_mode!="annotated") fib <- annotate_clusters(fib,cfg$fib_cluster_annotations,
  file.path(out,"fib_annotation_to_fill.csv"),"fib_cluster","fib_cluster")
reduction <- if(cfg$fib_mode=="annotated") cfg$fib_reduction else fib@misc$analysis_reduction
if(is.null(reduction)) reduction <- cfg$fib_reduction
if(!reduction %in% Reductions(fib)) stop("Milo reduction missing: ",reduction)
saveRDS(fib,file.path(out,"fibroblast_annotated.rds"))
save_plot(DimPlot(fib,group.by="fib_cluster",label=TRUE),file.path(out,"Fig6A_fibroblast_UMAP.pdf"),8,6)
genes <- intersect(c("SLPI",cfg$target_genes),rownames(fib))
if(length(genes)) save_plot(FeaturePlot(fib,features=genes),file.path(out,"Fig6C_MFAP_SLPI.pdf"),10,5)
markers <- "data/single_cell/fibroblast_markers.txt"
if(file.exists(markers)) {genes <- intersect(readLines(markers),rownames(fib)); if(length(genes)) save_plot(DotPlot(fib,features=genes)+RotatedAxis(),file.path(out,"Fig6B_markers.pdf"),11,6)}
md <- fib[[]]
prop <- as.data.frame(table(donor=md$donor,group=md$group,fib_cluster=md$fib_cluster))
prop <- prop[ave(prop$Freq,interaction(prop$donor,prop$group,drop=TRUE),FUN=sum)>0,]
prop$proportion <- prop$Freq/ave(prop$Freq,interaction(prop$donor,prop$group,drop=TRUE),FUN=sum)
write.csv(prop,file.path(out,"fibroblast_donor_proportions.csv"),row.names=FALSE)
# c01 identity marker ranking: cell-level descriptive, not donor-level confirmatory.
if(cfg$c01_label %in% levels(Idents(fib))&&length(levels(Idents(fib)))>1L) {
 ident <- FindMarkers(fib,ident.1=cfg$c01_label,ident.2=NULL,logfc.threshold=0,min.pct=0)
 ident$gene <- rownames(ident)
 write.csv(ident,file.path(out,"c01_identity_DEG.csv"),row.names=FALSE)
 heal_path <- file.path(module_dir("06_pseudobulk"),"fibroblasts_healing_DEG.csv")
 heal <- if(file.exists(heal_path)) read_table(heal_path,c("gene","logFC")) else NULL
 fccol <- intersect(c("avg_log2FC","avg_logFC"),names(ident))[1]
 if(!is.na(fccol)&&!is.null(heal)) {
  d <- merge(ident[,c("gene",fccol)],heal[,c("gene","logFC")],by="gene")
  names(d) <- c("gene","c01_identity_logFC","healing_logFC")
  write.csv(d,file.path(out,"Fig6E_joint_logFC.csv"),row.names=FALSE)
  save_plot(ggplot2::ggplot(d,ggplot2::aes(c01_identity_logFC,healing_logFC))+ggplot2::geom_point(alpha=.4,size=.7)+ggplot2::theme_classic(),file.path(out,"Fig6E_joint_logFC.pdf"))
 }
}
# 4. Milo neighborhood differential abundance: cell-level graph, donor-level
# abundance counts and edgeR model. Spatial FDR accounts for overlapping
# neighborhoods; it is not the P value from a cell-level proportion test.
# Differential abundance within healing vs non-healing donors.
cells <- rownames(md)[md$group %in% cfg$healing_groups]
s <- subset(fib,cells=cells)
sce <- as.SingleCellExperiment(s,assay="RNA")
SingleCellExperiment::reducedDim(sce,"PCA") <- Embeddings(s,reduction)
SingleCellExperiment::reducedDim(sce,"UMAP") <- Embeddings(s,"umap")
d_use <- min(cfg$milo_d,ncol(SingleCellExperiment::reducedDim(sce,"PCA")))
k_use <- min(cfg$milo_k,ncol(s)-1L)
if(d_use<2||k_use<2) stop("Too few cells/dimensions for Milo")
m <- miloR::Milo(sce)
# Construct the kNN graph and sample representative overlapping neighborhoods.
m <- miloR::buildGraph(m,k=k_use,d=d_use)
m <- miloR::makeNhoods(m,k=k_use,d=d_use,prop=cfg$milo_prop,refined=TRUE)
m <- miloR::calcNhoodDistance(m,d=d_use)
mmeta <- as.data.frame(SummarizedExperiment::colData(m))
# Each donor is one count column, regardless of how many cells were sequenced.
m <- miloR::countCells(m,meta.data=mmeta,samples="donor")
design <- unique(mmeta[,c("donor","group")])
if(anyDuplicated(design$donor)) stop("Mixed groups per donor; adapt statistical design.")
rownames(design) <- design$donor
design <- design[colnames(miloR::nhoodCounts(m)),,drop=FALSE]
design$group <- factor(design$group,levels=cfg$healing_groups)
stopifnot(all(table(design$group)>=2))
# Healing coefficient: positive logFC represents enriched neighborhoods in
# the second specified healing level; spatial FDR is the evidence measure.
da <- miloR::testNhoods(m,design=~group,design.df=design)
write.csv(da,file.path(out,"Milo_DA_results.csv"),row.names=FALSE)
m <- miloR::buildNhoodGraph(m)
save_plot(miloR::plotNhoodGraphDA(m,da,layout="UMAP",alpha=cfg$fdr),file.path(out,"Fig6D_Milo.pdf"),8,6)
saveRDS(list(milo=m,da=da),file.path(out,"milo.rds"))
# ECM / remodeling / repair scores, with exact genes supplied by user.
gs <- if(file.exists(cfg$score_genes_file)) read_table(cfg$score_genes_file,c("program","gene")) else data.frame(program=character(),gene=character())
for(nm in c("ECM_organization","matrix_remodeling","repair_integrity")){
 g <- intersect(unique(gs$gene[gs$program==nm]),rownames(fib))
 if(length(g)<2) {message("Supply original ",nm," gene set");next}
 fib <- score_program(fib,gs$gene[gs$program==nm],nm,out)
 save_plot(FeaturePlot(fib,features=nm),file.path(out,paste0(nm,"_UMAP.pdf")))
}
saveRDS(fib,file.path(out,"fibroblast_scored.rds"))
# Record cell-level scores and donor-level c01 summaries, avoid treating cells as donors.
md <- fib[[]]
score_names <- intersect(c("ECM_organization","matrix_remodeling","repair_integrity"),colnames(md))
if(length(score_names)){
 d <- md[,c("donor","group","fib_cluster",score_names),drop=FALSE]
 write.csv(d,file.path(out,"fibroblast_cell_scores.csv"),row.names=TRUE)
 d <- aggregate(d[score_names],d[c("donor","group","fib_cluster")],mean)
 write.csv(d,file.path(out,"fibroblast_donor_scores.csv"),row.names=FALSE)
}
record_session(out)
