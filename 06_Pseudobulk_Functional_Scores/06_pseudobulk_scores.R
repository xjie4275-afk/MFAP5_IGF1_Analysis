# Figure 4F-I,N-O, S4F-I: independent donor-level summaries.
source("config.R");need(c("Seurat","Matrix","DESeq2","ggplot2","dplyr","tidyr"))
library(Seurat)
source("R/seurat_helpers.R")
out <- module_dir("06_pseudobulk")
obj <- readRDS(file.path(module_dir("05_scRNA"),"allcells_annotated.rds"))
DefaultAssay(obj) <- "RNA"
# This helper pools raw counts by donor inside one cell type/clinical contrast.
# 1. Aggregate raw UMIs by independent donor, separately for each cell type.
pseudobulk <- function(obj,groups=cfg$healing_groups,min_cells=cfg$pb_min_cells) {
 md <- obj[[]]; cells <- rownames(md)[md$group %in% groups]
 md <- md[cells,,drop=FALSE]
 d <- unique(md[,c("donor","group")])
 if(anyDuplicated(d$donor)) stop("Donor has multiple groups: specify paired design rather than independent contrast.")
 n <- table(md$donor); donor_keep <- names(n)[n>=min_cells]
 md <- md[md$donor %in% donor_keep,,drop=FALSE]
 d <- d[d$donor %in% donor_keep,,drop=FALSE]
 d$group <- group_factor(d$group,groups); rownames(d) <- d$donor
 if(any(table(d$group)<2)) stop("Too few independent donors")
 cts <- GetAssayData(obj,assay="RNA",layer="counts")[,rownames(md),drop=FALSE]
 valid_counts(cts)
 idx <- match(md$donor,d$donor)
 # Sparse indicator: cell x donor; multiplying gene x cell by this matrix
 # yields gene x donor raw integer counts. No averaging of log-normalized cells.
 design <- Matrix::sparseMatrix(i=seq_len(nrow(md)),j=idx,x=1, dims=c(nrow(md),nrow(d)))
 pb <- as.matrix(cts%*%design);rownames(pb) <- rownames(cts);colnames(pb) <- d$donor
 valid_counts(pb);storage.mode(pb) <- "integer"
 # 2. Fit a negative-binomial model; the coefficient compares healing to
 # nonhealing (levels configured in healing_groups), with donor as replicate.
 dds <- DESeq2::DESeqDataSetFromMatrix(pb,colData=d,design=~group)
 dds <- dds[rowSums(DESeq2::counts(dds))>=cfg$pb_min_gene_counts,]
 if(nrow(dds)<2L) stop("Too few genes after pseudobulk filter")
 dds <- DESeq2::DESeq(dds,sfType=cfg$deseq_size_factors)
 rr <- as.data.frame(DESeq2::results(dds,contrast=c("group",rev(groups))))
 rr$gene <- rownames(rr);rr$logFC <- rr$log2FoldChange;rr$P.Value <- rr$pvalue;rr$adj.P.Val <- rr$padj
 list(dds=dds,res=rr,normalized=DESeq2::counts(dds,normalized=TRUE),meta=d)
}
fib <- subset(obj,cells=rownames(obj[[]])[obj$celltype==cfg$fibroblast_label])
basal <- subset(obj,cells=rownames(obj[[]])[obj$celltype==cfg$basal_label])
# 3. Save donor counts, full differential expression and target genes.
for(nm in c("fibroblasts","basal")) {
 sub <- if(nm=="fibroblasts") fib else basal
 pb <- pseudobulk(sub)
 write.csv(pb$res,file.path(out,paste0(nm,"_healing_DEG.csv")),row.names=FALSE)
 write_matrix(pb$normalized,file.path(out,paste0(nm,"_normalized_pseudobulk.csv")))
 write.csv(pb$meta,file.path(out,paste0(nm,"_donor_metadata.csv")),row.names=FALSE)
 saveRDS(pb,file.path(out,paste0(nm,"_pseudobulk.rds")))
 for(g in intersect(c(cfg$target_genes,"IGF1","IGF1R","ITGA6","ITGB4"),rownames(pb$normalized))){
  z <- data.frame(donor=colnames(pb$normalized),group=pb$meta$group,value=log2(pb$normalized[g,]+1),row.names=NULL)
  write.csv(z,file.path(out,paste0(nm,"_",g,".csv")),row.names=FALSE)
  if(length(unique(z$group))==2) {
   wt <- wilcox.test(value~group,z,exact=FALSE)
   write.csv(data.frame(p=wt$p.value),file.path(out,paste0(nm,"_",g,"_test.csv")),row.names=FALSE)
  }
  save_plot(ggplot2::ggplot(z,ggplot2::aes(group,value,color=group))+ggplot2::geom_boxplot(outlier.shape=NA)+ggplot2::geom_jitter(width=.08)+ggplot2::theme_classic(),file.path(out,paste0(nm,"_",g,".pdf")))
 }
}
rr <- readRDS(file.path(out,"fibroblasts_pseudobulk.rds"))$res
save_plot(volcano(rr[is.finite(rr$logFC)&!is.na(rr$P.Value)&!is.na(rr$adj.P.Val),]),file.path(out,"FigS4F_volcano.pdf"))
# 4. Score basal and fibroblast programs using AddModuleScore with supplied
# exact gene membership. Then average scores within donors, not across groups.
# Score definitions must be supplied as full verified gene sets in programs.tsv.
# program names should be syntactically simple (e.g., keratinocyte_activation, cell_cycle).
gs <- if(file.exists(cfg$score_genes_file)) read_table(cfg$score_genes_file,c("program","gene")) else data.frame(program=character(),gene=character())
if(!nrow(gs)) message("No verified programs supplied; skip program scoring.")
programs <- split(gs$gene,gs$program)
score_subset <- function(s,program_names){
 for(nm in intersect(program_names,names(programs))){
  g <- intersect(unique(programs[[nm]]),rownames(s))
  if(length(g)<2) stop("Too few detected genes in ",nm)
  s <- score_program(s,programs[[nm]],nm,out)
 }
 s
}
basal <- score_subset(basal,c("keratinocyte_activation","cell_cycle","reepithelialization"))
fib <- score_subset(fib,c("ECM_organization","matrix_remodeling","repair_integrity"))
donor_score <- function(s) {
 md <- s[[]]
 cols <- intersect(names(programs),names(md))
 if(!length(cols)) return(NULL)
 dplyr::summarise(dplyr::group_by(md,donor,group),dplyr::across(dplyr::all_of(cols),mean),.groups="drop")
}
for(nm in c("basal","fibroblast")) {
 ds <- donor_score(if(nm=="basal") basal else fib)
 if(is.null(ds)) {message("No supplied programs for ",nm);next}
 write.csv(ds,file.path(out,paste0(nm,"_donor_scores.csv")),row.names=FALSE)
 for(v in setdiff(names(ds),c("donor","group"))) {
  save_plot(ggplot2::ggplot(ds,ggplot2::aes(group,.data[[v]],color=group))+ggplot2::geom_boxplot(outlier.shape=NA)+ggplot2::geom_jitter(width=.08)+ggplot2::theme_classic(),file.path(out,paste0(nm,"_",v,"_score.pdf")))
 }
}
# 5. Correlate the verified MFAP expression index with IGF1 by donor.
# MFAP index formula is NOT documented precisely. Explicitly choose confirmed formula.
pb <- readRDS(file.path(out,"fibroblasts_pseudobulk.rds"))
if(all(c(cfg$target_genes,"IGF1") %in% rownames(pb$normalized)) && !is.na(cfg$mfap_index_method)) {
 z <- log2(t(pb$normalized[c(cfg$target_genes,"IGF1"),,drop=FALSE])+1)
 v <- z[,cfg$target_genes,drop=FALSE]
 if(cfg$mfap_index_method=="mean_z"&&any(apply(v,2,sd)==0)) stop("Constant gene: cannot calculate z-score")
 idx <- switch(cfg$mfap_index_method,mean_z=rowMeans(scale(v)),mean_log=rowMeans(v),stop("Unknown MFAP index method"))
 d <- data.frame(donor=rownames(z),group=pb$meta$group,MFAP_index=idx,IGF1=z[,"IGF1"])
 write.csv(d,file.path(out,"MFAP_IGF1_index.csv"),row.names=FALSE)
 ct <- finite_cor(d$MFAP_index,d$IGF1)
 if(!is.null(ct)) write.csv(data.frame(n=nrow(d),r=unname(ct$estimate),p=ct$p.value),file.path(out,"MFAP_IGF1_correlation.csv"),row.names=FALSE)
 save_plot(ggplot2::ggplot(d,ggplot2::aes(MFAP_index,IGF1,color=group))+ggplot2::geom_point()+ggplot2::geom_smooth(method="lm",ggplot2::aes(group=1))+ggplot2::theme_classic(),file.path(out,"Fig4O_MFAP_IGF1.pdf"))
} else message("MFAP index not calculated until original formula confirmed.")
saveRDS(basal,file.path(out,"basal_scored.rds"));saveRDS(fib,file.path(out,"fibroblast_scored.rds"))
record_session(out)
