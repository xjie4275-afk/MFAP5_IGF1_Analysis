# Figure 2E–I, S2A–B. Input: gene SYMBOL x raw integer count matrix.
# Clinical paired-end RNA-seq count analysis; contrast uses the group order
# in config.R. Input must be raw integer counts, not TPM, FPKM or log counts.
source("config.R")
need(c("DESeq2","ggplot2","pheatmap"))
out <- module_dir("04_clinical_bulk")
counts <- read_matrix(cfg$clinical_counts,is_counts=TRUE)
meta <- match_meta(counts,read_table(cfg$clinical_meta,c("sample","group")))
meta$group <- group_factor(meta$group,cfg$clinical_groups)
stopifnot(!anyNA(meta$group),all(table(meta$group)>=2))
dds <- DESeq2::DESeqDataSetFromMatrix(countData=counts,colData=meta,design=~group)
dds <- dds[rowSums(DESeq2::counts(dds)>=cfg$clinical_min_count)>=cfg$clinical_min_samples,]
if(nrow(dds)<2L) stop("Too few expressed genes")
dds <- DESeq2::DESeq(dds,sfType=cfg$deseq_size_factors)
res <- as.data.frame(DESeq2::results(dds,contrast=c("group",rev(cfg$clinical_groups))))
res$gene <- rownames(res);res$logFC <- res$log2FoldChange;res$P.Value <- res$pvalue;res$adj.P.Val <- res$padj
res$selected <- !is.na(res$padj)&res$padj<cfg$fdr&abs(res$logFC)>=cfg$logfc
write.csv(res,file.path(out,"DEG_all.csv"),row.names=FALSE)
v <- DESeq2::varianceStabilizingTransformation(dds,blind=TRUE)
m <- SummarizedExperiment::assay(v)
save_plot(plot_pca(m,meta,"Clinical wound RNA-seq"),file.path(out,"Fig2E_PCA.pdf"))
save_plot(volcano(res[is.finite(res$logFC)&!is.na(res$P.Value)&!is.na(res$padj),]),file.path(out,"Fig2H_volcano.pdf"))
sel <- res$gene[res$selected]
saveRDS(list(dds=dds,vst=v),file.path(out,"clinical_bulk.rds"))
if(length(sel)&&isTRUE(cfg$run_enrichment)) enrich_symbols(sel,rownames(dds),out,"DEG")
# For the exact Figure 2I, supply its actual selected genes (one per line).
heatmap_file <- "data/clinical/figure2I_genes.txt"
if(file.exists(heatmap_file)) {
 gs <- intersect(readLines(heatmap_file),rownames(m)); if(length(gs)>1)
 pheatmap::pheatmap(m[gs,,drop=FALSE],scale="row",annotation_col=meta["group"],filename=file.path(out,"Fig2I_heatmap.pdf"))
}
# GSEA on the full DESeq2 Wald statistic, not on significant DEGs.
if(isTRUE(cfg$run_enrichment)) {
need(c("clusterProfiler","org.Hs.eg.db","enrichplot"))
z <- res[is.finite(res$stat),c("gene","stat")]
gm <- gene_map(z$gene); zz <- merge(z,gm,by.x="gene",by.y="SYMBOL")
zz <- zz[order(abs(zz$stat),decreasing=TRUE),];zz <- zz[!duplicated(zz$ENTREZID),]
rank <- sort(setNames(zz$stat,zz$ENTREZID),decreasing=TRUE)
write.csv(zz,file.path(out,"GSEA_ranked_gene_mapping.csv"),row.names=FALSE)
go <- clusterProfiler::gseGO(rank,OrgDb=org.Hs.eg.db::org.Hs.eg.db,keyType="ENTREZID",ont="BP",pvalueCutoff=1,verbose=FALSE)
kk <- optional_task(kegg_enrichment(rank,ranked=TRUE),out,"GSEA KEGG")
write.csv(as.data.frame(go),file.path(out,"GSEA_GO.csv"),row.names=FALSE)
if(!is.null(kk)) write.csv(as.data.frame(kk),file.path(out,"GSEA_KEGG.csv"),row.names=FALSE)
# Verify exact term IDs against the original.
for(id in c("GO:0030198","GO:0008544")) if(!is.null(go)&&id %in% go@result$ID)
 save_plot(enrichplot::gseaplot2(go,geneSetID=id),file.path(out,paste0(gsub(":","_",id),".pdf")))
for(id in c("hsa04657","hsa04514")) if(!is.null(kk)&&id %in% kk@result$ID)
 save_plot(enrichplot::gseaplot2(kk,geneSetID=id),file.path(out,paste0(id,".pdf")))
saveRDS(list(dds=dds,vst=v,go=go,kegg=kk),file.path(out,"clinical_bulk.rds"))
}
record_session(out)
