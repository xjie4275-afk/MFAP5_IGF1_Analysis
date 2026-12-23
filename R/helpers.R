need <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
  if(length(missing)) stop("Install required packages: ", paste(missing, collapse=", "))
}
module_dir <- function(name) {
  p <- file.path(cfg$out_dir,name); dir.create(p,recursive=TRUE,showWarnings=FALSE); p
}
read_table <- function(path, required=character()) {
  if(!file.exists(path)) stop("Missing input: ", path)
  # Read IDs as text, let R infer numeric measures only afterwards.
  x <- if(grepl("\\.tsv$",path,ignore.case=TRUE)) read.delim(path,check.names=FALSE,colClasses="character",na.strings=c("","NA")) else
    read.csv(path,check.names=FALSE,colClasses="character",na.strings=c("","NA"))
  id_columns <- c("sample","dataset","group","donor","gene","GeneID","cluster","celltype","fib_cluster","program","cell","target","replicate","panel","endpoint","analysis","algorithm","patient","directory","source","target","tissue","source_group")
  for(nm in setdiff(names(x),id_columns)) x[[nm]] <- type.convert(x[[nm]],as.is=TRUE)
  if(anyDuplicated(names(x))) stop("Duplicate columns: ",path)
  if(!nrow(x)) stop("No rows in input: ",path)
  if(!all(required %in% names(x))) stop("Missing columns in ",path,": ",paste(setdiff(required,names(x)),collapse=", "))
  x
}
read_matrix <- function(path, is_counts=FALSE) {
  d <- read_table(path)
  if(ncol(d)<2) stop("Expected gene column plus samples: ",path)
  genes <- trimws(as.character(d[[1]]))
  if(anyNA(genes)||any(!nzchar(genes))||anyDuplicated(genes)) stop("Resolve gene IDs/duplicates first: ",path)
  m <- as.matrix(d[-1]); suppressWarnings(storage.mode(m) <- "double")
  rownames(m) <- genes
  if(any(!is.finite(m))||anyDuplicated(colnames(m))) stop("Invalid/duplicate sample columns: ",path)
  if(is_counts && (any(m<0)||any(abs(m-round(m))>1e-7))) stop("Raw nonnegative integer counts required: ",path)
  if(is_counts) { valid_counts(m); storage.mode(m) <- "integer" }
  m
}
match_meta <- function(m,meta,id="sample") {
  check_ids(meta[[id]],id,unique=TRUE)
  check_ids(colnames(m),"matrix sample IDs",unique=TRUE)
  if(!setequal(colnames(m),meta[[id]])) stop("Sample metadata mismatch (missing or extra samples)")
  a <- meta[match(colnames(m),meta[[id]]),,drop=FALSE]
  rownames(a) <- a[[id]]
  stopifnot(identical(rownames(a),colnames(m)))
  a
}
write_matrix <- function(m,path) {
  write.csv(data.frame(gene=rownames(m),m,check.names=FALSE),path,row.names=FALSE)
}
save_plot <- function(p, path, width=7,height=5) {
  ggplot2::ggsave(path,p,width=width,height=height,bg="white")
}
record_session <- function(out) writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
plot_pca <- function(m,meta,title="PCA") {
  pc <- prcomp(t(m),center=TRUE,scale.=FALSE)
  v <- 100*pc$sdev^2/sum(pc$sdev^2)
  if(ncol(pc$x)<2L || sum(pc$sdev^2)==0) stop("Too little variation for PCA")
  d <- data.frame(PC1=pc$x[,1],PC2=pc$x[,2],meta[rownames(pc$x),,drop=FALSE],check.names=FALSE)
  ggplot2::ggplot(d,ggplot2::aes(PC1,PC2,color=group)) + ggplot2::geom_point(size=3) +
    ggplot2::labs(title=title,x=sprintf("PC1 (%.1f%%)",v[1]),y=sprintf("PC2 (%.1f%%)",v[2])) +
    ggplot2::theme_classic()
}
volcano <- function(d,title="Differential expression") {
  d$status <- ifelse(d$adj.P.Val<cfg$fdr & d$logFC>=cfg$logfc,"Up",
                     ifelse(d$adj.P.Val<cfg$fdr & d$logFC<=-cfg$logfc,"Down","NS"))
  d$y <- -log10(pmax(d$P.Value,.Machine$double.xmin))
  ggplot2::ggplot(d,ggplot2::aes(logFC,y,color=status))+
    ggplot2::geom_point(size=0.9,alpha=.75)+ggplot2::scale_color_manual(values=c(Up="#C95F64",Down="#437DA8",NS="grey75"))+
    ggplot2::labs(title=title,x="log2 fold change",y="-log10(P)")+
    ggplot2::theme_classic()
}
gene_map <- function(x) {
  need(c("clusterProfiler","org.Hs.eg.db"))
  x <- intersect(unique(as.character(x)),AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db,keytype="SYMBOL"))
  if(!length(x)) return(data.frame(SYMBOL=character(),ENTREZID=character()))
  suppressMessages(clusterProfiler::bitr(x,fromType="SYMBOL",toType="ENTREZID",OrgDb=org.Hs.eg.db::org.Hs.eg.db))
}
enrich_symbols <- function(genes,background,out,prefix) {
  need(c("clusterProfiler","org.Hs.eg.db","enrichplot"))
  if(!isTRUE(cfg$run_enrichment)||!length(genes)) return(invisible(NULL))
  bg <- gene_map(background); gm <- gene_map(genes)
  write.csv(gm,file.path(out,paste0(prefix,"_id_mapping.csv")),row.names=FALSE)
  g <- unique(gm$ENTREZID); u <- unique(bg$ENTREZID)
  if(!length(g)||!length(u)) {warning("No mapped Entrez IDs");return(invisible(NULL))}
  go <- clusterProfiler::enrichGO(gene=g,universe=u,OrgDb=org.Hs.eg.db::org.Hs.eg.db,keyType="ENTREZID",ont="BP",pAdjustMethod="BH")
  kk <- optional_task(kegg_enrichment(g,universe=u),out,paste0(prefix," KEGG"))
  for(nm in c("GO","KEGG")) {
    e <- if(nm=="GO") go else kk
    if(is.null(e)) next
    write.csv(as.data.frame(e),file.path(out,paste0(prefix,"_",nm,".csv")),row.names=FALSE)
    if(nrow(as.data.frame(e))) save_plot(enrichplot::dotplot(e,showCategory=15),file.path(out,paste0(prefix,"_",nm,".pdf")))
  }
  invisible(list(go=go,kegg=kk))
}

# Strong input checks for all steps; retain numbers such as "001" as labels.
check_ids <- function(x, label, unique=FALSE) {
  x <- as.character(x)
  if(anyNA(x)||any(!nzchar(trimws(x)))) stop("Missing/blank ",label)
  if(unique && anyDuplicated(x)) stop("Duplicate ",label)
  invisible(x)
}
read_rds <- function(path) {
  if(!file.exists(path)) stop("Missing RDS input: ",path)
  readRDS(path)
}
matrix_values <- function(x) {
  if(inherits(x,"sparseMatrix") && "x" %in% methods::slotNames(x)) x@x else as.vector(x)
}
valid_counts <- function(m) {
  v <- matrix_values(m)
  if(any(!is.finite(v))||any(v<0)||any(abs(v-round(v))>1e-7)) stop("Expected raw nonnegative integer counts")
  if(length(v)&&max(v)>.Machine$integer.max) stop("Count exceeds R integer range")
  invisible(TRUE)
}
group_factor <- function(x,levels,min_n=2L) {
  g <- factor(x,levels=levels)
  if(anyNA(g)||any(table(g)<min_n)) stop("Unknown groups or insufficient independent samples: ",paste(names(table(g)),table(g),sep="=",collapse=", "))
  g
}
finite_cor <- function(x,y,method="pearson") {
  k <- is.finite(x)&is.finite(y)
  if(sum(k)<3L||sd(x[k])==0||sd(y[k])==0) return(NULL)
  if(method=="spearman") cor.test(x[k],y[k],method=method,exact=FALSE) else cor.test(x[k],y[k],method=method)
}
safe_filename <- function(x) gsub("[^A-Za-z0-9_.-]","_",x)
# Save log before collecting external-DB outputs; errors are explicit, never filled with dummy pathways.
optional_task <- function(expr,out,label) {
  tryCatch(force(expr),error=function(e){
    msg <- paste(label,"FAILED:",conditionMessage(e))
    cat(msg,"\n",file=file.path(out,"optional_analysis_errors.txt"),append=TRUE)
    warning(msg,call.=FALSE)
    NULL
  })
}
kegg_enrichment <- function(genes,universe=NULL,ranked=FALSE) {
  if(!isTRUE(cfg$run_kegg)) return(NULL)
  if(nzchar(cfg$kegg_gmt)) {
    term <- clusterProfiler::read.gmt(cfg$kegg_gmt)
    if(ranked) clusterProfiler::GSEA(genes,TERM2GENE=term,pvalueCutoff=1,verbose=FALSE)
    else clusterProfiler::enricher(genes,universe=universe,TERM2GENE=term,pAdjustMethod="BH")
  } else {
    if(ranked) clusterProfiler::gseKEGG(genes,organism="hsa",pvalueCutoff=1,verbose=FALSE)
    else clusterProfiler::enrichKEGG(genes,universe=universe,organism="hsa",pAdjustMethod="BH")
  }
}
