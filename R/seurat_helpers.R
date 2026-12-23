# Seurat 5; keep raw count and normalized RNA layers distinct.
prepare_rna <- function(obj, normalize=FALSE) {
  if(!inherits(obj,"Seurat") || !"RNA" %in% names(obj@assays)) stop("RNA Seurat object required")
  DefaultAssay(obj) <- "RNA"
  if(inherits(obj[["RNA"]],"Assay5")) obj <- JoinLayers(obj,assay="RNA")
  x <- GetAssayData(obj,assay="RNA",layer="counts")
  if(!nrow(x)||!ncol(x)) stop("Missing raw RNA counts")
  valid_counts(x)
  if(normalize || !("data" %in% Layers(obj[["RNA"]]))) {
    obj <- NormalizeData(obj,assay="RNA",normalization.method="LogNormalize",scale.factor=1e4,verbose=FALSE)
  }
  obj
}
attach_samples <- function(obj) {
  md <- obj[[]]
  if(!cfg$sample_column %in% names(md)) stop("Set cfg$sample_column to the actual sample ID column")
  sample <- as.character(md[[cfg$sample_column]])
  check_ids(sample,"cell sample")
  meta <- read_table(cfg$sc_meta,c("sample","donor","group"))
  check_ids(meta$sample,"sample",unique=TRUE)
  check_ids(meta$donor,"donor");check_ids(meta$group,"group")
  ix <- match(sample,meta$sample)
  if(anyNA(ix)) stop("Unmatched sample IDs: ",paste(head(unique(sample[is.na(ix)])),collapse=", "))
  obj$sample <- sample
  obj$donor <- meta$donor[ix]
  obj$group <- meta$group[ix]
  if(any(!obj$group %in% cfg$sc_groups)) stop("Unknown clinical group")
  obj
}
cluster_rna <- function(obj,resolution,integration="none",requested_pcs=cfg$sc_pcs) {
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj,verbose=FALSE)
  obj <- FindVariableFeatures(obj,nfeatures=min(cfg$sc_nfeatures,nrow(obj)),verbose=FALSE)
  hv <- VariableFeatures(obj)
  npcs <- min(as.integer(requested_pcs),length(hv)-1L,ncol(obj)-1L)
  if(npcs<2L || ncol(obj)<5L) stop("Too few variable genes or cells for clustering")
  if(npcs != requested_pcs) warning("PCA dimensions reduced for input size: ",npcs)
  obj <- ScaleData(obj,features=hv,verbose=FALSE)
  obj <- RunPCA(obj,npcs=npcs,features=hv,seed.use=cfg$seed,verbose=FALSE)
  reduction <- "pca"
  if(integration=="harmony") {
    need("harmony")
    if(!cfg$integration_column %in% names(obj[[]])) stop("Missing integration_column")
    batch <- obj[[]][[cfg$integration_column]]
    check_ids(batch,"batch")
    if(length(unique(batch))<2L) stop("Harmony requires multiple batches")
    obj <- harmony::RunHarmony(obj,group.by.vars=cfg$integration_column,reduction.use="pca",
                              reduction.save="harmony",verbose=FALSE)
    reduction <- "harmony"
  } else if(integration!="none") stop("Supported integration: none, harmony")
  dims <- seq_len(min(npcs,ncol(Embeddings(obj,reduction))))
  obj <- FindNeighbors(obj,reduction=reduction,dims=dims,k.param=min(20L,ncol(obj)-1L),verbose=FALSE)
  obj <- FindClusters(obj,resolution=resolution,random.seed=cfg$seed,verbose=FALSE)
  obj <- RunUMAP(obj,reduction=reduction,dims=dims,n.neighbors=min(30L,ncol(obj)-1L),seed.use=cfg$seed,verbose=FALSE)
  obj@misc$analysis_reduction <- reduction
  obj@misc$analysis_dims <- dims
  obj
}
annotate_clusters <- function(obj,path,template_path,annotation_col,output_col) {
  clusters <- as.character(Idents(obj))
  if(!file.exists(path)) {
    a <- data.frame(cluster=sort(unique(clusters)),annotation="",stringsAsFactors=FALSE)
    names(a)[2] <- annotation_col
    write.csv(a,template_path,row.names=FALSE)
    stop("Annotation required; use ",template_path," then save to ",path,
         ". Set the corresponding mode to clustered to reuse identical clusters.")
  }
  a <- read_table(path,c("cluster",annotation_col))
  check_ids(a$cluster,"cluster labels",unique=TRUE)
  check_ids(a[[annotation_col]],annotation_col)
  ix <- match(clusters,a$cluster)
  if(anyNA(ix)||!setequal(clusters,a$cluster)) stop("Annotation does not match this clustering")
  obj[[output_col]] <- as.character(a[[annotation_col]][ix])
  Idents(obj) <- output_col
  obj
}
use_annotation <- function(obj,source_col,output_col) {
  if(!source_col %in% names(obj[[]])) stop("Annotation column missing: ",source_col)
  a <- as.character(obj[[]][[source_col]])
  check_ids(a,source_col);obj[[output_col]] <- a;Idents(obj) <- output_col
  if(!"umap" %in% Reductions(obj)) stop("Annotated object missing original UMAP")
  obj
}
score_program <- function(s,genes,nm,out) {
  g <- intersect(unique(genes),rownames(s))
  write.csv(data.frame(gene=unique(genes),detected=unique(genes)%in%g),file.path(out,paste0(safe_filename(nm),"_gene_coverage.csv")),row.names=FALSE)
  if(length(g)<2L) stop("Too few genes detected for ",nm)
  # The parameters are explicit so the author can match the original gene-set calculation.
  s <- AddModuleScore(s,features=list(g),assay="RNA",name="TMP_PROGRAM",nbin=cfg$score_nbin,
                      ctrl=cfg$score_ctrl,seed=cfg$seed)
  s[[nm]] <- s$TMP_PROGRAM1;s$TMP_PROGRAM1 <- NULL
  s
}
