# MFAP5–IGF1 manuscript analysis template.
# Run from repository root. Edit paths and parameters against the actual analysis.
# Values marked TEMPLATE are proposed defaults, not verified original settings.
root <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
cfg <- list(
  run_enrichment = TRUE,
  run_kegg = TRUE, # online REST unless local GMT is provided
  kegg_gmt = "", # optional local GMT with matching human Entrez IDs
  seed = 2026L, # TEMPLATE: replace with recorded seed
  out_dir = file.path(root, "results"),
  data_dir = file.path(root, "data"),
  target_genes = c("MFAP4", "MFAP5"),
  bulk_files = c(GSE143735="data/bulk/GSE143735_expression.csv",
                 GSE199939="data/bulk/GSE199939_expression.csv"),
  bulk_meta = "data/bulk/sample_metadata.csv",
  # Must explicitly confirm normalized expression scale for each source.
  bulk_is_log2 = c(GSE143735=NA, GSE199939=NA),
  bulk_groups = c("CON", "DFU"),
  fdr = 0.05, logfc = 1, # TEMPLATE: confirm exact DEG cutoffs
  wgcna_power = 14, wgcna_module = "turquoise",
  wgcna_network = "signed", wgcna_min_module = 30,
  wgcna_merge_cut = 0.25, wgcna_max_genes = 5000L, # TEMPLATE
  wgcna_min_var = 0, # TEMPLATE; exact filtering depends on original script
  ppi_rank_file = "data/bulk/cytohubba_rankings.csv",
  ppi_edges_file = "data/bulk/STRING_edges.csv",
  ml_top_n = NA_integer_, # actual RF and SVM top-N for combined candidate intersection
  ml_lasso_lambda = "lambda.min", # TEMPLATE: use recorded lambda rule
  ppi_top_n = NA_integer_, # confirm number of ranked genes per algorithm
  longitudinal_dir = "data/longitudinal",
  longitudinal_is_log2 = NA, # Confirm units of expression.csv
  longitudinal_main_week = 12L, longitudinal_windows = c(5L,8L,12L,21L),
  clinical_counts = "data/clinical/counts.csv",
  clinical_meta = "data/clinical/sample_metadata.csv",
  clinical_groups = c("Control", "Diabetic"),
  clinical_min_count = 10, clinical_min_samples = 3, # TEMPLATE
  sc_10x_manifest = "data/single_cell/10x_manifest.csv",
  sc_mode = "raw", # raw, clustered, annotated
  sample_column = "sample", # change to orig.ident if that is your true sample ID
  sc_annotated_rds = "data/single_cell/allcells_annotated.rds",
  sc_clustered_rds = "results/05_scRNA/clustered_unannotated.rds",
  sc_annotation_column = "celltype",
  fib_mode = "raw", # raw, clustered, annotated
  fib_annotated_rds = "data/single_cell/fibroblast_annotated.rds",
  fib_clustered_rds = "results/07_fibroblast/fibroblast_unannotated.rds",
  fib_annotation_column = "fib_cluster",
  sc_integration = "none", fib_integration = "none", # none or harmony
  integration_column = "sample",
  sc_input_rds = "data/single_cell/raw_seurat.rds",
  sc_meta = "data/single_cell/sample_metadata.csv",
  sc_cell_annotations = "data/single_cell/major_cluster_annotation.csv",
  fib_cluster_annotations = "data/single_cell/fibroblast_cluster_annotation.csv",
  sc_groups = c("Control", "Diabetic", "DFU_H", "DFU_nH"),
  healing_groups = c("DFU_nH", "DFU_H"),
  sc_min_features = 200L, sc_min_counts = 1000L, sc_max_counts = 80000L,
  sc_min_complexity = 0.7, sc_max_mt = 10,
  sc_nfeatures=2000L, sc_pcs=30L, sc_resolution=0.5, fib_resolution=0.5, # confirm resolutions
  sc_mt_pattern = "^MT-", 
  # If the original analysis used batch integration/Harmony, insert it before neighbors
  # and replace this reduction with the exact one used.
  sc_reduction = "pca", fib_reduction = "pca",
  fibroblast_label = "Fibroblasts", basal_label = "Basal keratinocytes", c01_label = "c01",
  pb_min_gene_counts = 10L,
  score_nbin = 24L, score_ctrl = 100L, # confirm actual AddModuleScore settings
  deseq_size_factors = "poscounts", # confirm original: ratio or poscounts
  pb_min_cells = 10L, # TEMPLATE; confirm actual per-donor cell threshold
  milo_k = 30L, milo_d = 30L, milo_prop = 0.1,
  cellchat_min_cells = 10L, cellchat_population_size = FALSE, # confirm original population weighting
  score_genes_file = "data/gene_sets/programs.tsv",
  # MFAP index formula requires confirmation; mean z-score is only a suggested example.
  mfap_index_method = NA_character_, # "mean_z" or "mean_log"
  scenic_output = "data/scenic/regulon_auc.csv",
  scenic_rss_file = "data/scenic/regulon_rss.csv",
  tf_list = "data/scenic/tf_list.txt",
  stats_data = "data/experiments/quantification.csv"
)
local_cfg <- Sys.getenv("MFAP_CONFIG", unset="config.local.R")
if (file.exists(local_cfg)) source(local_cfg, local=TRUE)
stopifnot(length(cfg$bulk_groups)==2L, length(cfg$clinical_groups)==2L, length(cfg$healing_groups)==2L)
dir.create(cfg$out_dir, recursive=TRUE, showWarnings=FALSE)
set.seed(cfg$seed)
source("R/helpers.R")
