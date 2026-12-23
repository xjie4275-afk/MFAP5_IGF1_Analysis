# Copy this to config.local.R; keep a record of all actual original settings.
# All paths are relative to project root, or use E:/path/file.rds.
# Confirm the normalized expression units before uncommenting:
# cfg$bulk_is_log2 <- c(GSE143735=TRUE, GSE199939=TRUE)
# cfg$longitudinal_is_log2 <- FALSE
# cfg$ppi_top_n <- 20L  # EXAMPLE ONLY, use actual cytoHubba cutoff
# cfg$mfap_index_method <- "mean_z" # EXAMPLE ONLY, use actual definition

# Recommended if you already have annotated Seurat objects:
# cfg$sc_mode <- "annotated"
# cfg$sc_annotated_rds <- "E:/your_project/allcells.rds"
# cfg$sample_column <- "orig.ident"
# cfg$sc_annotation_column <- "celltype"
# cfg$fib_mode <- "annotated"
# cfg$fib_annotated_rds <- "E:/your_project/fibroblasts.rds"
# cfg$fib_annotation_column <- "fib_cluster"
# cfg$fib_reduction <- "harmony" # only if the object contains this exact reduction

# For raw data processing with previously verified Harmony:
# cfg$sc_integration <- "harmony"
# cfg$fib_integration <- "harmony"
# cfg$integration_column <- "sample"

# Optional offline KEGG GMT (Entrez ID gene sets):
# cfg$kegg_gmt <- "data/gene_sets/KEGG_original_entrez.gmt"
# cfg$run_kegg <- FALSE # only to run a partial pipeline offline; will omit KEGG

# Optional raw 10x import and PPI/ML source data:
# cfg$sc_10x_manifest <- "data/single_cell/10x_manifest.csv"
# cfg$ppi_edges_file <- "data/bulk/STRING_edges.csv"
# cfg$ml_top_n <- 20L # EXAMPLE: replace with ACTUAL verified cutoff
# cfg$ml_lasso_lambda <- "lambda.1se" # if documented in your original scripts
