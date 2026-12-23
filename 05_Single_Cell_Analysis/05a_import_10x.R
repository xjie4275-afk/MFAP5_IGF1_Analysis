# -----------------------------------------------------------------------------
# 05a | Build a raw Seurat object from verified per-sample 10x directories.
# INPUT: CSV columns sample, donor, group, directory
# OUTPUT: cfg$sc_input_rds (raw RNA counts; no filtering or annotation)
# Run: Rscript 05_Single_Cell_Analysis/05a_import_10x.R
# -----------------------------------------------------------------------------
source("config.R")
need(c("Seurat", "Matrix"))
library(Seurat)

# 1. Read sample records (one row per library, not one row per cell).
meta <- read_table(cfg$sc_10x_manifest, c("sample", "donor", "group", "directory"))
for (nm in c("sample", "donor", "group", "directory")) {
  check_ids(meta[[nm]], nm, unique = nm == "sample")
}
if (!all(meta$group %in% cfg$sc_groups)) stop("Unknown group in 10x manifest.")
if (any(!dir.exists(meta$directory))) stop("Missing 10x matrix directory.")

# 2. Read the sparse gene-expression matrix for each sample.
# Keep counts as raw integers. Do not use the log-normalized/integrated assay.
objects <- lapply(seq_len(nrow(meta)), function(i) {
  x <- Read10X(data.dir = meta$directory[i], gene.column = 2, unique.features = TRUE)
  if (is.list(x)) {
    if (!"Gene Expression" %in% names(x)) stop("10x Gene Expression modality absent.")
    x <- x[["Gene Expression"]]
  }
  valid_counts(x)
  if (!ncol(x) || !nrow(x)) stop("Empty count matrix.")
  obj <- CreateSeuratObject(counts = x, project = meta$sample[i],
                            min.cells = 0, min.features = 0)
  obj <- RenameCells(obj, add.cell.id = meta$sample[i])
  obj$sample <- meta$sample[i]
  obj$donor <- meta$donor[i]
  obj$group <- meta$group[i]
  obj
})

# 3. Merge without normalized data. Join RNA assay layers for downstream access.
obj <- if (length(objects) == 1L) objects[[1]] else
  merge(objects[[1]], y = objects[-1], merge.data = FALSE)
if (inherits(obj[["RNA"]], "Assay5")) obj <- JoinLayers(obj, assay = "RNA")
if (anyDuplicated(colnames(obj))) stop("Cell barcodes are not globally unique.")
dir.create(dirname(cfg$sc_input_rds), recursive = TRUE, showWarnings = FALSE)
if (file.exists(cfg$sc_input_rds)) stop("Raw object already exists; choose a new output path.")
saveRDS(obj, cfg$sc_input_rds)
out <- module_dir("05_scRNA")
write.csv(as.data.frame(table(sample = obj$sample)), file.path(out, "10x_cell_counts.csv"),
          row.names = FALSE)
record_session(out)
message("Raw Seurat object saved: ", cfg$sc_input_rds)
