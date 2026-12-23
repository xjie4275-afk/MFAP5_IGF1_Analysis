# MFAP5_IGF1_Analysis
# MFAP4/MFAP5–TWIST1–IGF1 analysis in diabetic wound repair

Computational workflow for the study of a fibroblast-associated MFAP4/MFAP5
program and IGF1-mediated epithelial regeneration in diabetic wounds.

**Status:** author-review reconstruction, not a released or independently verified
reproduction. The longitudinal R script adapts an earlier supplied analysis;
other modules have been reconstructed from the manuscript, STAR Methods draft,
resource table and analysis descriptions. Confirm undocumented settings against
the original scripts and laboratory records before depositing this repository.
No fabricated manuscript measurements or patient-level data are included.

## Repository structure

| Directory | Analysis | Language / major packages |
|---|---|---|
| [01_Bulk_RNAseq_Integration](01_Bulk_RNAseq_Integration/) | Cross-cohort integration; PCA, ComBat, limma | R, sva, limma |
| [02_WGCNA_Machine_Learning](02_WGCNA_Machine_Learning/) | WGCNA, candidate intersection, PPI, LASSO, random forest, SVM, ROC | R, WGCNA, glmnet, randomForest, e1071, pROC |
| [03_Longitudinal_Analysis](03_Longitudinal_Analysis/) | MFAP4/5 trajectories, patient-specific LMM, sensitivity windows | R, lme4, emmeans |
| [04_Clinical_RNAseq](04_Clinical_RNAseq/) | Read processing, gene counts, DESeq2, PCA, GO/KEGG, GSEA | Bash, Python, R |
| [05_Single_Cell_Analysis](05_Single_Cell_Analysis/) | Raw 10x import, QC, normalization, feature selection, PCA/UMAP, annotation, composition | R, Seurat |
| [06_Pseudobulk_Functional_Scores](06_Pseudobulk_Functional_Scores/) | Donor-level differential expression, activation/cycle programs, MFAP–IGF1 correlation | R, DESeq2, Seurat |
| [07_Fibroblast_Milo](07_Fibroblast_Milo/) | Fibroblast reclustering, c01 marker ranking, neighborhood differential abundance | R, MiloR |
| [08_CellChat](08_CellChat/) | Group and donor networks, fibroblast/c01-to-basal IGF communication | R, CellChat |
| [09_pySCENIC](09_pySCENIC/) | Sparse export, GRNBoost2, motif pruning, AUCell, RSS, TWIST1 activity | Python, Bash, R |
| [10_CellOracle](10_CellOracle/) | Model-based TF perturbation and original perturbation result enrichment | Python, R |
| [11_Experimental_Statistics](11_Experimental_Statistics/) | Biological-replicate statistics and serial wound closure conversion | Python, R |
| [figures](figures/) | Replot selected panels from analysis source tables | R, ggplot2 |

Each main script contains the actual computation, named input/output paths,
parameter definitions and figure-generating statements. Shared validation
and Seurat helpers are in `R/`. The original longitudinal code is retained in
`archive/`. See [figure_script_mapping.tsv](figure_script_mapping.tsv) for
the figure-to-file mapping (verify exact panel labels against the final manuscript).
See [RUN_GUIDE_CN.md](RUN_GUIDE_CN.md) for detailed Chinese instructions.

## 1. Software and setup

The manuscript draft specifies R 4.3.2 and Seurat 5.1.0. Restore the actual original
R and Python environments where available. The included installation script and
conda YAML files are starting points, not a verified historical lockfile.

From the repository root:

```bash
Rscript environment/install_R_packages.R
# Explicitly install missing dependencies only if needed:
# Rscript environment/install_R_packages.R --install --cellchat
python -m pip install numpy pandas scipy
Rscript tests/parse_all.R
Rscript tests/smoke_test.R
Rscript tests/smoke_bulk.R
python -m unittest discover -s tests -v
```

The test fixtures are isolated synthetic data, not manuscript data. See
[TEST_REPORT.md](TEST_REPORT.md) for actual validation status.

## 2. Data availability and inputs

Public sources identified in the manuscript include:
- [GSE143735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143735) and
  [GSE199939](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199939): bulk discovery cohort candidates.
- [Longitudinal DFU data](https://doi.org/10.5061/dryad.2v6wwpzzc): serial wound expression and patient metadata.
- [GSE165816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165816): scRNA-seq.
- Clinical RNA counts and quantitative experimental measurements: use the study's actual authorized data.

See [data/README.md](data/README.md) for the column-level input contracts.
`.example` files demonstrate formats; they are never silently substituted for
study data. Resolve gene identifiers and original sample labels before running.
GSE143735 and GSE199939 differ in clinical phenotypes and tissue source; do not
assign group based solely on dataset, or reinterpret eventual healing as disease
status. A non-full-rank batch/group contrast is rejected. Tissue and sampling
differences may remain confounding even after ComBat.

Copy `config.local.example.R` to `config.local.R` and set confirmed settings.
This file overrides defaults in `config.R` and is excluded from version control.
Unverified defaults are marked in the configuration.

## 3. Run the workflow

Run commands in order, from the repository root. Each R module also runs independently
with `Rscript <module/path.R>`. Missing inputs or parameters should be resolved
rather than replaced by artificial data.

```bash
Rscript run_pipeline.R --steps=01,02,02b --check
Rscript run_pipeline.R --steps=01,02,02b
Rscript run_pipeline.R --steps=03,04
# Optional: if raw 10x directories are available but no raw RDS exists
Rscript 05_Single_Cell_Analysis/05a_import_10x.R
Rscript run_pipeline.R --steps=05,06,07,08 --check
Rscript run_pipeline.R --steps=05,06,07,08
Rscript run_pipeline.R --steps=12
```

When using existing annotated Seurat objects, set `sc_mode` and `fib_mode`
to `"annotated"` and configure the true annotation columns, barcode-compatible
objects and reduction. This preserves the actual clustering and UMAP coordinates.
Raw mode stops for human-confirmed cell labels when required; after annotating,
continue with clustered mode.

**pySCENIC** (activate the dedicated environment; supply actual human motif/ranking databases):

```bash
Rscript 09_pySCENIC/09a_export_fibroblast.R
python 09_pySCENIC/09b_make_loom_h5ad.py --validate-only
python 09_pySCENIC/09b_make_loom_h5ad.py
TF_LIST=/path/tf_list.txt MOTIF_ANNOTATIONS=/path/motifs.tsv THREADS=12 \
  bash 09_pySCENIC/09c_pyscenic.sh /path/db1.feather /path/db2.feather
python 09_pySCENIC/09d_export_auc.py
Rscript 09_pySCENIC/10_SCENIC_analysis.R
```

**CellOracle** (separate environment; use the real base GRN and gene list):

```bash
python 10_CellOracle/11_CellOracle.py --base-grn /path/base_GRN.csv \
  --genes /path/selected_genes.txt --target TWIST1 --mode KO
```

The model only simulates perturbations of modeled upstream regulators. The
MFAP4/MFAP5 perturbation workflow must be confirmed from the actual original
engine. Unsupported targets are rejected. Predicted shifts are not significance
tests. Original perturbation statistics can be imported by module 11b.

## 4. Outputs and figures

All module outputs are written under `results/` by default, including full
result tables, source data, individual PDF plots, serialized analysis objects
and session information. The pipeline logs per-step return status. Preserve
actual source tables rather than entering published numbers as plot inputs.

```bash
Rscript figures/plot_core_panels.R
```

This replots selected Figures 1, 4 and 6 panels from source CSVs after the
corresponding module is run. Histology, microscopy, Western blot and other
experimental images require the original measurements and image files; the
quantitative statistics module analyzes those measurements, not invented images.

## 5. Reproducibility and interpretation

- Retain donor-level identifiers for donor-based inference; cells, fields of view
  and technical replicates are not independent donors/animals.
- Verify WGCNA gene filtering, turquoise module assignment and all actual
  topology/rank cutoffs. No candidate count or published AUC is hard-coded.
- Discovery-cohort ROC is not an independent validation.
- Preserve exact marker labels, gene sets, sequencing reference and database versions.
- Document SVM ranking method, MFAP index formula, and original perturbation model.
- Check each plot and statistical contrast against the final manuscript and
  retain original software version logs.
- GitHub Actions configuration is supplied for source checks; it has not been
  executed on GitHub. The study data and private results are ignored by Git.

## Citation and license

Add the final bibliographic citation and archived release DOI after the study
and repository are publicly available. See [LICENSE_NOTICE.md](LICENSE_NOTICE.md).
