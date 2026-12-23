# Whole-cell scRNA-seq atlas

## Scripts

- [05_scRNA_preprocessing.R](05_scRNA_preprocessing.R)
- [05a_import_10x.R](05a_import_10x.R)

## Inputs
Original annotated Seurat RDS or raw RDS, sample_metadata.csv, verified cluster labels. Optional import 05a from 10x manifest.

## Execution

From repository root:

```bash
Rscript run_pipeline.R --steps=05
```

## Output
results/05_scRNA: annotated Seurat RDS, QC diagnostics in raw mode, markers and proportions.

## Interpretation and verification
Use original annotated object to preserve labels and coordinates. In raw mode, the script stops for manual annotation if no map is supplied.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
