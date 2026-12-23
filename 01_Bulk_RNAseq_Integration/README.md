# Bulk RNA-seq integration

## Scripts

- [01_bulk_integration.R](01_bulk_integration.R)

## Inputs
Normalized gene-by-sample expression per cohort; verified sample_metadata.csv; confirmed expression units.

## Execution

From repository root:

```bash
Rscript 01_Bulk_RNAseq_Integration/01_bulk_integration.R
```

## Output
results/01_bulk: corrected matrix, aligned metadata, PCA plots, full limma DEG table and dataset-covariate sensitivity analysis.

## Interpretation and verification
Check dataset × disease and tissue/site confounding; ComBat does not resolve complete confounding.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
