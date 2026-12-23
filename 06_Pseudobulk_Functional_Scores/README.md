# Pseudobulk differential expression and program scoring

## Scripts

- [06_pseudobulk_scores.R](06_pseudobulk_scores.R)

## Inputs
Annotated Seurat object with raw RNA counts; actual program membership; confirmed MFAP index formula.

## Execution

From repository root:

```bash
Rscript 06_Pseudobulk_Functional_Scores/06_pseudobulk_scores.R
```

## Output
results/06_pseudobulk: per-donor DESeq2, basal/fibroblast scores, MFAP/IGF1 table and plot.

## Interpretation and verification
Each donor contributes one pseudobulk expression column per population; do not use cells as replicates.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
