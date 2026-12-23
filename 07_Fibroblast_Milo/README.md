# Fibroblast subpopulations and differential abundance

## Scripts

- [07_fibroblast_milo.R](07_fibroblast_milo.R)

## Inputs
All-cell atlas, true fibroblast subcluster labels/reduction; optional original fibroblast RDS and signatures.

## Execution

From repository root:

```bash
Rscript 07_Fibroblast_Milo/07_fibroblast_milo.R
```

## Output
results/07_fibroblast: annotated fibroblast object, c01 marker ranking, neighborhood DA and spatial FDR.

## Interpretation and verification
Do not relabel clusters to force c01 or exactly 12 populations. Milo uses donor-level counts.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
