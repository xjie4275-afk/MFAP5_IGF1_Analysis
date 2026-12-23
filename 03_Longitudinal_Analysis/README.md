# Longitudinal DFU transcriptomics

## Scripts

- [03_longitudinal.R](03_longitudinal.R)

## Inputs
expression.csv, Patients.xlsx, confirmed expression scale.

## Execution

From repository root:

```bash
Rscript 03_Longitudinal_Analysis/03_longitudinal.R
```

## Output
results/03_longitudinal: individual trajectories, LMM, marginal slopes and alternate windows.

## Interpretation and verification
Earlier supplied analysis adapted for this repository. Keep patient as repeated-measure unit.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
