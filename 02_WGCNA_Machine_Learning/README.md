# Co-expression and feature prioritization

## Scripts

- [02_WGCNA_candidates.R](02_WGCNA_candidates.R)
- [02b_machine_learning.R](02b_machine_learning.R)

## Inputs
Integrated bulk RDS; actual STRING network and four cytoHubba rankings if available.

## Execution

From repository root:

```bash
Rscript run_pipeline.R --steps=02,02b
```

## Output
results/02_WGCNA and results/02b_ML: soft-power diagnostics, module membership, candidate/hub sets, algorithm rankings, ROC and correlation plots.

## Interpretation and verification
Power 14 and MEturquoise are documented; network/filtering, top-N and SVM rank method require verification. Discovery AUC only.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
