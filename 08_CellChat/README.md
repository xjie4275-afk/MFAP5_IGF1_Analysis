# Cell–cell communication

## Scripts

- [08_CellChat.R](08_CellChat.R)

## Inputs
All-cell and fibroblast annotated Seurat objects; optionally basal donor reepithelialization scores.

## Execution

From repository root:

```bash
Rscript 08_CellChat/08_CellChat.R
```

## Output
results/08_CellChat: ligand–receptor tables, group/donor models, fibroblast/c01-to-basal pathway scores and donor correlation.

## Interpretation and verification
Database labels are audited, failed donors are logged, missing cell types remain NA. Inferred communication is not proof of molecular activation.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
