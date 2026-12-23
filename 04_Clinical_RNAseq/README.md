# Clinical wound RNA-seq

## Scripts

- [04_clinical_bulk.R](04_clinical_bulk.R)
- [04a_fastq_to_counts.sh](04a_fastq_to_counts.sh)
- [04b_featurecounts_to_matrix.py](04b_featurecounts_to_matrix.py)

## Inputs
Real raw counts and sample metadata. Optional FASTQ processing or actual featureCounts output with verified sample and gene mapping.

## Execution

From repository root:

```bash
Rscript 04_Clinical_RNAseq/04_clinical_bulk.R
```

## Output
results/04_clinical_bulk: DESeq2 results, PCA, GO/KEGG and GSEA, serialized models.

## Interpretation and verification
Do not run DESeq2 on log-transformed/normalized values. Review the original design and annotation; supply real reference files for optional alignment.

See the [root README](../README.md), [input contracts](../data/README.md) and
[central configuration](../config.R) for details.
