# Environment / Software provenance

用户工作环境曾使用 R 4.3.2、Seurat 5.1.0、SeuratObject 5.0.2、Matrix 1.6.4。请以本研究原始 sessionInfo 为准，避免把其他项目或模板依赖版本误写为已使用版本。

R packages: Seurat, Matrix, sva, limma, WGCNA, glmnet, randomForest, e1071, pROC, VennDiagram (optional), ggplot2, dplyr, tidyr, tibble, readxl, lme4, lmerTest, emmeans, DESeq2, SummarizedExperiment, clusterProfiler, org.Hs.eg.db, enrichplot, pheatmap, SingleCellExperiment, miloR, CellChat, ComplexHeatmap, FSA, afex. Check the exact requireNamespace calls in each script.

Python: pySCENIC, loompy, anndata, pandas, numpy, scipy, CellOracle, scanpy, matplotlib; use separate conda environments if dependencies conflict. Do not assume latest versions are compatible. Install against original environment records.

Optional FASTQ tools: FastQC, fastp, HISAT2, samtools, Subread featureCounts. Save real reference genome release, gene annotation and parameters. Cytoscape, STRING and cytoHubba sessions/network/rankings should be archived separately.

Example provenance commands (run in actual environments):
```bash
Rscript -e 'writeLines(capture.output(sessionInfo()), "R-sessionInfo.txt")'
conda env export --from-history > environment-from-history.yml
conda list --explicit > exact-conda-packages.txt
python -m pip freeze > requirements-actual.txt
```

If using renv, snapshot the actual working R library only after confirming scripts work. No fabricated exact lock file is provided.

V2 adds illustrative separate conda YAMLs for pySCENIC and CellOracle, a package preflight and explicit install command. Neither YAML was solved/tested here; restore the actual original software versions whenever possible.
