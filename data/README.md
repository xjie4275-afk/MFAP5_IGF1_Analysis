# Data input specification

示例文件以 .example 标记，多数只含表头，需要按实际数据填写并另存为 config.R 指定的路径。不要用空示例文件运行。

| Input | Format / required contents |
|---|---|
| bulk/GSE143735_expression.csv, GSE199939_expression.csv | 第一列 gene（唯一人类 gene symbol），余列样本 ID（已标准化表达量；是否已 log2 在配置说明）。若样本实际在其他数据集，修改 config.R。 |
| bulk/sample_metadata.csv | sample,dataset,group（建议另保留 source_group,tissue）；样本 ID 全局唯一，dataset 使用 config.R 中名称，group 默认 CON/DFU，按实际标注更新。 |
| bulk/cytohubba_rankings.csv | algorithm,gene,rank；导出真实 Cytoscape/cytoHubba 四种算法的排名；原始 STRING 网络文件、参数另行归档。 |
| longitudinal/expression.csv | GeneID（唯一基因 ID）、患者样本表达列。 |
| longitudinal/Patients.xlsx | sample,week,patient,healed；healed 为 yes/no；week 为周数；patients 示例 CSV 填好后保存为 xlsx。 |
| longitudinal/counts.csv | 可选，真实原始计数用于原有脚本的记录/检查，请核对原文件输入。 |
| clinical/counts.csv | 第一列 gene，其余为每个样本非负整数 raw counts；如 featureCounts 输出为 Ensembl IDs，按原 GTF 映射唯一 symbol 后输出。 |
| clinical/sample_metadata.csv | sample,group；默认 Control/Diabetic，应与真实分组相同；如果存在配对、批次等需修改 DESeq2 design。 |
| clinical/figure2I_genes.txt | 原热图真实基因名单，每行一个 symbol。 |
| clinical/samples.tsv | sample、R1、R2（tab 分隔），FASTQ 分析可选；优先绝对路径。 |
| single_cell/raw_seurat.rds | 含人类 RNA assay 及原始 UMI counts 的真实 Seurat v5 对象；对象 metadata 必须含 sample。既有 QC/整合对象请根据原始流程调整 05，不能重复过滤或错误覆盖降维。 |
| single_cell/sample_metadata.csv | sample,donor,group；sample 为测序样本，donor 为独立供者，默认 Control/Diabetic/DFU_H/DFU_nH 仅是命名约定。 |
| single_cell/major_cluster_annotation.csv | cluster,celltype；填真实注释；如不提供会自动导出待填写表。 |
| single_cell/fibroblast_cluster_annotation.csv | cluster,fib_cluster；填真实 c01–其他亚群标签。 |
| single_cell/major_markers.txt, fibroblast_markers.txt | 真实 marker 列表，每行 1 个 gene symbol，按原图顺序。 |
| gene_sets/programs.tsv | program、gene（tab 分隔），每行一个 program-gene 对；示例仅代表性基因，并非原完整 signature。 |
| scenic/regulon_auc.csv | 第一列 cell（与 Seurat barcode 一致），其后为 regulon 名称及 AUC 数值；由 09d 输出或原始 AUC 表转换。 |
| scenic/tf_list.txt | 实际人类 TF 名单（每行 1 个基因），与 cisTarget 数据库及 motif 注释匹配。 |
| experiments/quantification.csv | panel,endpoint,replicate,group,time,value,analysis；每行一个独立生物学重复/时间点值，而非每个图像视野/细胞。time 对横截面比较可以为空。 |
| perturbation/actual_KO_results.csv | gene,target,score,padj；仅使用原分析真实效应或 Z 值和原多重校正 P 值；不要用 CellOracle 模拟变化量计算假 P 值。 |

### 实验统计 analysis 支持值

welch（两独立组 Welch t 检验）；anova（一元 ANOVA + Tukey）；kruskal（Kruskal-Wallis + Dunn BH）；lmm（组别×时间 + 重复单位随机截距）；rm_anova（组间处理、组内时间的完整重复测量）。默认多重比较校正为模板示例，图注和研究实际设置优先。paired、两因素独立组、嵌套重复等需自行改成真实模型。统计前将技术重复及多个视野汇总到适当独立重复单位。根据实验，终点可为创面闭合率、组织厚度、胶原面积、细胞增殖、ELISA、收缩率等。

The experimental analysis also supports student, wilcoxon, paired_t, paired_wilcoxon, two_way (group × time/second factor, independent replicate). Paired units must have one measurement per treatment level. Complex nested/repeated designs need the actual statistical model. FeatureCounts: gene_mapping.csv columns gene_id,gene_symbol; featurecounts_samples.csv columns fc_column,sample. Use true original mapping; missing mappings and duplicate symbols are rejected by default.


### Additional input contracts (v3)

- `single_cell/10x_manifest.csv`: sample, donor, group, directory. The directory contains per-sample 10x matrix.mtx(.gz), features.tsv(.gz), barcodes.tsv(.gz). The resulting raw RDS must also have the matching sample metadata table.
- `bulk/STRING_edges.csv`: source, target, score. Import the actual network exported from STRING; no interactions are generated.
- `experiments/wound_area.csv`: replicate,group,time,area. `12a_prepare_wound_closure.py` computes closure relative to the same replicate's positive baseline area. If multiple wounds are nested within an animal, use the original nested design rather than labeling wounds as independent animals.
- For cohort integration, retain the original phenotype and tissue/site fields; GSE143735 and GSE199939 must not be grouped solely by dataset or healing status.
- All TEST_* names and measurement values in example CSV files are fictional, used only to demonstrate file formats.
