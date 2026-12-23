# MFAP4/MFAP5–TWIST1–IGF1: manuscript analysis template

**Purpose / 用途**：根据糖尿病创面 MFAP4/MFAP5–TWIST1–IGF1 项目的稿件分析内容建立可编辑代码模板，便于作者核对实际分析记录后整理正式 Code availability 归档。

**重要区别**：本项目含两份检索到的既有纵向分析脚本（主版本经轻度路径和参数整理；早期版本归档），其余脚本根据已知分析方法重建，不应被称为该研究的原始运行代码。没有纳入真实样本表达矩阵、测序数据、隐私信息或合成结果。模板未利用真实数据完整运行；输出数值、聚类标签、颜色与论文原图不保证一致。代码中 TEMPLATE 和 NA 表示必须按实际记录核对的设置。先完成核对、复跑并归档，再对外公开。

## 1. 文件结构 / Structure

- `config.R`：集中设置路径、分组、阈值、细胞标签、分析参数。
- 编号目录存放模块化 R、Python 和 Bash 分析脚本，R/* 为公用函数。
- `data/`：仅输入格式示例（多数仅有列名，不是实际数据）；详见 data/README.md。
- `environment/`：依赖安装辅助脚本、真实软件环境记录方式。
- `archive/`：早期已有纵向验证脚本，未用来重跑主流程。
- `figure_script_mapping.tsv`：图组与脚本对应关系，图号是定位提示，需对照最终稿件。
- `results/`：运行时自动建立。

## 2. 最先做的工作 / Checklist

1. 在项目根目录启动 R（Windows/RStudio 也可以），填写 config.R。
2. 用实际的样本 ID、分组和基因表达矩阵替换 data/ 中示例。不要把批次当作疾病分组；统计使用实际独立供者/动物/独立培养批次。
3. 确认两套公共 bulk 的表达量单位、纵向表达量单位，再设置 bulk_is_log2 和 longitudinal_is_log2。如果为 raw counts，需要使用原始方法标准化后才可输入公共 bulk 模块。
4. 核对 WGCNA 的输入基因过滤、网络类型、模块分配和 cytoHubba 四种算法/前 N 名；原稿模块为 MEturquoise。不要为了重现实验结论强行改模块颜色。
5. 核对机器学习特征选择及交叉验证方案。模板提供 LASSO、随机森林、线性 SVM 示例；并非确认的原始算法组合或评价方法。模板的 ROC 来自同一发现集，不能视为独立验证；需要验证性能时采用原始独立测试集或在训练折内执行特征选择及预处理。
6. 确认 GSE165816 实际样本 ID、独立供者、组别，是否批次校正、实际降维、聚类分辨率和 11 个主要细胞类型/12 个成纤维细胞亚群的真实标签。尤其不可自动把当前重聚类中的某个簇命名为 c01。注释不存在时程序会输出待填表并停止。
7. 将原始基因集（keratinocyte_activation、cell_cycle、reepithelialization、ECM_organization、matrix_remodeling、repair_integrity）补齐。示例只列少量代表基因，非正式基因集。核对 MFAP 指数的真实计算公式、评分方法及参与统计的数据单位。
8. 核对 CellChat 是否使用 population.size、具体 DB 版本、每样本最小细胞数及供者汇总方式。IGF 通讯推断并非实验测定的信号强度。
9. 核对 pySCENIC 实际使用的 TF 列表、hg38 motif 注释、cisTarget ranking databases、版本以及原始 RSS/调控子筛选公式。
10. CellOracle 脚本仅用于已进入 GRN 的上游调控因子的预测 KO/OE。MFAP4/5 为细胞外基质相关蛋白；不可默认将其当成转录因子。如果原始 MFAP4/5 KO 使用了不同算法，须替换为真实脚本。11b 仅可读入原分析实际产生的 score/padj，不由模拟变化量伪造显著性。
11. 对照每张图的源数据、图注、Methods 和原始统计记录；复跑后逐项确认模型、对比方向、P 值校正、重复单位及图号。模板缺省为独立样本比较，不适用于未经修改的配对/多因素设计。

## 3. 运行顺序 / Run order

每条命令从项目根目录运行。可直接在 RStudio 用 source("01_Bulk_RNAseq_Integration/01_bulk_integration.R") 等执行。数据或原始设置尚未核对时刻意停止或跳过相关步骤。

```bash
# Bulk discovery and longitudinal validation
Rscript 01_Bulk_RNAseq_Integration/01_bulk_integration.R
Rscript 02_WGCNA_Machine_Learning/02_WGCNA_candidates.R
Rscript 02_WGCNA_Machine_Learning/02b_machine_learning.R
Rscript 03_Longitudinal_Analysis/03_longitudinal.R

# Clinical bulk RNA-seq: starting from confirmed read counts
Rscript 04_Clinical_RNAseq/04_clinical_bulk.R

# Public single-cell data
Rscript 05_Single_Cell_Analysis/05_scRNA_preprocessing.R
# Fill major_cluster_annotation.csv and rerun if stopped.
Rscript 06_Pseudobulk_Functional_Scores/06_pseudobulk_scores.R
Rscript 07_Fibroblast_Milo/07_fibroblast_milo.R
# Fill fibroblast_cluster_annotation.csv and rerun if stopped.
Rscript 08_CellChat/08_CellChat.R

# Regulon reconstruction (Linux / conda recommended)
Rscript 09_pySCENIC/09a_export_fibroblast.R
python 09_pySCENIC/09b_make_loom_h5ad.py
# Replace the following paths with the actual original database files
TF_LIST=/path/to/tf_list.txt MOTIF_ANNOTATIONS=/path/to/motifs.tsv \
  THREADS=12 bash 09_pySCENIC/09c_pyscenic.sh /path/to/ranking1.feather /path/to/ranking2.feather
python 09_pySCENIC/09d_export_auc.py
Rscript 09_pySCENIC/10_SCENIC_analysis.R

# Optional: modeled regulatory perturbation (verify method/target/parameters)
python 10_CellOracle/11_CellOracle.py --base-grn /path/to/base_GRN.csv \
  --genes /path/to/selected_genes.txt --target TWIST1 --mode KO
# OE needs --mode OE --oe-value <actual value>; never guess an original dose.
# Actual original perturbation results with significance, if available:
Rscript 10_CellOracle/11b_perturbation_enrichment.R

# Experimental source-data statistics (not gel, image or segmentation software)
Rscript 11_Experimental_Statistics/12_experimental_statistics.R
```

若有真实 FASTQ 且原始流程确实为 FastQC/fastp/HISAT2/featureCounts，可运行 04a_fastq_to_counts.sh（参考索引、GENCODE 版本、建库方向、计数参数要确认）。若原分析由测序公司提供原始 counts，从 04 开始即可。

## 4. Environment and release

见 environment/README.md。对实际分析环境执行 sessionInfo()、renv::snapshot()（如采用 renv）、conda env export --from-history 和 pip freeze，保存精确版本、数据库发布日期、原始执行命令和随机种子。R 模块写出 sessionInfo.txt；建议保存各图的真实 source data 和生成代码。

公开前删除绝对私人路径、真实身份字段、访问凭证和不允许公开的数据。患者原始数据按伦理批准和授权访问规则共享。仓库建议包含 README.md、脚本、锁定环境、数据获取说明、图表索引；在真实仓库生成稳定版本或 DOI 后才写入论文 Code availability。不要把本模板压缩包直接当作已完成同行复现的正式原始代码。

## 5. Verification status

随包进行 Python 语法编译、Bash 语法检查和 R 源码括号/引号静态检查；未对真实数据运行，也未在 R 解释器中解析或执行（制作环境没有 R）。版本和软件接口兼容性仍需在实际环境确认。
