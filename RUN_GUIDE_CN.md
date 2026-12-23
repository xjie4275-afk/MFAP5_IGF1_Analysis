# MFAP4/MFAP5–TWIST1–IGF1: analysis workflow V3

本代码包根据糖尿病创面稿件和上一个代码模板整理。目的：在真实 R 4.3.2 / Seurat 5 环境下分步运行，记录输入和参数、输出每一步的源数据及日志，供后续正式代码共享。

**来源和验证范围**：已有的两份纵向分析代码保留在主脚本和 archive，其余是根据文章重建、改进的完整分析脚本，而非全部原始运行代码。Python 数据接口测试已执行；R 解释器、完整依赖及真实研究数据在制作环境中不可用，所以没有宣称完整复现。详见 TEST_REPORT.md。任何待确认的参数必须依照真实记录设置。

## 1. 快速开始（Windows + RStudio）

1. 解压，将 RStudio working directory 设为项目根目录。
2. 把 config.local.example.R 复制为 config.local.R，填写真实路径、分组、表达单位、注释列和实际参数。此文件会覆盖 config.R 中的缺省配置。
3. 先检查依赖，再运行测试；已有的历史 R 环境优先，不要贸然升级。
4. 按模块执行。缺少数据、原始参数、注释或者软件包会明确提示。不要用示例表当研究数据。

    setwd("E:/your_project/MFAP5_IGF1_Analysis_v3")
    source("config.R")
    source("05_Single_Cell_Analysis/05_scRNA_preprocessing.R")

命令行（从根目录执行）：

    Rscript environment/install_R_packages.R
    # 如果确实需要安装：
    # Rscript environment/install_R_packages.R --install --cellchat

    # 测试真实 R 软件环境，只用隔离的合成测试输入
    Rscript tests/smoke_test.R
    Rscript tests/smoke_bulk.R
    python -m unittest discover -s tests -v

    # 检查依赖和输入，再执行
    Rscript run_pipeline.R --steps=01,02,02b --check
    Rscript run_pipeline.R --steps=01,02,02b
    Rscript run_pipeline.R --steps=03,04
    Rscript run_pipeline.R --steps=05,06,07,08 --check
    Rscript run_pipeline.R --steps=05,06,07,08
    Rscript run_pipeline.R --steps=12

results/logs/run_status.csv 和每步 log 保留退出状态及错误。--check 会执行 R parse() 检查及外部输入/依赖预检；实际脚本再验证自身数据。不代表真实数据已运行成功。

## 2. 已有 Seurat 对象（推荐直接复用）

例如在 config.local.R 中填写：

    cfg$sc_mode <- "annotated"
    cfg$sc_annotated_rds <- "E:/project/allcells_annotated.rds"
    cfg$sample_column <- "orig.ident"
    cfg$sc_annotation_column <- "celltype"
    cfg$fib_mode <- "annotated"
    cfg$fib_annotated_rds <- "E:/project/fibroblasts_annotated.rds"
    cfg$fib_annotation_column <- "fib_cluster"
    cfg$fib_reduction <- "harmony"

最后一项只有真实对象中有 Harmony 降维时才设置。已有对象必须保留 RNA raw counts、原始 UMAP、实际 barcode 及有效样本标签；成纤维细胞对象的 barcodes 应与全部细胞对象匹配。实际细胞标签必须与 cfg$fibroblast_label、cfg$basal_label、cfg$c01_label 一致。该模式不重做 QC、降维和聚类，因此不会新生成原始 QC 图，已有 QC 代码仍应归档。

没有已有对象时使用 raw 模式，支持 PCA 或 Harmony（根据原记录选择）。第一次运行生成聚类对象和待填写注释表后暂停。核对 marker 并填写注释后，将模式改成 clustered，使用同一个已保存对象继续，不必重新聚类。禁止把某个未经核对的簇强行命名成 c01。

## 3. 其他分析运行顺序

运行 04a FASTQ 流程前需设置 SAMPLE_SHEET、HISAT2_INDEX、GENCODE_GTF、STRAND 等环境变量。若测序公司已提供基因原始 counts，从 04 开始即可。否则转换实际 featureCounts 文件：

    python 04_Clinical_RNAseq/04b_featurecounts_to_matrix.py --counts results/04a_fastq/featureCounts.tsv --mapping data/clinical/gene_mapping.csv --samples data/clinical/featurecounts_samples.csv --out data/clinical/counts.csv

其中 gene_mapping 和 sample mapping 必须由原始 GTF 和真实样本记录确定。默认拒绝缺失映射及重复符号。若 KEGG REST 不可访问，可以使用匹配实际研究版本的 Entrez-ID KEGG GMT；外部数据库调用失败将记录在 optional_analysis_errors.txt 中，不得认为已完成对应分析。

pySCENIC / CellOracle（Linux / HPC，两个独立 conda 环境）：

    Rscript 09_pySCENIC/09a_export_fibroblast.R
    python 09_pySCENIC/09b_make_loom_h5ad.py --validate-only
    python 09_pySCENIC/09b_make_loom_h5ad.py
    TF_LIST=/path/tf_list.txt MOTIF_ANNOTATIONS=/path/motifs.tsv THREADS=12 bash 09_pySCENIC/09c_pyscenic.sh /path/ranking1.feather /path/ranking2.feather
    python 09_pySCENIC/09d_export_auc.py
    Rscript 09_pySCENIC/10_SCENIC_analysis.R

    python 10_CellOracle/11_CellOracle.py --base-grn /path/base_GRN.csv --genes /path/selected_genes.txt --target TWIST1 --mode KO
    # OE 需要明确的实际 --oe-value；不能猜测原始过表达量。
    Rscript 10_CellOracle/11b_perturbation_enrichment.R

CellOracle 只有实际 GRN 建模的上游调控因子才可做此类预测模拟；MFAP4/MFAP5 并非典型转录因子，若其原始虚拟 KO 使用另一算法，应替换为真实脚本。11b 只读入原始统计结果，不能从模拟变化伪造 P 值。

两个环境的 YAML 是依赖配置起点，未在本环境求解。不要将 pySCENIC 和 CellOracle 依赖混装。改动 cfg$out_dir 时，Python 和 Shell 的输入/输出参数也要同步修改。

## 4. 正式共享前需核对

- 公共 bulk 两套数据是否已 log2 标准化；纵向表达量单位；真实样本信息。
- WGCNA 的真实网络、基因过滤和模块分配；MEturquoise 不能通过强制更改簇标签匹配。若未出现预期模块，检查网络中间文件。
- cytoHubba 实际四种算法及 top-N、SVM 筛选及交叉验证方法。示例线性 SVM 非已确认的 SVM-RFE；发现集 ROC 不可当独立验证。
- 真实单细胞样本、供者和细胞注释、整合、降维分辨率，MFAP 指数和各完整功能基因集。
- Milo 邻域参数，CellChat DB 及权重，pySCENIC motif/排名数据库版本，真实 TF prioritization 公式。
- 真实独立生物学重复，配对/重复测量设计及统计校正。
- 每张图编号、原始参数、实际结果与 Methods 和图注核对。
- 保存 sessionInfo()、原始 GTF 和数据库发布日期、conda list --explicit、pip freeze，及去标识的数据获取说明。

其他详尽输入说明：data/README.md。图组定位见 figure_script_mapping.tsv。早期的参数和来源记录见 README_original_notes.md；若其中旧运行方式与本 README 冲突，以 V3 为准。公开前务必用原始数据复跑，检查输出，勿上传真实患者身份字段或访问凭据。

## V3 新增功能

- `05a` 从每个真实 10x 矩阵导入原始 Seurat 对象（供尚无 RDS 的情况）。
- `01` 输出组织来源/疾病分组核对表、批次协变量敏感性分析；不能把数据集或预后直接当作疾病状态。
- `02` 实际 STRING 边网络绘图及候选交集；`02b` 导出三种算法完整筛选排名。
- `08` 增加 c01 到 basal 的供者级通讯与 IGF 等通路热图。
- `12a` 根据同一生物学重复的基线面积计算创面闭合比例。
- `figures/plot_core_panels.R`：读取真实分析输出 CSV，重新绘制选定 Figure 1、4、6 定量面板。
- `.github/workflows/check.yml`：GitHub Actions 测试配置（未在 GitHub 实际执行）。
- `tests/parse_all.R`：对仓库所有 R 文件执行 parse()，不等于运行完整数据分析。

```bash
Rscript 05_Single_Cell_Analysis/05a_import_10x.R
Rscript tests/parse_all.R
Rscript figures/plot_core_panels.R
python 11_Experimental_Statistics/12a_prepare_wound_closure.py --input data/experiments/wound_area.csv --output results/wound_closure_source.csv --baseline 0 --panel Fig7 --analysis rm_anova
```

闭合率转换后的表需与真实其他实验定量表合并；按原统计方案设置 `cfg$stats_data` 后运行 12。不能把示例输出当成研究结果。
