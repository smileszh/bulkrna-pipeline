# 输出说明

所有结果在项目的 `results/` 下；日志在 `work/logs/`，各阶段之间传递的中间对象在 `work/objects/`。图都有 PDF（矢量，用于发表和排版）和 PNG（报告里显示的）两份。下面的文件名以示例的比较 `Dex_vs_Untreated` 为例，实际文件名里是“处理组_vs_对照组”。

```
results/
├── index.html             最终报告；数据检查 FAIL 或结果不全时没有它，而是 report_blocked.txt
├── src/                   报告依赖的样式和脚本，和 index.html 一起拷走
├── 00_Project_Info/       这次运行用了什么
├── 01_Data_Check/         输入数据的检查
├── 02_Sample_QC/          样本质量
├── 03_DEG/                差异表达
└── 04_Enrichment/         功能富集
```

## 00_Project_Info：这次运行用了什么

| 文件 | 内容 |
|---|---|
| `pipeline_version.txt` | 项目里 `code/` 的版本（取自 `code/VERSION`）和运行时间。版本带 `-dirty` 或不是纯版本号，说明用的是开发版 |
| `config.yaml`、`sample_info.csv` | 本次运行的配置和样本表的副本 |
| `session_info.txt` | R 版本和全部 R 包的版本，写 Methods 时从这里查 |

## 01_Data_Check：输入数据的检查

| 文件 | 内容 |
|---|---|
| `checks.csv` | 12 项检查，每项一行：`check` 检查项名称，`status` 为 PASS / WARN / FAIL，`detail` 是具体情况。确认 WARN 时填的就是 `check` 列的名称 |
| `data_overview.csv` | 样本数、基因数、各组样本数等概况 |
| `gene_annotation.csv` | 基因 ID 到基因名、Entrez ID、基因类型的对应表 |

## 02_Sample_QC：样本质量

| 文件 | 内容 |
|---|---|
| `sample_qc_metrics.csv` | 每个样本一行：`library_size` 文库大小，`detected_genes` 检出基因数，`size_factor` DESeq2 的标准化因子（提供了基因长度矩阵时为各基因标准化因子的几何均值），`median_correlation` 与其他样本相关系数的中位数，`outlier_cutoff` 离群阈值，`outlier_flag` 是否标记为离群 |
| `label_consistency.csv` | 每个样本一行：`dist_own` 到本组中心的距离，`dist_other` 到另一组中心的距离，`distance_ratio` 两者之比，`label_flag` 是否标记为标签不一致，`n_pc` 用了几个主成分，`corrected_for` 计算前去除了哪个批次因素 |
| `gene_filter_summary.csv` | 低表达过滤前后的基因数 |
| `normalized_counts.csv` | DESeq2 标准化后的 counts，用于画单个基因的表达量 |
| `vst_expression.csv` | VST 变换后的表达矩阵，用于 PCA、热图、聚类等需要方差稳定的分析 |
| `sample_correlation.csv` | 样本间的相关系数矩阵 |
| `pca_coordinates.csv` | 各样本的主成分坐标 |
| `library_size`、`detected_genes`、`expression_boxplot` | 文库大小、检出基因数、表达量分布三张图 |
| `pca`、`sample_correlation_heatmap` | PCA 图和相关性热图 |
| `pca_batch_removed` | 去除批次因素后的 PCA 图，只在配置了批次列时生成。去批次只用于画图，差异分析是把批次写进模型，不用这份数据 |

离群的判定：一个样本的相关系数中位数低于“全体中位数 − max(3 倍 MAD, `qc.outlier_min_drop`)”。标签不一致的判定：`distance_ratio` 超过 `qc.label_ratio_cutoff`，即这个样本离另一组比离本组更近。

## 03_DEG：差异表达

| 文件 | 内容 |
|---|---|
| `DEG_summary.csv` | 一行汇总：比较名、处理组、对照组、样本数、`genes_tested` 得到 padj 的基因数、上调数、下调数、差异基因总数、收缩方法 |
| `Dex_vs_Untreated_all_genes.csv` | 全部检验过的基因，列的含义见下表 |
| `Dex_vs_Untreated_DEG.csv`、`.xlsx` | 只含差异基因，列与上表相同；xlsx 方便直接发给合作者 |
| `Dex_vs_Untreated_volcano`、`_MA`、`_top_heatmap` | 火山图、MA 图、最显著差异基因的热图（热图用参考设计的 VST，即 `blind = FALSE`；有批次时去除批次，仅用于展示） |
| `dispersion_estimates` | 离散度估计图，用来判断 DESeq2 的模型拟合是否正常 |
| `genes_of_interest.csv`、图 | 关注基因在各样本的标准化表达量，只在配置了关注基因时生成 |

`all_genes.csv` 的列：

| 列 | 含义 |
|---|---|
| `gene_id` | 输入矩阵里的基因 ID |
| `SYMBOL`、`GENENAME`、`GENETYPE`、`ENTREZID` | 基因名、全称、类型、Entrez ID |
| `regulation` | Up / Down / NS。按 `deg.padj_cutoff` 和 `deg.log2fc_cutoff` 判定 |
| `log2FC_shrunk` | apeglm 收缩后的 log2FC，正值表示处理组更高。默认用它判定差异基因，也用它排序和画图 |
| `log2FC`、`lfcSE` | 未收缩的估计值和它的标准误 |
| `stat`、`pvalue`、`padj` | Wald 统计量、p 值、BH 校正后的 p 值。`padj` 为空表示被 DESeq2 的独立过滤排除 |
| `baseMean` | 全部样本的平均标准化表达量 |
| `mean_处理组`、`mean_对照组` | 两组各自的平均标准化表达量 |
| `norm_样本名` | 每个样本的标准化表达量 |

## 04_Enrichment：功能富集

| 文件 | 内容 |
|---|---|
| `enrichment_summary.csv` | 每种分析一行：`analysis` 分析类型，`direction` 上调 / 下调 / Both，`n_genes` 输入基因数，`n_significant` 显著条目数。基因不足 5 个没有做时为空 |
| `database_versions.txt` | KEGG 数据来源与读取日期、Hallmark 集合与 MSigDB 版本、msigdbr、clusterProfiler 和物种注释包的版本 |
| `GO/…_GO_BP_Up.csv` 等 | GO 过表达分析的完整结果，三个本体（BP / CC / MF）乘上调、下调，共 6 份 |
| `GO/…_simplified.csv` | 合并近义条目之后的显著结果，气泡图画的是这一份 |
| `KEGG/…_KEGG_Up.csv`、`_Down.csv` | KEGG 过表达分析的完整结果 |
| `…_dotplot` | 显著条目的气泡图，没有显著条目时不生成 |
| `GSEA_Hallmark/…_GSEA_Hallmark.csv` | Hallmark 50 个基因集的 GSEA 结果，`NES` 为正表示在处理组中整体上调 |
| `GSEA_Hallmark/…_NES`、`…_curve_HALLMARK_*` | 显著基因集的 NES 条形图，最显著三个基因集的富集曲线 |

读结果时注意三点：

- 过表达分析的背景是本次比较中得到 padj 的基因，不是全基因组，所以 `BgRatio` 的分母比全基因组小。
- KEGG 在线读取，第一次读到的数据缓存在项目的 `work/objects/kegg_<物种代码>.rds`，以后重跑同一项目都用这份，读取日期写在 `database_versions.txt` 里。想换成最新的 KEGG，删掉缓存文件再运行。读取失败又没有缓存时跳过 KEGG，报告里写明未运行。
- Hallmark 基因集：人类用 MSigDB 的 H，小鼠用 MSigDB 小鼠库原生的 MH，版本（如 `2026.1.Mm`）写在 `database_versions.txt` 里。
- GSEA 不设差异阈值，全部检验过的基因按 Wald 统计量排序，所以差异基因很少时它仍然可能有结果。
