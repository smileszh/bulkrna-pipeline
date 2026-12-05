# 加载包 ---------------------------------------------------------------------

library(tidyverse)
suppressPackageStartupMessages({
  library(DESeq2)
  library(ComplexHeatmap)
})
source(file.path(Sys.getenv("BULKRNA_HOME", "code"), "workflow", "scripts", "utils.R"))

config <- read_config()
d <- design_info(config)
set.seed(config$runtime$seed)



# 导入数据 -------------------------------------------------------------------

input <- readRDS("work/objects/01_input.rds")
count_mat <- input$counts
gene_anno <- input$gene_anno

# 分类变量转因子（分组列对照组在前），声明过的连续型协变量保持数值
sample_info <- set_design_types(input$sample_info, config) %>% as.data.frame()
rownames(sample_info) <- sample_info$sample



# 设置结果导出路径 -----------------------------------------------------------

output_dir <- "results/02_Sample_QC"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)



# 低表达基因过滤 ---------------------------------------------------------------
# 规则：至少在 min_samples 个样本中 count >= min_count。只为减少检验数量，FDR 控制仍由 DESeq2 的独立过滤完成

min_count <- config$filter$min_count
min_samples <- config$filter$min_samples
if (identical(min_samples, "smallest_group")) min_samples <- min(table(sample_info[[d$group]]))

keep <- rowSums(count_mat >= min_count) >= min_samples
count_filt <- count_mat[keep, , drop = FALSE]

filter_summary <- tibble::tibble(
  item = c("输入基因数", "有表达的基因数（总 counts > 0）", "过滤规则", "保留基因数"),
  value = c(
    nrow(count_mat),
    sum(rowSums(count_mat) > 0),
    sprintf("至少 %d 个样本 count >= %d", min_samples, min_count),
    nrow(count_filt)
  )
)
readr::write_csv(filter_summary, file.path(output_dir, "gene_filter_summary.csv"))



# 标准化与方差稳定变换 -----------------------------------------------------------

## DESeq2 size factor 标准化 ----

# 提供了基因长度矩阵时按 tximport 的方式建对象：counts 之外再放入各样本的平均转录本长度（avgTxLength），
# estimateSizeFactors() 会据此算出逐基因、逐样本的标准化因子，作为偏移量进入模型
dds <- if (is.null(input$lengths)) {
  DESeqDataSetFromMatrix(
    countData = count_filt,
    colData = sample_info,
    design = as.formula(config$design$formula)
  )
} else {
  DESeqDataSetFromTximport(
    list(counts = count_filt, length = input$lengths[rownames(count_filt), colnames(count_filt), drop = FALSE], countsFromAbundance = "no"),
    colData = sample_info,
    design = as.formula(config$design$formula)
  )
}
dds <- estimateSizeFactors(dds)

# 有长度偏移量时 DESeq2 只有逐基因的 normalizationFactors，没有 sizeFactors；
# 样本 QC 表里用各样本标准化因子的几何均值代替，含义同 size factor
sample_size_factor <- if (is.null(sizeFactors(dds))) exp(colMeans(log(normalizationFactors(dds)))) else sizeFactors(dds)

## VST ----

# blind = TRUE：QC 阶段不使用分组信息，避免让样本“看起来”按分组聚得更好
vsd <- vst(dds, blind = TRUE)
vst_mat <- assay(vsd)

saveRDS(list(dds = dds, vsd = vsd), "work/objects/02_qc.rds")

## 标准化表达矩阵导出 ----

norm_counts <- counts(dds, normalized = TRUE)

norm_table <- norm_counts %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene_id") %>%
  dplyr::left_join(gene_anno %>% dplyr::select(gene_id, SYMBOL, GENENAME), by = "gene_id") %>%
  dplyr::relocate(gene_id, SYMBOL, GENENAME)
readr::write_csv(norm_table, file.path(output_dir, "normalized_counts.csv"))

vst_table <- vst_mat %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene_id") %>%
  dplyr::left_join(gene_anno %>% dplyr::select(gene_id, SYMBOL), by = "gene_id") %>%
  dplyr::relocate(gene_id, SYMBOL)
readr::write_csv(vst_table, file.path(output_dir, "vst_expression.csv"))



# 各样本测序深度、检出基因数与离群判定 -------------------------------------------

## 样本指标计算 ----

sample_cor <- cor(vst_mat, method = "pearson")
median_cor <- apply(sample_cor, 1, function(x) median(x[x < 1]))

# 离群判定：与其他样本相关性的中位数低于全体中位数 - max(3 * MAD, 下限)
# 样本少或重复性很好时 MAD 接近 0，只用 3 * MAD 会把正常样本也标记出来，所以给降幅设一个下限
min_drop <- config$qc$outlier_min_drop %||% 0.02
cor_cutoff <- median(median_cor) - max(3 * mad(median_cor), min_drop)

qc_metrics <- tibble::tibble(
  sample = colnames(count_mat),
  group = sample_info[colnames(count_mat), d$group],
  library_size = colSums(count_mat),
  detected_genes = colSums(count_mat > 0),
  size_factor = sample_size_factor[colnames(count_mat)],
  median_correlation = median_cor[colnames(count_mat)],
  outlier_cutoff = cor_cutoff,
  outlier_flag = median_cor[colnames(count_mat)] < cor_cutoff
)
readr::write_csv(qc_metrics, file.path(output_dir, "sample_qc_metrics.csv"))

# 三张按样本排列的图共用画布宽度：样本越多越宽
sample_plot_width <- max(12, 0.8 * nrow(qc_metrics) + 4)

## 文库大小柱状图 ----

p_lib <- ggplot(qc_metrics, aes(x = factor(sample, levels = sample), y = library_size / 1e6, fill = group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = d$colors) +
  labs(x = NULL, y = "Library size (million reads)", fill = NULL) +
  theme_report() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank()) +
  ggview::canvas(sample_plot_width, 9, "cm");p_lib

ggview::save_ggplot(p_lib, file.path(output_dir, "library_size.pdf"))
ggview::save_ggplot(p_lib, file.path(output_dir, "library_size.png"))

## 检出基因数柱状图 ----

p_det <- ggplot(qc_metrics, aes(x = factor(sample, levels = sample), y = detected_genes, fill = group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = d$colors) +
  labs(x = NULL, y = "Detected genes (count > 0)", fill = NULL) +
  theme_report() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank()) +
  ggview::canvas(sample_plot_width, 9, "cm");p_det

ggview::save_ggplot(p_det, file.path(output_dir, "detected_genes.pdf"))
ggview::save_ggplot(p_det, file.path(output_dir, "detected_genes.png"))

## 标准化表达分布箱线图 ----

expr_long <- log2(norm_counts + 1) %>%
  as.data.frame() %>%
  tidyr::pivot_longer(everything(), names_to = "sample", values_to = "log2_expr") %>%
  dplyr::mutate(
    sample = factor(sample, levels = colnames(count_mat)),
    group = sample_info[as.character(sample), d$group]
  )

p_box <- ggplot(expr_long, aes(x = sample, y = log2_expr, fill = group)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3) +
  scale_fill_manual(values = d$colors) +
  labs(x = NULL, y = "log2(normalized count + 1)", fill = NULL) +
  theme_report() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank()) +
  ggview::canvas(sample_plot_width, 9, "cm");p_box

ggview::save_ggplot(p_box, file.path(output_dir, "expression_boxplot.pdf"))
ggview::save_ggplot(p_box, file.path(output_dir, "expression_boxplot.png"))



# 样本整体关系：PCA 与相关性热图 -------------------------------------------------

## PCA 散点图（方差最大的 500 个基因） ----

pca_vars <- c(d$group, d$batch)
pca_data <- plotPCA(vsd, intgroup = pca_vars, ntop = 500, returnData = TRUE)
pct_var <- round(100 * attr(pca_data, "percentVar"), 1)

p_pca <- ggplot(pca_data, aes(PC1, PC2, color = .data[[d$group]])) +
  geom_point(aes(shape = if (!is.null(d$batch)) .data[[d$batch]] else NULL), size = 3) +
  ggrepel::geom_text_repel(aes(label = name), size = 3.2, color = report_palette$label_2, show.legend = FALSE, max.overlaps = 30) +
  scale_color_manual(values = d$colors) +
  labs(
    x = paste0("PC1 (", pct_var[1], "%)"),
    y = paste0("PC2 (", pct_var[2], "%)"),
    color = d$group,
    shape = d$batch
  ) +
  theme_report() +
  ggview::canvas(16, 12, "cm");p_pca

ggview::save_ggplot(p_pca, file.path(output_dir, "pca.pdf"))
ggview::save_ggplot(p_pca, file.path(output_dir, "pca.png"))

readr::write_csv(
  as_tibble(pca_data) %>% dplyr::select(sample = name, PC1, PC2, all_of(pca_vars)),
  file.path(output_dir, "pca_coordinates.csv")
)

## 去除批次效应后的 PCA（仅用于可视化） ----

# limma::removeBatchEffect 校正后的矩阵只用于看图和下面的标签检查，差异检验仍在 DESeq2 设计公式中处理批次
if (!is.null(d$batch)) {
  vsd_bc <- vsd
  assay(vsd_bc) <- limma::removeBatchEffect(
    assay(vsd),
    batch = vsd[[d$batch]],
    design = model.matrix(as.formula(paste("~", d$group)), data = as.data.frame(colData(vsd)))
  )
  pca_bc <- plotPCA(vsd_bc, intgroup = pca_vars, ntop = 500, returnData = TRUE)
  pct_bc <- round(100 * attr(pca_bc, "percentVar"), 1)

  p_pca_bc <- ggplot(pca_bc, aes(PC1, PC2, color = .data[[d$group]], shape = .data[[d$batch]])) +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(aes(label = name), size = 3.2, color = report_palette$label_2, show.legend = FALSE, max.overlaps = 30) +
    scale_color_manual(values = d$colors) +
    labs(
      x = paste0("PC1 (", pct_bc[1], "%)"),
      y = paste0("PC2 (", pct_bc[2], "%)"),
      color = d$group,
      shape = d$batch
    ) +
    theme_report() +
    ggview::canvas(16, 12, "cm");p_pca_bc

  ggview::save_ggplot(p_pca_bc, file.path(output_dir, "pca_batch_removed.pdf"))
  ggview::save_ggplot(p_pca_bc, file.path(output_dir, "pca_batch_removed.png"))
}

## 样本相关性热图 ----

anno_colors <- setNames(list(d$colors), d$group)
ht_cor <- Heatmap(
  sample_cor,
  name = "Pearson r",
  col = circlize::colorRamp2(
    c(min(sample_cor), (min(sample_cor) + 1) / 2, 1),
    c(report_palette$down, report_palette$mid, report_palette$up)
  ),
  top_annotation = HeatmapAnnotation(df = sample_info[, pca_vars, drop = FALSE], col = anno_colors),
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 8),
  cell_fun = if (ncol(sample_cor) <= 20) function(j, i, x, y, w, h, fill) {
    grid::grid.text(sprintf("%.2f", sample_cor[i, j]), x, y, gp = grid::gpar(fontsize = 6))
  } else NULL
)

# ComplexHeatmap 对象不支持 ggview，改用图形设备保存
heatmap_size <- max(12, 0.7 * ncol(sample_cor) + 6)
save_base_plot(function() draw(ht_cor), file.path(output_dir, "sample_correlation_heatmap"), heatmap_size, heatmap_size)

readr::write_csv(
  as.data.frame(sample_cor) %>% tibble::rownames_to_column("sample"),
  file.path(output_dir, "sample_correlation.csv")
)



# 样本分组标签一致性检查 -------------------------------------------------------
# 目的：发现样本标错组。离群检测只看样本是否“异常”，标错组的样本本身质量正常，
# 只是落在了另一组里，所以单独检查：样本是否明显更接近另一组而不是自己所在的组

## 主成分空间中到两组中心的距离 ----

# 有批次因素时用去除批次效应后的矩阵，否则批次差异会掩盖分组
label_mat <- if (!is.null(d$batch)) assay(vsd_bc) else assay(vsd)
top_var <- head(order(matrixStats::rowVars(label_mat), decreasing = TRUE), 500)
pca_fit <- prcomp(t(label_mat[top_var, ]))

# 取累计解释 80% 方差的主成分，最少 2 个、最多 5 个
cum_var <- cumsum(pca_fit$sdev^2) / sum(pca_fit$sdev^2)
n_pc <- min(max(2, which(cum_var >= 0.8)[1]), 5, ncol(pca_fit$x))
pc_scores <- pca_fit$x[, seq_len(n_pc), drop = FALSE]
sample_group <- as.character(sample_info[rownames(pc_scores), d$group])

# 组中心不含被检查的样本本身，避免它把本组中心“拉”向自己
dist_to_group <- function(s, g) {
  members <- rownames(pc_scores)[sample_group == g & rownames(pc_scores) != s]
  sqrt(sum((pc_scores[s, ] - colMeans(pc_scores[members, , drop = FALSE]))^2))
}

## 不一致样本标记 ----

# 距离比 = 到本组中心的距离 / 到另一组中心的距离；超过阈值表示明显更像另一组
ratio_cutoff <- config$qc$label_ratio_cutoff %||% 1.5

label_check <- tibble::tibble(sample = rownames(pc_scores), group = sample_group) %>%
  dplyr::mutate(
    other_group = if_else(group == d$control, d$treatment, d$control),
    dist_own = map2_dbl(sample, group, dist_to_group),
    dist_other = map2_dbl(sample, other_group, dist_to_group),
    distance_ratio = round(dist_own / dist_other, 2),
    label_flag = distance_ratio > ratio_cutoff,
    n_pc = n_pc,
    corrected_for = d$batch %||% "none"
  )
readr::write_csv(label_check, file.path(output_dir, "label_consistency.csv"))



# 待处理问题提示 ---------------------------------------------------------------
# 到这里为止发现的问题都要人工核实；有未确认的问题时，report 阶段不会生成最终报告

# 离群和标签不一致的样本只做提示，样本照常保留、流程继续，报告里会标出来；数据检查的 WARN 仍要确认
issues <- collect_issues(config)
pending <- issues %>% dplyr::filter(!resolved)
if (nrow(pending) > 0) {
  log_msg("有 ", nrow(pending), " 个数据检查问题需要核实。核实无误的，把检查项名称写进 config 的 review$confirmed_checks：")
  message(paste(format_issues(pending), collapse = "\n"))
}
flagged <- issues %>% dplyr::filter(source %in% c("离群样本", "分组标签不一致"))
if (nrow(flagged) > 0) {
  log_msg("以下样本被标记，已保留并继续分析，报告中会标出：")
  message(paste(format_issues(flagged), collapse = "\n"))
}

if (ncol(count_mat) < 6) log_msg("样本少于 6 个，离群判定所用的中位数和 MAD 不稳定，结果仅供参考，请以 PCA 和相关性热图为准")

log_msg(
  "样本 QC 完成：保留 ", nrow(count_filt), " 个基因；疑似离群样本 ", sum(qc_metrics$outlier_flag),
  " 个；标签不一致样本 ", sum(label_check$label_flag), " 个"
)
