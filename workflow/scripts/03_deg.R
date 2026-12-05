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

qc <- readRDS("work/objects/02_qc.rds")
dds <- qc$dds
gene_anno <- readRDS("work/objects/01_input.rds")$gene_anno %>% dplyr::mutate(gene_id = as.character(gene_id))



# 设置结果导出路径 -----------------------------------------------------------

output_dir <- "results/03_DEG"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 结果文件统一以比较名开头，如 Dex_vs_Untreated_DEG.csv
file_stem <- file.path(output_dir, d$name)



# 阈值 -------------------------------------------------------------------------

padj_cut <- config$deg$padj_cutoff
lfc_cut <- config$deg$log2fc_cutoff
use_shrunk <- config$deg$lfc_for_threshold == "shrunk"



# DESeq2 负二项模型拟合 ---------------------------------------------------------

dds <- DESeq(dds, parallel = TRUE, BPPARAM = BiocParallel::MulticoreParam(workers = config$runtime$threads))
saveRDS(dds, "work/objects/03_dds.rds")

norm_counts <- counts(dds, normalized = TRUE)

## 离散度估计图 ----

save_base_plot(function() plotDispEsts(dds), file.path(output_dir, "dispersion_estimates"), 14, 12)



# 处理组对对照组的差异表达 -------------------------------------------------------
# results() 给出 Wald 检验的 p 值；lfcShrink() 给出收缩后的 log2FC，用于排序、作图和（默认）卡阈值

## Wald 检验与 apeglm 收缩 ----

# 分组列的对照组是因子的第一个水平，所以这个比较就是模型里现成的系数
coef_name <- paste0(d$group, "_", d$treatment, "_vs_", d$control)
if (!coef_name %in% resultsNames(dds)) {
  stop("模型中找不到系数 ", coef_name, "；现有系数：", paste(resultsNames(dds), collapse = ", "))
}

res <- results(dds, name = coef_name, alpha = padj_cut)
res_shrunk <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

## 结果表整理 ----

deg_table <- as.data.frame(res) %>%
  tibble::rownames_to_column("gene_id") %>%
  dplyr::rename(log2FC = log2FoldChange) %>%
  dplyr::mutate(
    log2FC_shrunk = res_shrunk[gene_id, "log2FoldChange"],
    mean_treatment = rowMeans(norm_counts[gene_id, dds[[d$group]] == d$treatment, drop = FALSE]),
    mean_control = rowMeans(norm_counts[gene_id, dds[[d$group]] == d$control, drop = FALSE]),
    lfc_for_cut = if (use_shrunk) log2FC_shrunk else log2FC,
    regulation = case_when(
      !is.na(padj) & padj < padj_cut & lfc_for_cut >= lfc_cut ~ "Up",
      !is.na(padj) & padj < padj_cut & lfc_for_cut <= -lfc_cut ~ "Down",
      TRUE ~ "NS"
    )
  ) %>%
  dplyr::left_join(gene_anno %>% dplyr::select(gene_id, SYMBOL, GENENAME, GENETYPE, ENTREZID), by = "gene_id") %>%
  dplyr::select(
    gene_id, SYMBOL, GENENAME, GENETYPE, ENTREZID, regulation,
    log2FC_shrunk, log2FC, lfcSE, stat, pvalue, padj, baseMean,
    mean_treatment, mean_control, lfc_for_cut
  ) %>%
  dplyr::arrange(padj)

saveRDS(deg_table, "work/objects/03_deg_table.rds")

## 结果表导出 ----

# 导出的表里，两组均值的列名换成实际的组名，并附上各样本的标准化 counts
sample_counts <- norm_counts[deg_table$gene_id, , drop = FALSE]
colnames(sample_counts) <- paste0("norm_", colnames(sample_counts))

deg_all <- deg_table %>%
  dplyr::select(-lfc_for_cut) %>%
  dplyr::rename(
    !!paste0("mean_", d$treatment) := mean_treatment,
    !!paste0("mean_", d$control) := mean_control
  ) %>%
  dplyr::bind_cols(as.data.frame(sample_counts))
deg_sig <- deg_all %>% dplyr::filter(regulation != "NS")

readr::write_csv(deg_all, paste0(file_stem, "_all_genes.csv"))
readr::write_csv(deg_sig, paste0(file_stem, "_DEG.csv"))
openxlsx::write.xlsx(list(DEG = deg_sig, all_genes = deg_all), paste0(file_stem, "_DEG.xlsx"), overwrite = TRUE)

## 差异基因数量汇总 ----

deg_summary <- tibble::tibble(
  contrast = d$name,
  treatment = d$treatment,
  control = d$control,
  n_samples = ncol(dds),
  genes_tested = sum(!is.na(res$padj)),
  Up = sum(deg_table$regulation == "Up"),
  Down = sum(deg_table$regulation == "Down"),
  total_DEG = Up + Down,
  shrinkage = "apeglm"
)
readr::write_csv(deg_summary, file.path(output_dir, "DEG_summary.csv"))
print(deg_summary)



# 差异结果可视化 ---------------------------------------------------------------

plot_df <- deg_table %>% dplyr::filter(!is.na(padj))
lfc_label <- if (use_shrunk) "log2 fold change (apeglm shrunk)" else "log2 fold change"

## 火山图 ----

# 上调、下调各标注 padj 最小的 10 个基因
label_genes <- plot_df %>%
  dplyr::filter(regulation != "NS", !is.na(SYMBOL)) %>%
  dplyr::group_by(regulation) %>%
  dplyr::slice_min(padj, n = 10, with_ties = FALSE) %>%
  dplyr::ungroup()

p_volcano <- ggplot(plot_df, aes(lfc_for_cut, -log10(padj))) +
  geom_point(aes(color = regulation), size = 0.8, alpha = 0.7) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.3) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.3) +
  ggrepel::geom_text_repel(data = label_genes, aes(label = SYMBOL), size = 3, color = report_palette$label, max.overlaps = 50) +
  scale_color_manual(
    values = regulation_colors,
    labels = c(
      Up = paste0("Up (", deg_summary$Up, ")"),
      Down = paste0("Down (", deg_summary$Down, ")"),
      NS = "NS"
    )
  ) +
  labs(x = lfc_label, y = "-log10(padj)", color = NULL, title = d$label) +
  theme_report() +
  ggview::canvas(15, 12, "cm");p_volcano

ggview::save_ggplot(p_volcano, paste0(file_stem, "_volcano.pdf"))
ggview::save_ggplot(p_volcano, paste0(file_stem, "_volcano.png"))

## MA 图 ----

p_ma <- ggplot(plot_df, aes(baseMean, lfc_for_cut)) +
  geom_point(aes(color = regulation), size = 0.6, alpha = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_x_log10() +
  scale_color_manual(values = regulation_colors) +
  labs(x = "Mean of normalized counts", y = lfc_label, color = NULL, title = d$label) +
  theme_report() +
  ggview::canvas(15, 11, "cm");p_ma

ggview::save_ggplot(p_ma, paste0(file_stem, "_MA.pdf"))
ggview::save_ggplot(p_ma, paste0(file_stem, "_MA.png"))

## 最显著差异基因的热图 ----

top_genes <- deg_table %>%
  dplyr::filter(regulation != "NS") %>%
  dplyr::slice_min(padj, n = config$deg$heatmap_top_n, with_ties = FALSE)

if (nrow(top_genes) >= 2) {
  # 热图属于下游展示，按 DESeq2 教程用 blind = FALSE 的 VST：借用已拟合的离散度趋势，组间差异大时不会被过度压缩。
  # QC 阶段的 vsd 仍是 blind = TRUE。有批次时再用 removeBatchEffect 去掉批次（保护分组效应），让热图与检验模型一致；仅用于展示
  vsd_de <- vst(dds, blind = FALSE)
  if (!is.null(d$batch)) {
    assay(vsd_de) <- limma::removeBatchEffect(
      assay(vsd_de),
      batch = vsd_de[[d$batch]],
      design = model.matrix(as.formula(paste("~", d$group)), data = as.data.frame(colData(vsd_de)))
    )
  }

  # VST 表达值按行做 Z-score，只看每个基因在样本间的相对高低
  heatmap_mat <- t(scale(t(assay(vsd_de)[top_genes$gene_id, , drop = FALSE])))
  rownames(heatmap_mat) <- coalesce(top_genes$SYMBOL, top_genes$gene_id)

  ht_top <- Heatmap(
    heatmap_mat,
    name = "Z-score",
    col = circlize::colorRamp2(c(-2, 0, 2), c(report_palette$down, report_palette$mid, report_palette$up)),
    top_annotation = HeatmapAnnotation(group = dds[[d$group]], col = list(group = d$colors)),
    row_names_gp = grid::gpar(fontsize = 6),
    column_names_gp = grid::gpar(fontsize = 7)
  )

  # ComplexHeatmap 对象不支持 ggview，改用图形设备保存
  save_base_plot(
    function() draw(ht_top),
    paste0(file_stem, "_top_heatmap"),
    max(12, 0.6 * ncol(dds) + 8),
    max(10, 0.3 * nrow(top_genes) + 4)
  )
}



# 关注基因的表达量 -------------------------------------------------------------
# config 的 deg$genes_of_interest 中列出的基因（基因名或基因 ID），画各样本的标准化表达量，
# 用来直接核对关键基因在重复之间是否一致

goi <- as.character(unlist(config$deg$genes_of_interest))
if (length(goi) > 0) {

  goi_anno <- gene_anno %>%
    dplyr::filter(gene_id %in% rownames(norm_counts), SYMBOL %in% goi | gene_id %in% goi) %>%
    dplyr::mutate(
      gene = coalesce(SYMBOL, gene_id),
      config_order = pmin(match(SYMBOL, goi), match(gene_id, goi), na.rm = TRUE)
    ) %>%
    dplyr::arrange(config_order) %>%
    dplyr::distinct(gene, .keep_all = TRUE)

  goi_missing <- setdiff(goi, c(goi_anno$SYMBOL, goi_anno$gene_id))
  if (length(goi_missing) > 0) {
    log_msg("关注基因中有 ", length(goi_missing), " 个不在分析的基因里（未检出、被低表达过滤或名称不匹配）：", paste(goi_missing, collapse = ", "))
  }

  if (nrow(goi_anno) > 0) {

    ## 长表整理 ----

    goi_long <- norm_counts[goi_anno$gene_id, , drop = FALSE] %>%
      as.data.frame() %>%
      tibble::rownames_to_column("gene_id") %>%
      tidyr::pivot_longer(-gene_id, names_to = "sample", values_to = "norm_count") %>%
      dplyr::left_join(goi_anno %>% dplyr::select(gene_id, gene), by = "gene_id") %>%
      dplyr::mutate(
        gene = factor(gene, levels = goi_anno$gene),
        group = factor(as.character(colData(dds)[sample, d$group]), levels = d$levels)
      )
    readr::write_csv(goi_long, file.path(output_dir, "genes_of_interest.csv"))

    ## 分组散点图 ----

    # 每个点一个样本，横线为组内中位数；纵轴取对数，各基因用各自的范围
    n_col <- min(4, nrow(goi_anno))
    n_row <- ceiling(nrow(goi_anno) / n_col)

    p_goi <- ggplot(goi_long, aes(group, norm_count + 1, color = group)) +
      geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.8, alpha = 0.85) +
      stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar", width = 0.5, linewidth = 0.3, color = report_palette$label) +
      scale_y_log10() +
      scale_color_manual(values = d$colors) +
      facet_wrap(~ gene, scales = "free_y", ncol = n_col) +
      labs(x = NULL, y = "Normalized count + 1") +
      theme_report() +
      theme(
        axis.text.x = element_text(angle = 30, hjust = 1),
        strip.text = element_text(face = "bold.italic"),
        legend.position = "none"
      ) +
      ggview::canvas(4.4 * n_col + 1.5, 4.8 * n_row + 0.8, "cm");p_goi

    ggview::save_ggplot(p_goi, file.path(output_dir, "genes_of_interest.pdf"))
    ggview::save_ggplot(p_goi, file.path(output_dir, "genes_of_interest.png"))
  }
}

log_msg("差异分析完成：上调 ", deg_summary$Up, " 个，下调 ", deg_summary$Down, " 个")
