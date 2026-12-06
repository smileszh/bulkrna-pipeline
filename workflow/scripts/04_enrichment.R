# 加载包 ----

library(tidyverse)
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
})
source(file.path(Sys.getenv("BULKRNA_HOME", "code"), "workflow", "scripts", "utils.R"))

config <- yaml::read_yaml("config.yaml")
d <- design_info(config)
set.seed(config$runtime$seed)
sp <- species_info(config$project$species)
suppressPackageStartupMessages(library(sp$orgdb, character.only = TRUE))
orgdb <- get(sp$orgdb)



# 导入数据 ----

deg_table <- read_step("03_deg_table.rds", "deg")



# 设置结果导出路径 ----

output_dir <- "results/04_Enrichment"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)



# 富集参数与基因列表 ----

enr <- config$enrichment
padj_cut <- enr$padj_cutoff

## ORA 的背景基因 ----

# 背景 = 本次比较中通过独立过滤、得到 padj 的基因，而不是全基因组
universe <- deg_table %>% dplyr::filter(!is.na(padj), !is.na(ENTREZID)) %>% dplyr::pull(ENTREZID) %>% unique()

## 上调、下调基因 ----

gene_sets <- list(
  Up = deg_table %>% dplyr::filter(regulation == "Up", !is.na(ENTREZID)) %>% dplyr::pull(ENTREZID) %>% unique(),
  Down = deg_table %>% dplyr::filter(regulation == "Down", !is.na(ENTREZID)) %>% dplyr::pull(ENTREZID) %>% unique()
)
print(lengths(gene_sets))

run_ora <- isTRUE(enr$run_go) || isTRUE(enr$run_kegg)
stopifnot("上调或下调的差异基因不足 5 个（数目见上一行），做不了 GO / KEGG 过表达分析：把 config 的 run_go、run_kegg 设为 false 只做 GSEA，或放宽 deg 的阈值后从 deg 阶段重新运行" = !run_ora || all(lengths(gene_sets) >= 5))

enrich_summary <- tibble::tibble()



# GO 过表达分析（BP / CC / MF，上调、下调分开） ----

if (isTRUE(enr$run_go)) {
  log_msg("GO 富集")
  go_dir <- file.path(output_dir, "GO")
  dir.create(go_dir, showWarnings = FALSE)

  ## 要做的六次分析 ----

  # 上调、下调 × 三个本体，一行一次分析；stem 是结果文件名的主干
  go_runs <- tidyr::expand_grid(direction = c("Up", "Down"), ont = c("BP", "CC", "MF")) %>%
    dplyr::mutate(
      stem = paste0(d$name, "_GO_", ont, "_", direction),
      title = paste0(d$label, " | ", direction, "-regulated genes | GO ", ont)
    )

  ## enrichGO ----

  # 阈值设为 1：完整结果都保存，显著与否在下一步按 p.adjust 筛
  go_results <- list()
  for (i in seq_len(nrow(go_runs))) {
    go_results[[go_runs$stem[i]]] <- enrichGO(
      gene = gene_sets[[go_runs$direction[i]]],
      universe = universe,
      OrgDb = orgdb,
      keyType = "ENTREZID",
      ont = go_runs$ont[i],
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      minGSSize = enr$min_gs_size,
      maxGSSize = enr$max_gs_size,
      readable = TRUE
    )
    readr::write_csv(as_tibble(go_results[[go_runs$stem[i]]]@result), file.path(go_dir, paste0(go_runs$stem[i], ".csv")))
  }

  ## 只留显著的条目 ----

  go_sig <- go_results
  for (stem in names(go_sig)) {
    go_sig[[stem]]@result <- go_sig[[stem]]@result %>% dplyr::filter(p.adjust < padj_cut)
  }

  go_runs <- go_runs %>%
    dplyr::mutate(
      n_genes = lengths(gene_sets)[direction],
      n_significant = map_int(go_sig, ~ nrow(.x@result))
    )

  enrich_summary <- dplyr::bind_rows(
    enrich_summary,
    go_runs %>% dplyr::transmute(analysis = paste0("GO_", ont), direction, n_genes, n_significant)
  )

  # 没有显著条目的分析不参与下面的合并和作图
  go_plot_runs <- go_runs %>% dplyr::filter(n_significant > 0)

  ## simplify 合并近义条目 ----

  # GO 条目之间有层级关系，显著的条目里常有一串近义词。按语义相似度合并，每簇只留 p.adjust 最小的一条；
  # 只影响气泡图和 _simplified.csv，完整结果仍在上面保存的 csv 里。config 的 simplify_go 为 false 时不合并
  if (isTRUE(enr$simplify_go)) {
    for (stem in go_plot_runs$stem) {
      go_sig[[stem]] <- clusterProfiler::simplify(go_sig[[stem]], cutoff = enr$simplify_cutoff, by = "p.adjust", select_fun = min)
      readr::write_csv(as_tibble(go_sig[[stem]]@result), file.path(go_dir, paste0(stem, "_simplified.csv")))
    }
  }

  ## 气泡图 ----

  for (i in seq_len(nrow(go_plot_runs))) {
    p_go <- ora_dotplot(go_sig[[go_plot_runs$stem[i]]], title = go_plot_runs$title[i])
    ggview::save_ggplot(p_go, file.path(go_dir, paste0(go_plot_runs$stem[i], "_dotplot.pdf")))
    ggview::save_ggplot(p_go, file.path(go_dir, paste0(go_plot_runs$stem[i], "_dotplot.png")))
  }
}



# KEGG 过表达分析（上调、下调分开） ----

kegg_source <- NA_character_
if (isTRUE(enr$run_kegg)) {
  log_msg("KEGG 富集")
  kegg_dir <- file.path(output_dir, "KEGG")
  dir.create(kegg_dir, showWarnings = FALSE)

  ## download_KEGG 下载通路数据并缓存 ----

  # 第一次运行时从 KEGG REST API 下载，存进 work/objects/，以后重跑同一项目都用这份缓存，保证前后结果一致；
  # 想换成最新的 KEGG，删掉缓存文件再运行。服务器访问 KEGG 较慢，默认 60 秒超时不够。
  # 连不上 KEGG 时这里会报错：把 config 的 run_kegg 设为 false 后重跑。
  # 不换用其他来源（MSigDB 的 KEGG Legacy 是冻结的旧版，且只有人类版）
  kegg_cache <- file.path("work/objects", paste0("kegg_", sp$kegg, ".rds"))
  if (!file.exists(kegg_cache)) {
    options(timeout = 600)
    kegg_download <- clusterProfiler::download_KEGG(sp$kegg)
    saveRDS(
      list(
        t2g = kegg_download$KEGGPATHID2EXTID %>% purrr::set_names(c("term", "gene")),
        t2n = kegg_download$KEGGPATHID2NAME %>% purrr::set_names(c("term", "name")),
        accessed = format(Sys.Date())
      ),
      kegg_cache
    )
  }
  kegg_data <- readRDS(kegg_cache)
  kegg_source <- paste("KEGG REST API, accessed", kegg_data$accessed)

  ## 要做的两次分析 ----

  kegg_runs <- tibble::tibble(direction = c("Up", "Down")) %>%
    dplyr::mutate(
      stem = paste0(d$name, "_KEGG_", direction),
      title = paste0(d$label, " | ", direction, "-regulated genes | KEGG")
    )

  ## enricher ----

  kegg_results <- list()
  for (i in seq_len(nrow(kegg_runs))) {
    kegg_results[[kegg_runs$stem[i]]] <- enricher(
      gene = gene_sets[[kegg_runs$direction[i]]],
      universe = universe,
      TERM2GENE = kegg_data$t2g,
      TERM2NAME = kegg_data$t2n,
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      minGSSize = enr$min_gs_size,
      maxGSSize = enr$max_gs_size
    ) %>% setReadable(OrgDb = orgdb, keyType = "ENTREZID")
    readr::write_csv(as_tibble(kegg_results[[kegg_runs$stem[i]]]@result), file.path(kegg_dir, paste0(kegg_runs$stem[i], ".csv")))
  }

  ## 只留显著的条目 ----

  kegg_sig <- kegg_results
  for (stem in names(kegg_sig)) {
    kegg_sig[[stem]]@result <- kegg_sig[[stem]]@result %>% dplyr::filter(p.adjust < padj_cut)
  }

  kegg_runs <- kegg_runs %>%
    dplyr::mutate(
      n_genes = lengths(gene_sets)[direction],
      n_significant = map_int(kegg_sig, ~ nrow(.x@result))
    )

  enrich_summary <- dplyr::bind_rows(
    enrich_summary,
    kegg_runs %>% dplyr::transmute(analysis = "KEGG", direction, n_genes, n_significant)
  )

  ## 气泡图 ----

  kegg_plot_runs <- kegg_runs %>% dplyr::filter(n_significant > 0)
  for (i in seq_len(nrow(kegg_plot_runs))) {
    p_kegg <- ora_dotplot(kegg_sig[[kegg_plot_runs$stem[i]]], title = kegg_plot_runs$title[i])
    ggview::save_ggplot(p_kegg, file.path(kegg_dir, paste0(kegg_plot_runs$stem[i], "_dotplot.pdf")))
    ggview::save_ggplot(p_kegg, file.path(kegg_dir, paste0(kegg_plot_runs$stem[i], "_dotplot.png")))
  }
}



# Hallmark GSEA ----
# 不设差异阈值：全部检验过的基因按 DESeq2 的 Wald 统计量（未收缩）排序

if (isTRUE(enr$run_gsea_hallmark)) {
  log_msg("Hallmark GSEA")
  gsea_dir <- file.path(output_dir, "GSEA_Hallmark")
  dir.create(gsea_dir, showWarnings = FALSE)

  ## msigdbr 取 Hallmark 基因集 ----

  # 人类用 MSigDB 的 H，小鼠用 MSigDB 小鼠库原生的 MH（db_species = "MM"），不再从人类同源映射
  hallmark <- msigdbr::msigdbr(db_species = sp$msigdb_db, species = sp$msigdb, collection = sp$hallmark) %>%
    dplyr::transmute(term = gs_name, gene = as.character(ncbi_gene)) %>%
    dplyr::distinct()

  ## 按 Wald 统计量排序的基因列表 ----

  # 多个基因 ID 对应同一个 Entrez ID 时取统计量的均值
  rank_df <- deg_table %>%
    dplyr::filter(!is.na(stat), !is.na(ENTREZID)) %>%
    dplyr::group_by(ENTREZID) %>%
    dplyr::summarise(stat = mean(stat), .groups = "drop")
  gene_rank <- sort(setNames(rank_df$stat, rank_df$ENTREZID), decreasing = TRUE)

  ## GSEA ----

  gsea_res <- GSEA(
    geneList = gene_rank,
    TERM2GENE = hallmark,
    minGSSize = enr$min_gs_size,
    maxGSSize = enr$max_gs_size,
    pvalueCutoff = 1,
    eps = 0,
    seed = TRUE,
    verbose = FALSE
  ) %>% setReadable(OrgDb = orgdb, keyType = "ENTREZID")

  gsea_tbl <- as_tibble(gsea_res@result) %>% dplyr::arrange(p.adjust)
  readr::write_csv(gsea_tbl, file.path(gsea_dir, paste0(d$name, "_GSEA_Hallmark.csv")))

  gsea_sig <- gsea_tbl %>% dplyr::filter(p.adjust < padj_cut)

  enrich_summary <- dplyr::bind_rows(
    enrich_summary,
    tibble::tibble(analysis = "GSEA_Hallmark", direction = "Both", n_genes = length(gene_rank), n_significant = nrow(gsea_sig))
  )

  ## 显著基因集的 NES 条形图与富集曲线 ----

  # 没有显著的基因集时不画图
  if (nrow(gsea_sig) > 0) {

    ### NES 条形图 ----

    nes_df <- gsea_sig %>%
      dplyr::mutate(
        pathway = fct_reorder(str_replace_all(str_remove(ID, "^HALLMARK_"), "_", " "), NES),
        direction = if_else(NES > 0, "Activated", "Suppressed")
      )

    p_nes <- ggplot(nes_df, aes(NES, pathway, fill = direction)) +
      geom_col(width = 0.7) +
      scale_fill_manual(values = c(Activated = report_palette$up, Suppressed = report_palette$down)) +
      labs(x = "Normalized enrichment score (NES)", y = NULL, fill = NULL, title = paste0(d$label, " | Hallmark GSEA (padj < ", padj_cut, ")")) +
      theme_report() +
      theme(panel.grid.major.y = element_blank()) +
      ggview::canvas(18, max(8, 0.45 * nrow(nes_df) + 3), "cm");p_nes

    ggview::save_ggplot(p_nes, file.path(gsea_dir, paste0(d$name, "_GSEA_Hallmark_NES.pdf")))
    ggview::save_ggplot(p_nes, file.path(gsea_dir, paste0(d$name, "_GSEA_Hallmark_NES.png")))

    ### 最显著三个基因集的富集曲线 ----

    for (term in head(gsea_sig$ID, 3)) {
      p_curve <- gseaplot2(gsea_res, geneSetID = term, title = term)
      # gseaplot2 返回拼接对象，不支持 ggview，改用图形设备保存
      save_base_plot(function() print(p_curve), file.path(gsea_dir, paste0(d$name, "_curve_", term)), 16, 12)
    }
  }
}



# 富集结果汇总 ----

## 各项分析的显著条目数 ----

readr::write_csv(enrich_summary, file.path(output_dir, "enrichment_summary.csv"))
print(enrich_summary, n = Inf)

## 数据库来源与版本 ----

# 报告和 Methods 从这里读
writeLines(
  c(
    paste("KEGG source:", kegg_source),
    paste("msigdbr:", packageVersion("msigdbr")),
    paste0("MSigDB Hallmark: ", sp$hallmark, " (", msigdbr::msigdbr_collections(db_species = sp$msigdb_db)$db_version[1], ")"),
    paste("clusterProfiler:", packageVersion("clusterProfiler")),
    paste0(sp$orgdb, ": ", packageVersion(sp$orgdb))
  ),
  file.path(output_dir, "database_versions.txt")
)

log_msg("富集分析完成")
