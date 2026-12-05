# 加载包 ---------------------------------------------------------------------

library(tidyverse)
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
})
source(file.path(Sys.getenv("BULKRNA_HOME", "code"), "workflow", "scripts", "utils.R"))

config <- read_config()
d <- design_info(config)
set.seed(config$runtime$seed)
sp <- species_info(config$project$species)
suppressPackageStartupMessages(library(sp$orgdb, character.only = TRUE))
orgdb <- get(sp$orgdb)



# 导入数据 -------------------------------------------------------------------

deg_table <- readRDS("work/objects/03_deg_table.rds")



# 设置结果导出路径 -----------------------------------------------------------

output_dir <- "results/04_Enrichment"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)



# 富集参数与基因列表 -------------------------------------------------------------

enr <- config$enrichment
padj_cut <- enr$padj_cutoff
simplify_go <- enr$simplify_go %||% TRUE

# ORA 的背景 = 本次比较中通过独立过滤、得到 padj 的基因，而不是全基因组
universe <- deg_table %>% dplyr::filter(!is.na(padj), !is.na(ENTREZID)) %>% dplyr::pull(ENTREZID) %>% unique()
gene_sets <- list(
  Up = deg_table %>% dplyr::filter(regulation == "Up", !is.na(ENTREZID)) %>% dplyr::pull(ENTREZID) %>% unique(),
  Down = deg_table %>% dplyr::filter(regulation == "Down", !is.na(ENTREZID)) %>% dplyr::pull(ENTREZID) %>% unique()
)

enrich_summary <- tibble::tibble()



# 富集结果的保存与气泡图 ---------------------------------------------------------

# ORA 结果保存为 CSV，并对显著条目画气泡图；GO 三个本体和 KEGG 的上调、下调都要调用，所以写成函数。
# 返回显著条目数；基因数不足 5 个没有做富集时 ora 为 NULL，返回 NA
save_ora <- function(ora, out_dir, file_stem, title, simplify = FALSE) {
  if (is.null(ora)) return(NA_integer_)
  readr::write_csv(as_tibble(ora@result), file.path(out_dir, paste0(file_stem, ".csv")))
  n_sig <- sum(ora@result$p.adjust < padj_cut)
  if (n_sig == 0) return(0L)

  ora@result <- ora@result %>% dplyr::filter(p.adjust < padj_cut)
  # GO 条目之间有层级关系，显著的条目里常有一串近义词。按语义相似度合并，每簇只留 p.adjust 最小的一条；
  # 只影响气泡图和 _simplified.csv，完整结果仍在上面保存的 csv 里
  if (simplify) {
    ora <- clusterProfiler::simplify(ora, cutoff = enr$simplify_cutoff %||% 0.7, by = "p.adjust", select_fun = min)
    readr::write_csv(as_tibble(ora@result), file.path(out_dir, paste0(file_stem, "_simplified.csv")))
  }

  # 通路名较长：限制每行字符数、缩小字号，并按条目数加高画布，避免相邻条目的文字重叠
  n_show <- min(15, nrow(ora@result))
  p <- dotplot(ora, showCategory = n_show, label_format = 45) +
    ggtitle(title) +
    # 颜色表示 p.adjust：用单色蓝连续色阶（越深越显著），不用红蓝，红蓝在全部图里只表示上调、下调
    scale_fill_gradient(low = report_palette$seq_dark, high = report_palette$seq_light) +
    theme_report() +
    theme(
      plot.title = element_text(size = 12, face = "bold"),
      axis.text.y = element_text(size = 9, lineheight = 0.85)
    ) +
    ggview::canvas(18, max(8, 0.95 * n_show + 4), "cm")
  ggview::save_ggplot(p, file.path(out_dir, paste0(file_stem, "_dotplot.pdf")))
  ggview::save_ggplot(p, file.path(out_dir, paste0(file_stem, "_dotplot.png")))
  n_sig
}



# GO 过表达分析（BP / CC / MF，上调、下调分开） -----------------------------------

if (isTRUE(enr$run_go)) {
  log_msg("GO 富集")
  go_dir <- file.path(output_dir, "GO")
  dir.create(go_dir, showWarnings = FALSE)

  for (direction in names(gene_sets)) {
    for (ont in c("BP", "CC", "MF")) {
      ego <- if (length(gene_sets[[direction]]) >= 5) {
        enrichGO(
          gene = gene_sets[[direction]],
          universe = universe,
          OrgDb = orgdb,
          keyType = "ENTREZID",
          ont = ont,
          pvalueCutoff = 1,
          qvalueCutoff = 1,
          minGSSize = enr$min_gs_size,
          maxGSSize = enr$max_gs_size,
          readable = TRUE
        )
      } else NULL
      n_sig <- save_ora(
        ego, go_dir,
        file_stem = paste0(d$name, "_GO_", ont, "_", direction),
        title = paste0(d$label, " | ", direction, "-regulated genes | GO ", ont),
        simplify = simplify_go
      )
      enrich_summary <- bind_rows(
        enrich_summary,
        tibble::tibble(analysis = paste0("GO_", ont), direction = direction, n_genes = length(gene_sets[[direction]]), n_significant = n_sig)
      )
    }
  }
}



# KEGG 过表达分析（上调、下调分开） ----------------------------------------------

kegg_source <- NA_character_
if (isTRUE(enr$run_kegg)) {
  log_msg("KEGG 富集")
  kegg_dir <- file.path(output_dir, "KEGG")
  dir.create(kegg_dir, showWarnings = FALSE)

  ## 通路数据：在线读取，结果缓存在项目里 ----

  # 第一次运行时从 KEGG REST API 下载，存进 work/objects/，以后重跑同一项目都用这份缓存，保证前后结果一致；
  # 想换成最新的 KEGG，删掉缓存文件再运行。服务器访问 KEGG 较慢，默认 60 秒超时不够。
  # 读取失败且没有缓存时跳过 KEGG，不换用其他来源（MSigDB 的 KEGG Legacy 是冻结的旧版，且只有人类版）
  kegg_cache <- file.path("work/objects", paste0("kegg_", sp$kegg, ".rds"))
  kegg_data <- if (file.exists(kegg_cache)) {
    readRDS(kegg_cache)
  } else {
    options(timeout = 600)
    tryCatch(
      {
        kd <- clusterProfiler::download_KEGG(sp$kegg)
        kd <- list(
          t2g = kd$KEGGPATHID2EXTID %>% purrr::set_names(c("term", "gene")),
          t2n = kd$KEGGPATHID2NAME %>% purrr::set_names(c("term", "name")),
          accessed = format(Sys.Date())
        )
        saveRDS(kd, kegg_cache)
        kd
      },
      error = function(e) {
        log_msg("在线读取 KEGG 失败，跳过 KEGG 富集：", conditionMessage(e))
        NULL
      }
    )
  }
  kegg_source <- if (is.null(kegg_data)) "not run (KEGG REST API unavailable)" else paste("KEGG REST API, accessed", kegg_data$accessed)

  ## 富集 ----

  for (direction in names(gene_sets)) {
    if (is.null(kegg_data)) {
      enrich_summary <- bind_rows(enrich_summary, tibble::tibble(analysis = "KEGG", direction = direction, n_genes = length(gene_sets[[direction]]), n_significant = NA_integer_))
      next
    }
    ekegg <- if (length(gene_sets[[direction]]) >= 5) {
      enricher(
        gene = gene_sets[[direction]],
        universe = universe,
        TERM2GENE = kegg_data$t2g,
        TERM2NAME = kegg_data$t2n,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = enr$min_gs_size,
        maxGSSize = enr$max_gs_size
      ) %>% setReadable(OrgDb = orgdb, keyType = "ENTREZID")
    } else NULL
    n_sig <- save_ora(
      ekegg, kegg_dir,
      file_stem = paste0(d$name, "_KEGG_", direction),
      title = paste0(d$label, " | ", direction, "-regulated genes | KEGG")
    )
    enrich_summary <- bind_rows(
      enrich_summary,
      tibble::tibble(analysis = "KEGG", direction = direction, n_genes = length(gene_sets[[direction]]), n_significant = n_sig)
    )
  }
}



# Hallmark GSEA ----------------------------------------------------------------
# 不设差异阈值：全部检验过的基因按 DESeq2 的 Wald 统计量（未收缩）排序

if (isTRUE(enr$run_gsea_hallmark)) {
  log_msg("Hallmark GSEA")
  gsea_dir <- file.path(output_dir, "GSEA_Hallmark")
  dir.create(gsea_dir, showWarnings = FALSE)

  ## 基因集与排序列表 ----

  # 人类用 MSigDB 的 H，小鼠用 MSigDB 小鼠库原生的 MH（db_species = "MM"），不再从人类同源映射
  hallmark <- msigdbr::msigdbr(db_species = sp$msigdb_db, species = sp$msigdb, collection = sp$hallmark) %>%
    dplyr::transmute(term = gs_name, gene = as.character(ncbi_gene)) %>%
    dplyr::distinct()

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

  if (nrow(gsea_sig) > 0) {

    ## 显著基因集的 NES 条形图 ----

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

    ## 最显著三个基因集的富集曲线 ----

    for (term in head(gsea_sig$ID, 3)) {
      p_curve <- gseaplot2(gsea_res, geneSetID = term, title = term)
      # gseaplot2 返回拼接对象，不支持 ggview，改用图形设备保存
      save_base_plot(function() print(p_curve), file.path(gsea_dir, paste0(d$name, "_curve_", term)), 16, 12)
    }
  }

  enrich_summary <- bind_rows(
    enrich_summary,
    tibble::tibble(analysis = "GSEA_Hallmark", direction = "Both", n_genes = length(gene_rank), n_significant = nrow(gsea_sig))
  )
}



# 富集结果汇总 -----------------------------------------------------------------

readr::write_csv(enrich_summary, file.path(output_dir, "enrichment_summary.csv"))

# 数据库来源与版本，报告和 Methods 从这里读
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

print(enrich_summary, n = Inf)
log_msg("富集分析完成")
