# bulkrna-pipeline 公共函数 ----------------------------------------------------
# 各步骤脚本开头 source 本文件。只放被多个脚本重复调用的小函数。


# 流程代码的位置 ---------------------------------------------------------------

# 每个项目自带一份流程代码，放在项目的 code/ 下。run_pipeline.sh 运行时通过环境变量 BULKRNA_HOME 给出它的位置；
# 在 RStudio 里逐段运行时没有这个变量，把工作目录设为项目目录，就按默认的 code/ 找
pipeline_dir <- Sys.getenv("BULKRNA_HOME", "code")


# 命令行运行时关闭 ggview 预览 -------------------------------------------------

# 脚本里的 ;p 在 RStudio 中会打开 ggview 预览；用 Rscript 批量运行时没有 RStudio，
# 打印会报错 "RStudio not running"，所以非交互模式下把打印改为不输出。保存不受影响
if (!interactive() && requireNamespace("ggview", quietly = TRUE)) {
  registerS3method("print", "ggview", function(x, ...) invisible(x), envir = asNamespace("ggview"))
  registerS3method("plot", "ggview", function(x, ...) invisible(x), envir = asNamespace("ggview"))
}



# 读取项目配置 -----------------------------------------------------------------

read_config <- function(path = "config.yaml") {
  if (!file.exists(path)) stop("找不到配置文件 ", path, "，请在项目根目录运行")
  yaml::read_yaml(path)
}



# 报告配色 ---------------------------------------------------------------------

# 取自 apple-tokens.css 的浅色部分（70_软件开发/apple-web-style/），与 report/style.css 一致。
# up / down 是发散色阶的两端；gray / green 是两组的颜色（靛蓝试过，和热图的低值蓝太接近）；seq_* 是单色蓝连续色阶（浅 → 深）
report_palette <- list(
  label = "#000000", label_2 = "#6C6C70",
  grid = "#EBEBEC", axis = "#C6C6C8", fill = "#F2F2F7",
  up = "#E31125", down = "#0479E3", mid = "#E5E5EA", ns = "#D1D1D6",
  gray = "#8E8E93", green = "#008932",
  seq_light = "#ACD1FF", seq_dark = "#024789"
)



# 两组比较的设计信息 -----------------------------------------------------------

# 本流程只做“处理组 对 对照组”一个比较。把配置里和分组有关的内容整理成一个列表，
# 各脚本统一从这里取，避免同一个名字在不同脚本里拼法不一致
#   group      分组列的列名            control / treatment   对照组、处理组在该列中的取值
#   batch      批次或配对列的列名，没有则为 NULL
#   levels     因子水平，对照组在前    name   比较名，如 "Dex_vs_Untreated"，用于文件名
#   label      比较的显示名，如 "Dex vs Untreated"    colors   两组的颜色，对照组灰、处理组绿（红、蓝留给上调、下调）
design_info <- function(config) {
  d <- config$design
  list(
    group = d$group_column,
    control = d$control,
    treatment = d$treatment,
    batch = d$batch_column,
    levels = c(d$control, d$treatment),
    name = paste0(d$treatment, "_vs_", d$control),
    label = paste(d$treatment, "vs", d$control),
    colors = setNames(c(report_palette$gray, report_palette$green), c(d$control, d$treatment))
  )
}

# 上调、下调、不显著三类基因的颜色，火山图、MA 图、富集图和报告首屏共用。
# 红、蓝在全部图里只表示变化方向（高 / 低），分组不用这两种颜色
regulation_colors <- c(Up = report_palette$up, Down = report_palette$down, NS = report_palette$ns)



# 绘图主题 ---------------------------------------------------------------------

# 所有 ggplot 图共用，与报告网页的 style.css 同一套 Apple 浅色配色。
# 浅灰网格、无边框，文字为黑色和次要灰；base_size 11 在报告里约合 13–15px
theme_report <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(color = report_palette$label),
      axis.text = element_text(color = report_palette$label_2, size = rel(0.9)),
      axis.title = element_text(color = report_palette$label, size = rel(0.95)),
      axis.line = element_line(color = report_palette$axis, linewidth = 0.3),
      axis.ticks = element_line(color = report_palette$axis, linewidth = 0.3),
      panel.grid.major = element_line(color = report_palette$grid, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = rel(1.05), margin = margin(b = 6)),
      plot.title.position = "plot",
      legend.title = element_text(size = rel(0.9)),
      legend.text = element_text(color = report_palette$label_2, size = rel(0.9)),
      strip.background = element_rect(fill = report_palette$fill, color = NA),
      strip.text = element_text(color = report_palette$label, face = "bold", margin = margin(3, 3, 3, 3)),
      plot.background = element_rect(fill = "white", color = NA)
    )
}



# 设计变量的类型 ---------------------------------------------------------------

# 设计公式里的变量默认都是分类变量，转为因子；config 的 design$continuous 中列出的
# 是连续型协变量（年龄、RIN 等），保持数值并做中心化与标准化，避免数值过大影响 GLM 拟合。
# 数值编码的批次（1、2、3）不写进 continuous，就会按分类变量处理。
# 分组列的因子水平固定为“对照组在前”
set_design_types <- function(sample_info, config) {
  d <- design_info(config)
  design_vars <- intersect(all.vars(as.formula(config$design$formula)), colnames(sample_info))
  continuous_vars <- unlist(config$design$continuous)
  for (v in design_vars) {
    sample_info[[v]] <- if (v %in% continuous_vars) {
      as.numeric(scale(as.numeric(sample_info[[v]])))
    } else if (v == d$group) {
      factor(sample_info[[v]], levels = d$levels)
    } else {
      as.factor(sample_info[[v]])
    }
  }
  sample_info
}



# 物种对应的注释包与数据库代码 -------------------------------------------------

# msigdb_db / hallmark：MSigDB 从 2022.1 起分人类（HS）和小鼠（MM）两部分，小鼠直接用原生的 MH 集合，不再从人类映射

species_info <- function(species) {
  switch(
    species,
    human = list(orgdb = "org.Hs.eg.db", kegg = "hsa", msigdb = "human", msigdb_db = "HS", hallmark = "H", label = "人"),
    mouse = list(orgdb = "org.Mm.eg.db", kegg = "mmu", msigdb = "mouse", msigdb_db = "MM", hallmark = "MH", label = "小鼠"),
    stop("暂不支持的物种：", species, "（目前支持 human / mouse）")
  )
}



# 日志输出 ---------------------------------------------------------------------

log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}



# 检查项记录 -------------------------------------------------------------------

# 检查结果统一为 check / status(PASS/WARN/FAIL) / detail 三列，供把关和报告读取
new_check <- function(check, status, detail) {
  tibble::tibble(check = check, status = status, detail = detail)
}



# 待处理问题汇总 ---------------------------------------------------------------

# 把数据检查的 FAIL / WARN、离群样本、标签不一致样本整理成一张表，供 QC 结束时提示和生成报告前把关。
# WARN 需要人工核实，核实后在 config 的 review 中确认；FAIL 不能确认，只能修正数据。
# 离群和标签不一致的样本只做标记、不阻断：分组在实验前就定了，样本一律保留，看完报告再决定要不要重新分析。
# 所以样本这两类的 resolved 恒为 TRUE。resolved = TRUE 表示不需要再处理，全部 resolved 才会生成最终报告
collect_issues <- function(config, res_dir = "results") {
  confirmed_checks <- unlist(config$review$confirmed_checks)
  read_if <- function(path) {
    path <- file.path(res_dir, path)
    if (file.exists(path)) readr::read_csv(path, show_col_types = FALSE) else NULL
  }
  issues <- tibble::tibble(source = character(), item = character(), detail = character(), resolved = logical())

  checks <- read_if("01_Data_Check/checks.csv")
  bad_checks <- if (is.null(checks)) NULL else checks[checks$status != "PASS", ]
  if (!is.null(bad_checks) && nrow(bad_checks) > 0) {
    issues <- dplyr::bind_rows(issues, tibble::tibble(
      source = paste("数据检查", bad_checks$status),
      item = bad_checks$check,
      detail = bad_checks$detail,
      resolved = bad_checks$status == "WARN" & bad_checks$check %in% confirmed_checks
    ))
  }

  qc_metrics <- read_if("02_Sample_QC/sample_qc_metrics.csv")
  outliers <- if (is.null(qc_metrics)) NULL else qc_metrics[qc_metrics$outlier_flag, ]
  if (!is.null(outliers) && nrow(outliers) > 0) {
    issues <- dplyr::bind_rows(issues, tibble::tibble(
      source = "离群样本",
      item = outliers$sample,
      detail = paste0("与其他样本相关系数的中位数为 ", round(outliers$median_correlation, 4)),
      resolved = TRUE
    ))
  }

  label_check <- read_if("02_Sample_QC/label_consistency.csv")
  mislabeled <- if (is.null(label_check)) NULL else label_check[label_check$label_flag, ]
  if (!is.null(mislabeled) && nrow(mislabeled) > 0) {
    issues <- dplyr::bind_rows(issues, tibble::tibble(
      source = "分组标签不一致",
      item = mislabeled$sample,
      detail = paste0("标为 ", mislabeled$group, "，表达谱更接近 ", mislabeled$other_group, "（距离比 ", mislabeled$distance_ratio, "）"),
      resolved = TRUE
    ))
  }
  issues
}

# 把问题表写成给人看的文字，每个问题一行
format_issues <- function(issues) {
  if (nrow(issues) == 0) return(character())
  paste0("  - [", issues$source, "] ", issues$item, "：", issues$detail)
}



# 图形保存（ggview 无法处理的图） ------------------------------------------------

# 用于 ComplexHeatmap 等非 ggplot 对象，同名输出 PDF 和 PNG，尺寸单位为 cm
save_base_plot <- function(draw_fun, file_stem, width, height) {
  pdf(paste0(file_stem, ".pdf"), width = width / 2.54, height = height / 2.54)
  draw_fun()
  dev.off()
  png(paste0(file_stem, ".png"), width = width, height = height, units = "cm", res = 300)
  draw_fun()
  dev.off()
  invisible(file_stem)
}
