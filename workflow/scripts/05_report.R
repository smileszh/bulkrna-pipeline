# 加载包 ----

library(tidyverse)
source(file.path(Sys.getenv("BULKRNA_HOME", "code"), "workflow", "scripts", "utils.R"))

config <- yaml::read_yaml("config.yaml")
d <- design_info(config)



# 设置结果导出路径 ----

info_dir <- "results/00_Project_Info"
dir.create(info_dir, recursive = TRUE, showWarnings = FALSE)



# 生成报告前的把关 ----
# 最终报告只在数据检查没有 FAIL、前面各阶段的结果文件齐全时生成。
# 数据检查的 WARN、离群和标签不一致的样本不拦截，报告里列出来，看完报告再决定要不要重新分析。
# 否则把原因写进 results/report_blocked.txt，并删除旧报告，避免把过期的报告当成最终结果

## 数据检查里的 FAIL ----

stopifnot("找不到 results/01_Data_Check/checks.csv，请先运行 check 阶段" = file.exists("results/01_Data_Check/checks.csv"))
checks <- readr::read_csv("results/01_Data_Check/checks.csv", show_col_types = FALSE)
failed_checks <- checks %>% dplyr::filter(status == "FAIL")

## 各阶段必需的结果文件 ----

any_enrich <- any(unlist(config$enrichment[c("run_go", "run_kegg", "run_gsea_hallmark")]))
required_files <- c(
  "02_Sample_QC/sample_qc_metrics.csv",
  "02_Sample_QC/label_consistency.csv",
  "02_Sample_QC/pca.png",
  "02_Sample_QC/sample_correlation_heatmap.png",
  "03_DEG/DEG_summary.csv",
  file.path("03_DEG", paste0(d$name, c("_all_genes.csv", "_DEG.csv", "_volcano.png", "_MA.png"))),
  if (any_enrich) "04_Enrichment/enrichment_summary.csv"
)
missing_files <- required_files[!file.exists(file.path("results", required_files))]

## 有问题时写明原因并停下 ----

if (nrow(failed_checks) > 0 || length(missing_files) > 0) {
  blocked <- c(
    "未生成最终报告，原因如下。",
    if (nrow(failed_checks) > 0) c(
      "", "数据检查未通过：", paste0("  - [数据检查 FAIL] ", failed_checks$check, "：", failed_checks$detail),
      "", "修正输入数据或配置后，从 check 阶段重新运行。"
    ),
    if (length(missing_files) > 0) c(
      "", "缺少结果文件（对应阶段没有运行或运行失败，见 work/logs/）：", paste0("  - results/", missing_files)
    )
  )
  writeLines(blocked, "results/report_blocked.txt")
  unlink("results/index.html")
  stop(paste(blocked, collapse = "\n"))
}
unlink("results/report_blocked.txt")



# 需要在报告里标出的问题 ----
# 数据检查的 WARN、离群样本、标签不一致的样本，整理成一张表传给报告

qc_metrics <- readr::read_csv("results/02_Sample_QC/sample_qc_metrics.csv", show_col_types = FALSE)
label_check <- readr::read_csv("results/02_Sample_QC/label_consistency.csv", show_col_types = FALSE)
issues <- collect_issues(checks, qc_metrics, label_check)



# 项目信息归档 ----
# 把本次运行的配置、样本表和软件版本放进结果文件夹，保证结果可追溯

## 配置和样本表 ----

file.copy("config.yaml", file.path(info_dir, "config.yaml"), overwrite = TRUE)
file.copy(config$input$sample_info_file, file.path(info_dir, "sample_info.csv"), overwrite = TRUE)

## R 和各包的版本 ----

# 先加载分析用到的包，session_info 才会记下它们的版本
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(clusterProfiler)
  library(msigdbr)
})
writeLines(capture.output(sessioninfo::session_info()), file.path(info_dir, "session_info.txt"))



# 渲染 HTML 报告 ----
# 报告不内嵌图片，图片和表格以相对路径链接到各结果子文件夹；依赖的 JS/CSS 放在 results/src

## 传给报告模板的对象 ----

render_env <- new.env()
render_env$cfg <- config
render_env$d <- d
render_env$issues <- issues

## 把模板复制进 results ----

# rmarkdown 把 lib_dir 放在 Rmd 所在目录，所以先把模板复制进 results/ 再渲染，
# 这样 src/ 与 index.html 同级，整个 results 文件夹可以单独拷走查看
unlink("results/src", recursive = TRUE)
file.copy(file.path(pipeline_dir, "workflow", "report", c("report.Rmd", "style.css")), "results", overwrite = TRUE)

## rmarkdown::render ----

rmarkdown::render(
  "results/report.Rmd",
  output_file = "index.html",
  output_dir = "results",
  knit_root_dir = getwd(),
  intermediates_dir = tempdir(),
  envir = render_env,
  quiet = TRUE
)

## 删掉复制进来的模板 ----

# style.css 在渲染时已经被编进 src 里的 bootstrap 样式
unlink(c("results/report.Rmd", "results/style.css"))

log_msg("报告已生成：results/index.html")
