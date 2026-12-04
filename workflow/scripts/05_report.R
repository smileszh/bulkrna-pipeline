# 加载包 ---------------------------------------------------------------------

library(tidyverse)
source(file.path(Sys.getenv("BULKRNA_HOME", "code"), "workflow", "scripts", "utils.R"))

config <- read_config()
d <- design_info(config)



# 设置结果导出路径 -----------------------------------------------------------

info_dir <- "results/00_Project_Info"
dir.create(info_dir, recursive = TRUE, showWarnings = FALSE)



# 生成报告前的把关 -------------------------------------------------------------
# 最终报告只在一切正常时生成：没有未确认的问题，前面各阶段的结果文件齐全。
# 否则把原因写进 results/report_blocked.txt，并删除旧报告，避免把过期的报告当成最终结果

any_enrich <- any(map_lgl(c("run_go", "run_kegg", "run_gsea_hallmark"), ~ isTRUE(config$enrichment[[.x]])))
required_files <- c(
  "01_Data_Check/checks.csv",
  "02_Sample_QC/sample_qc_metrics.csv",
  "02_Sample_QC/label_consistency.csv",
  "02_Sample_QC/pca.png",
  "02_Sample_QC/sample_correlation_heatmap.png",
  "03_DEG/DEG_summary.csv",
  file.path("03_DEG", paste0(d$name, c("_all_genes.csv", "_DEG.csv", "_volcano.png", "_MA.png"))),
  if (any_enrich) "04_Enrichment/enrichment_summary.csv"
)
missing_files <- required_files[!file.exists(file.path("results", required_files))]

issues <- collect_issues(config)
pending <- issues %>% dplyr::filter(!resolved)

if (nrow(pending) > 0 || length(missing_files) > 0) {
  blocked <- c(
    "未生成最终报告，原因如下。",
    if (nrow(pending) > 0) c(
      "", "需要核实的问题：", format_issues(pending),
      "", "处理办法：",
      "  - 数据检查 FAIL：修正输入数据或配置后，从 check 阶段重新运行。",
      "  - 数据检查 WARN：核实可以接受的，把检查项名称写进 config.yaml 的 review.confirmed_checks。",
      "  - 离群或标签不一致的样本：对照实验记录核实。标签有误的，改正 sample_info.csv 后从 check 阶段重新运行；",
      "    决定剔除的，从 sample_info.csv 中删除后重新运行；核实无误决定保留的，把样本名写进 review.confirmed_samples。"
    ),
    if (length(missing_files) > 0) c(
      "", "缺少结果文件（对应阶段没有运行或运行失败，见 work/logs/）：", paste0("  - results/", missing_files)
    )
  )
  writeLines(blocked, "results/report_blocked.txt")
  unlink("results/index.html")
  message(paste(blocked, collapse = "\n"))
  quit(status = 1)
}
unlink("results/report_blocked.txt")



# 项目信息归档 -----------------------------------------------------------------
# 把本次运行的配置、样本表、解读和软件版本放进结果文件夹，保证结果可追溯

file.copy("config.yaml", file.path(info_dir, "config.yaml"), overwrite = TRUE)
file.copy(config$input$sample_info_file, file.path(info_dir, "sample_info.csv"), overwrite = TRUE)

# 解读写在项目根目录的 interpretation.md，有就带进报告
if (file.exists("interpretation.md")) {
  file.copy("interpretation.md", file.path(info_dir, "interpretation.md"), overwrite = TRUE)
}

# 先加载分析用到的包，session_info 才会记下它们的版本
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(clusterProfiler)
  library(msigdbr)
})
writeLines(capture.output(sessioninfo::session_info()), file.path(info_dir, "session_info.txt"))



# 渲染 HTML 报告 ---------------------------------------------------------------

# 报告不内嵌图片，图片和表格以相对路径链接到各结果子文件夹；依赖的 JS/CSS 放在 results/src。
# rmarkdown 把 lib_dir 放在 Rmd 所在目录，所以先把模板复制进 results/ 再渲染，
# 这样 src/ 与 index.html 同级，整个 results 文件夹可以单独拷走查看。
# style.css 在渲染时被编进 src 里的 bootstrap 样式，渲染完模板和它都可以删掉
render_env <- new.env()
render_env$cfg <- config
render_env$d <- d
render_env$issues <- issues

unlink("results/src", recursive = TRUE)
file.copy(file.path(pipeline_dir, "workflow", "report", c("report.Rmd", "style.css")), "results", overwrite = TRUE)

rmarkdown::render(
  "results/report.Rmd",
  output_file = "index.html",
  output_dir = "results",
  knit_root_dir = getwd(),
  intermediates_dir = tempdir(),
  envir = render_env,
  quiet = TRUE
)

unlink(c("results/report.Rmd", "results/style.css"))

log_msg("报告已生成：results/index.html")
