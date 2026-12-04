# 运行环境校验 -----------------------------------------------------------------
# 检查流程需要的 R 包都能加载，并打印版本，由 setup_env.sh 调用

pkgs <- c(
  "tidyverse", "yaml", "rmarkdown", "knitr", "DT", "openxlsx", "sessioninfo",
  "ggrepel", "circlize", "ComplexHeatmap", "ggview",
  "DESeq2", "apeglm", "limma", "BiocParallel",
  "clusterProfiler", "enrichplot", "org.Hs.eg.db", "org.Mm.eg.db", "msigdbr"
)

status <- vapply(pkgs, function(p) {
  tryCatch({
    suppressPackageStartupMessages(loadNamespace(p))
    as.character(utils::packageVersion(p))
  }, error = function(e) NA_character_)
}, character(1))

cat("R", as.character(getRversion()), "\n")
cat(sprintf("%-16s %s\n", names(status), ifelse(is.na(status), "加载失败", status)), sep = "")
if (Sys.which("pandoc") == "") cat("pandoc 未找到\n")

if (any(is.na(status))) {
  cat("\n环境不完整：", paste(names(status)[is.na(status)], collapse = ", "), "\n")
  quit(status = 1)
}
cat("\n环境校验通过\n")
