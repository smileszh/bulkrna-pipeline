# 加载包 ---------------------------------------------------------------------

library(tidyverse)
source(file.path(Sys.getenv("BULKRNA_HOME", "code"), "workflow", "scripts", "utils.R"))

config <- read_config()
d <- design_info(config)
sp <- species_info(config$project$species)
suppressPackageStartupMessages(library(sp$orgdb, character.only = TRUE))
orgdb <- get(sp$orgdb)



# 导入数据 -------------------------------------------------------------------

counts_path <- config$input$counts_file
counts_delim <- if (grepl("\\.csv(\\.gz)?$", counts_path)) "," else "\t"
raw_counts <- readr::read_delim(counts_path, delim = counts_delim, show_col_types = FALSE)

# 基因长度矩阵（可选）：Salmon 等经 tximport 汇总后的平均转录本长度，格式与表达矩阵相同。
# 提供后差异分析用 DESeqDataSetFromTximport() 把长度作为偏移量放进模型
length_path <- config$input$gene_length_file
has_length <- !is.null(length_path) && nzchar(length_path)
raw_length <- if (has_length && file.exists(length_path)) {
  readr::read_delim(length_path, delim = if (grepl("\\.csv(\\.gz)?$", length_path)) "," else "\t", show_col_types = FALSE)
} else NULL

sample_info <- readr::read_csv(config$input$sample_info_file, show_col_types = FALSE)
if (!"sample" %in% colnames(sample_info)) stop("sample_info 缺少 sample 列")



# 设置结果导出路径 -----------------------------------------------------------

output_dir <- "results/01_Data_Check"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("work/objects", recursive = TRUE, showWarnings = FALSE)

checks <- tibble::tibble()



# 样本与实验设计检查 -----------------------------------------------------------

## 样本名匹配 ----

gene_ids <- as.character(raw_counts[[1]])
count_mat <- as.matrix(raw_counts[, -1])
rownames(count_mat) <- gene_ids

missing_in_counts <- setdiff(sample_info$sample, colnames(count_mat))
extra_in_counts <- setdiff(colnames(count_mat), sample_info$sample)

checks <- bind_rows(
  checks,
  new_check(
    "样本名匹配",
    if (length(missing_in_counts) > 0) "FAIL" else if (length(extra_in_counts) > 0) "WARN" else "PASS",
    paste0(
      "样本信息表 ", nrow(sample_info), " 个样本，表达矩阵 ", ncol(count_mat), " 列",
      if (length(missing_in_counts) > 0) paste0("；矩阵中缺少：", paste(missing_in_counts, collapse = ", ")) else "",
      if (length(extra_in_counts) > 0) paste0("；矩阵中多出且已舍弃：", paste(extra_in_counts, collapse = ", ")) else ""
    )
  )
)

# 表达矩阵按样本信息表的顺序重排，之后两者的样本顺序始终一致
count_mat <- count_mat[, intersect(sample_info$sample, colnames(count_mat)), drop = FALSE]

## 设计公式 ----

design_vars <- all.vars(as.formula(config$design$formula))
present_vars <- intersect(design_vars, colnames(sample_info))
formula_problem <- c(
  if (length(setdiff(design_vars, colnames(sample_info))) > 0) paste0("sample_info 缺少列：", paste(setdiff(design_vars, colnames(sample_info)), collapse = ", ")),
  if (!d$group %in% design_vars) paste0("分组列 ", d$group, " 不在设计公式中"),
  if (!is.null(d$batch) && !d$batch %in% design_vars) paste0("批次列 ", d$batch, " 不在设计公式中")
)

checks <- bind_rows(
  checks,
  new_check("设计公式", if (length(formula_problem) > 0) "FAIL" else "PASS", if (length(formula_problem) > 0) paste(formula_problem, collapse = "；") else config$design$formula)
)

## 分组恰好是对照组和处理组两组 ----

# 本流程只做两组比较。样本表里出现第三种取值时不猜测该怎么办，直接要求先把不参与比较的样本删掉。
# 组名会拼进文件名和 DESeq2 的系数名，只允许字母开头，由字母、数字、下划线和点组成
group_values <- if (d$group %in% colnames(sample_info)) unique(as.character(sample_info[[d$group]])) else character()
group_problem <- c(
  if (length(setdiff(d$levels, group_values)) > 0) paste0("分组列中找不到：", paste(setdiff(d$levels, group_values), collapse = ", ")),
  if (length(setdiff(group_values, d$levels)) > 0) paste0("分组列中还有其他取值：", paste(setdiff(group_values, d$levels), collapse = ", "), "；请从样本表中删去不参与比较的样本"),
  if (any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", d$levels))) "组名只能以字母开头，由字母、数字、下划线和点组成"
)

checks <- bind_rows(
  checks,
  new_check("两组比较", if (length(group_problem) > 0) "FAIL" else "PASS", if (length(group_problem) > 0) paste(group_problem, collapse = "；") else paste0(d$treatment, "（处理组）对 ", d$control, "（对照组）"))
)

## 连续型协变量 ----

# 连续型协变量必须在 config 中声明，否则会被当成分类变量，每个取值变成一个水平
continuous_vars <- unlist(config$design$continuous)
continuous_problem <- c(
  if (length(setdiff(continuous_vars, design_vars)) > 0) paste0("不在设计公式中：", paste(setdiff(continuous_vars, design_vars), collapse = ", ")),
  if (any(continuous_vars %in% c(d$group, d$batch))) "分组列或批次列不能声明为连续型",
  unlist(map(intersect(continuous_vars, present_vars), function(v) {
    x <- sample_info[[v]]
    if (!is.numeric(x)) paste0(v, " 不是数值列") else if (anyNA(x)) paste0(v, " 含缺失值") else if (sd(x) == 0) paste0(v, " 所有样本取值相同") else NULL
  }))
)

# 未声明、但看起来是连续变量的数值列：不同取值数达到样本数的一半
suspect_vars <- keep(setdiff(present_vars, c(continuous_vars, d$group, d$batch)), function(v) {
  is.numeric(sample_info[[v]]) && n_distinct(sample_info[[v]]) > 2 && n_distinct(sample_info[[v]]) >= nrow(sample_info) / 2
})

checks <- bind_rows(
  checks,
  new_check(
    "连续型协变量",
    if (length(continuous_problem) > 0) "FAIL" else if (length(suspect_vars) > 0) "WARN" else "PASS",
    if (length(continuous_problem) > 0) {
      paste(continuous_problem, collapse = "；")
    } else if (length(suspect_vars) > 0) {
      paste0(paste(suspect_vars, collapse = ", "), " 是数值列但未声明，将按分类变量处理；如为年龄、RIN 等连续变量，请写进 config 的 design$continuous")
    } else if (length(continuous_vars) > 0) {
      paste0("连续型：", paste(continuous_vars, collapse = ", "), "（已中心化、标准化）")
    } else {
      "设计变量均为分类变量"
    }
  )
)

## 每组生物学重复数 ----

group_sizes <- if (length(group_problem) == 0) table(factor(sample_info[[d$group]], levels = d$levels)) else integer()
min_n <- if (length(group_sizes) > 0) min(group_sizes) else 0

checks <- bind_rows(
  checks,
  new_check(
    "生物学重复数",
    if (min_n < 2) "FAIL" else if (min_n < 3) "WARN" else "PASS",
    if (length(group_sizes) == 0) {
      "分组有误，无法统计"
    } else {
      paste0(paste0(names(group_sizes), " ", group_sizes, " 个", collapse = "，"), if (min_n < 3) "；每组少于 3 个重复，差异分析的检验效能有限" else "")
    }
  )
)

## 设计矩阵满秩 ----

# 批次与分组完全混杂时设计矩阵不满秩，模型无法区分二者
design_ok <- length(formula_problem) == 0 && length(group_problem) == 0 && length(continuous_problem) == 0
if (design_ok) {
  design_matrix <- model.matrix(as.formula(config$design$formula), data = set_design_types(sample_info, config))
  full_rank <- qr(design_matrix)$rank == ncol(design_matrix)
  checks <- bind_rows(
    checks,
    new_check("设计矩阵满秩", if (full_rank) "PASS" else "FAIL", if (full_rank) paste0(ncol(design_matrix), " 个系数") else "设计矩阵不满秩：批次与分组可能完全混杂")
  )
} else {
  checks <- bind_rows(checks, new_check("设计矩阵满秩", "FAIL", "设计有误，无法构建设计矩阵"))
}



# 表达矩阵数值检查 -------------------------------------------------------------
# DESeq2 只接受原始整数 counts；TPM、FPKM 或标准化后的数据会导致结果错误

## 缺失值与负值 ----

n_na <- sum(is.na(count_mat))
n_neg <- sum(count_mat < 0, na.rm = TRUE)

checks <- bind_rows(
  checks,
  new_check("缺失值", if (n_na > 0) "FAIL" else "PASS", paste0(n_na, " 个 NA")),
  new_check("负值", if (n_neg > 0) "FAIL" else "PASS", paste0(n_neg, " 个负值"))
)

## 整数 counts 与 TPM 特征 ----

is_integer_counts <- all(abs(count_mat - round(count_mat)) < 1e-8, na.rm = TRUE)
col_sums <- colSums(count_mat, na.rm = TRUE)
looks_like_tpm <- all(abs(col_sums - 1e6) / 1e6 < 0.02)
allow_rounding <- isTRUE(config$input$allow_rounding)

# 提供了基因长度矩阵时，表达矩阵应是 tximport 的估计 counts（countsFromAbundance = "no"），带小数是正常的，
# 取整与 DESeqDataSetFromTximport() 的做法相同，不算问题
int_status <- case_when(
  looks_like_tpm ~ "FAIL",
  is_integer_counts ~ "PASS",
  has_length ~ "PASS",
  allow_rounding ~ "WARN",
  TRUE ~ "FAIL"
)
int_detail <- case_when(
  looks_like_tpm ~ "每个样本列和约为 1e6，疑似 TPM 或 CPM，不能用于 DESeq2",
  is_integer_counts ~ "全部为整数 counts",
  has_length ~ "tximport 估计 counts，已取整（与 DESeqDataSetFromTximport 相同）",
  allow_rounding ~ "存在非整数，已按配置四舍五入（如 RSEM expected count）",
  TRUE ~ "存在非整数，可能是标准化数据；如确认是 expected count，可在 config 中设 allow_rounding: true"
)
checks <- bind_rows(checks, new_check("原始整数 counts", int_status, int_detail))

if (!is_integer_counts && int_status != "FAIL") count_mat <- round(count_mat)

## 测序深度差异 ----

lib_ratio <- max(col_sums) / min(col_sums)
checks <- bind_rows(
  checks,
  new_check(
    "测序深度差异",
    if (lib_ratio > 3) "WARN" else "PASS",
    sprintf("文库大小 %.2f M ~ %.2f M，最大/最小 = %.1f 倍", min(col_sums) / 1e6, max(col_sums) / 1e6, lib_ratio)
  )
)



# 基因 ID 识别与注释 -----------------------------------------------------------

## ID 类型识别 ----

id_type <- config$input$gene_id_type
if (is.null(id_type) || id_type == "auto") {
  id_type <- case_when(
    mean(grepl("^ENS[A-Z]*G[0-9]+", gene_ids)) > 0.8 ~ "ENSEMBL",
    mean(grepl("^[0-9]+$", gene_ids)) > 0.8 ~ "ENTREZID",
    TRUE ~ "SYMBOL"
  )
}

# Ensembl ID 去掉版本号后缀（如 ENSG00000000003.15）。GENCODE 人类注释里拟常染色体区（PAR）在 Y 上的拷贝
# 写成 ENSG00000002586.20_PAR_Y，把 _PAR_Y 一并去掉，下面和 X 上的拷贝按同一个 ID 合并
clean_ensembl <- function(ids) sub("\\.[0-9]+$", "", sub("_PAR_Y$", "", ids))
is_par_y <- if (id_type == "ENSEMBL") grepl("_PAR_Y$", rownames(count_mat)) else rep(FALSE, nrow(count_mat))
if (id_type == "ENSEMBL") rownames(count_mat) <- clean_ensembl(rownames(count_mat))

## 重复 ID 合并 ----

# PAR_Y 拷贝的合并是预期内的，不算重复；其余重复 ID 报 WARN
n_par_y <- sum(is_par_y)
n_dup <- sum(duplicated(rownames(count_mat)[!is_par_y]))
if (anyDuplicated(rownames(count_mat))) count_mat <- rowsum(count_mat, group = rownames(count_mat), reorder = FALSE)

checks <- bind_rows(
  checks,
  new_check(
    "重复基因 ID",
    if (n_dup > 0) "WARN" else "PASS",
    paste0(
      n_dup, " 个重复 ID", if (n_dup > 0) "，已按 ID 求和合并" else "",
      if (n_par_y > 0) paste0("；另有 ", n_par_y, " 个 PAR_Y 拷贝已并入 X 染色体上的同名基因") else ""
    )
  )
)

## 基因长度矩阵 ----

# 行（基因）和列（样本）要与表达矩阵一一对应，长度必须为正数。ID 的清理与合并和表达矩阵相同，
# 合并后的长度取平均
length_mat <- NULL
if (has_length) {
  length_problem <- if (is.null(raw_length)) paste0("找不到文件 ", length_path) else {
    lm <- as.matrix(raw_length[, -1])
    ids <- as.character(raw_length[[1]])
    if (id_type == "ENSEMBL") ids <- clean_ensembl(ids)
    lm <- rowsum(lm, group = ids, reorder = FALSE) / as.vector(rowsum(rep(1, length(ids)), group = ids, reorder = FALSE))
    c(
      if (length(setdiff(colnames(count_mat), colnames(lm))) > 0) paste0("缺少样本：", paste(setdiff(colnames(count_mat), colnames(lm)), collapse = ", ")),
      if (length(setdiff(rownames(count_mat), rownames(lm))) > 0) paste0("缺少 ", length(setdiff(rownames(count_mat), rownames(lm))), " 个基因"),
      if (anyNA(lm) || any(lm <= 0, na.rm = TRUE)) "存在缺失值、0 或负值"
    )
  }
  if (length(length_problem) == 0) length_mat <- lm[rownames(count_mat), colnames(count_mat), drop = FALSE]
  checks <- bind_rows(
    checks,
    new_check(
      "基因长度矩阵",
      if (length(length_problem) > 0) "FAIL" else "PASS",
      if (length(length_problem) > 0) paste(length_problem, collapse = "；") else "与表达矩阵一致，差异分析中作为偏移量校正样本间的长度偏差"
    )
  )
}

## 注释到 SYMBOL / ENTREZID / ENSEMBL ----

# 一个 ID 对应多条注释时只保留第一条
anno_cols <- setdiff(c("SYMBOL", "ENTREZID", "ENSEMBL", "GENENAME", "GENETYPE"), id_type)
gene_anno <- suppressMessages(
  AnnotationDbi::select(orgdb, keys = rownames(count_mat), keytype = id_type, columns = anno_cols)
) %>%
  dplyr::distinct(.data[[id_type]], .keep_all = TRUE) %>%
  dplyr::rename(gene_id = all_of(id_type))

gene_anno <- tibble::tibble(gene_id = rownames(count_mat)) %>%
  dplyr::left_join(gene_anno, by = "gene_id") %>%
  dplyr::mutate(
    SYMBOL = if (id_type == "SYMBOL") gene_id else SYMBOL,
    ENTREZID = if (id_type == "ENTREZID") gene_id else ENTREZID,
    ENSEMBL = if (id_type == "ENSEMBL") gene_id else ENSEMBL
  ) %>%
  dplyr::select(gene_id, SYMBOL, ENTREZID, ENSEMBL, GENENAME, GENETYPE)

# 注释率按有 counts 的基因计算，避免大量全零基因拉低比例
expressed <- rowSums(count_mat) > 0
anno_rate <- mean(!is.na(gene_anno$GENENAME[expressed]))

checks <- bind_rows(
  checks,
  new_check(
    "基因注释率",
    if (anno_rate < 0.3) "FAIL" else if (anno_rate < 0.85) "WARN" else "PASS",
    sprintf("ID 类型 %s，%s 注释率 %.1f%%（有表达的基因）", id_type, sp$orgdb, anno_rate * 100)
  )
)

readr::write_csv(gene_anno, file.path(output_dir, "gene_annotation.csv"))



# 检查结果汇总与保存 -----------------------------------------------------------

## 数据概况表 ----

data_overview <- tibble::tibble(
  item = c("样本数", "基因数（输入）", "有表达的基因数", "基因 ID 类型", "物种"),
  value = c(ncol(count_mat), nrow(count_mat), sum(expressed), id_type, sp$label)
)
readr::write_csv(data_overview, file.path(output_dir, "data_overview.csv"))

## 检查项 ----

readr::write_csv(checks, file.path(output_dir, "checks.csv"))
print(checks, n = Inf)

## 清洗后的输入对象 ----

saveRDS(
  list(counts = count_mat, lengths = length_mat, sample_info = sample_info, gene_anno = gene_anno, id_type = id_type),
  "work/objects/01_input.rds"
)

if (any(checks$status == "FAIL")) {
  log_msg("数据检查存在 FAIL，流程停止。详见 ", file.path(output_dir, "checks.csv"))
  quit(status = 1)
}
log_msg("数据检查完成：", sum(checks$status == "PASS"), " PASS，", sum(checks$status == "WARN"), " WARN")
