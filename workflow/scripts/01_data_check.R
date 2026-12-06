# 加载包 ----

library(tidyverse)
source(file.path(Sys.getenv("BULKRNA_HOME", "code"), "workflow", "scripts", "utils.R"))



# 读取配置并核对前提 ----
# 全流程对配置和输入文件的要求集中在这里核对，后面各阶段直接使用，不再重复判断。
# 这里不满足时直接报错，报错信息就是原因

## 配置文件 ----

stopifnot("找不到 config.yaml：在项目文件夹里运行，或在 RStudio 里把工作目录设为项目文件夹" = file.exists("config.yaml"))
config <- yaml::read_yaml("config.yaml")

## 配置字段是否齐全 ----

# 与模板逐个字段对照。旧版本留下的 config.yaml 缺字段时，在这里列出缺的是哪几个
template <- yaml::read_yaml(file.path(pipeline_dir, "workflow", "config_template.yaml"))
template_fields <- unlist(map(names(template), ~ paste0(.x, "$", names(template[[.x]]))))
config_fields <- unlist(map(names(config), ~ paste0(.x, "$", names(config[[.x]]))))
missing_fields <- setdiff(template_fields, config_fields)
if (length(missing_fields) > 0) stop("config.yaml 缺少字段：", paste(missing_fields, collapse = ", "), "。对照 code/workflow/config_template.yaml 补上")

## 配置取值与输入文件 ----

d <- design_info(config)
length_path <- config$input$gene_length_file
has_length <- !is.null(length_path) && nzchar(length_path)

stopifnot(
  "config 的 input$gene_id_type 只能是 auto、ENSEMBL、ENTREZID 或 SYMBOL" = config$input$gene_id_type %in% c("auto", "ENSEMBL", "ENTREZID", "SYMBOL"),
  "config 的 deg$lfc_for_threshold 只能是 shrunk 或 mle" = config$deg$lfc_for_threshold %in% c("shrunk", "mle"),
  "找不到表达矩阵：检查 config 的 input$counts_file" = file.exists(config$input$counts_file),
  "找不到样本信息表：检查 config 的 input$sample_info_file" = file.exists(config$input$sample_info_file),
  "找不到基因长度矩阵：检查 config 的 input$gene_length_file，不用时填 null" = !has_length || file.exists(length_path)
)

## 物种注释包 ----

sp <- species_info(config$project$species)
suppressPackageStartupMessages(library(sp$orgdb, character.only = TRUE))
orgdb <- get(sp$orgdb)



# 导入数据 ----

## 表达矩阵 ----

# 文件名以 .csv 结尾按逗号读，其余按制表符读
counts_delim <- if (grepl("\\.csv(\\.gz)?$", config$input$counts_file)) "," else "\t"
raw_counts <- readr::read_delim(config$input$counts_file, delim = counts_delim, show_col_types = FALSE)

gene_ids <- as.character(raw_counts[[1]])
count_mat <- as.matrix(raw_counts[, -1])
rownames(count_mat) <- gene_ids

## 样本信息表 ----

sample_info <- readr::read_csv(config$input$sample_info_file, show_col_types = FALSE)

stopifnot(
  "样本信息表缺少 sample 列" = "sample" %in% colnames(sample_info),
  "样本信息表里没有 config 的 design$group_column 指定的分组列" = d$group %in% colnames(sample_info),
  "样本信息表里没有 config 的 design$batch_column 指定的列；没有批次时填 null" = is.null(d$batch) || d$batch %in% colnames(sample_info)
)



# 设置结果导出路径 ----

output_dir <- "results/01_Data_Check"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("work/objects", recursive = TRUE, showWarnings = FALSE)



# 样本与实验设计检查 ----
# 每项检查记一行：PASS 通过，WARN 只是提示，FAIL 表示数据或配置有错、必须改正

checks <- list()

## 样本名匹配 ----

missing_in_counts <- setdiff(sample_info$sample, colnames(count_mat))
extra_in_counts <- setdiff(colnames(count_mat), sample_info$sample)

checks$sample_names <- new_check(
  "样本名匹配",
  if (length(missing_in_counts) > 0) "FAIL" else if (length(extra_in_counts) > 0) "WARN" else "PASS",
  paste0(
    "样本信息表 ", nrow(sample_info), " 个样本，表达矩阵 ", ncol(count_mat), " 列",
    if (length(missing_in_counts) > 0) paste0("；矩阵中缺少：", paste(missing_in_counts, collapse = ", ")) else "",
    if (length(extra_in_counts) > 0) paste0("；矩阵中多出且已舍弃：", paste(extra_in_counts, collapse = ", ")) else ""
  )
)

## 设计公式 ----

design_formula <- as.formula(config$design$formula)
design_vars <- all.vars(design_formula)
missing_vars <- setdiff(design_vars, colnames(sample_info))
formula_problem <- c(
  if (length(missing_vars) > 0) paste0("sample_info 缺少列：", paste(missing_vars, collapse = ", ")),
  if (!d$group %in% design_vars) paste0("分组列 ", d$group, " 不在设计公式中"),
  if (!is.null(d$batch) && !d$batch %in% design_vars) paste0("批次列 ", d$batch, " 不在设计公式中")
)

checks$formula <- new_check(
  "设计公式",
  if (length(formula_problem) > 0) "FAIL" else "PASS",
  if (length(formula_problem) > 0) paste(formula_problem, collapse = "；") else config$design$formula
)

## 分组恰好是对照组和处理组两组 ----

# 本流程只做两组比较。样本表里出现第三种取值时不猜测该怎么办，直接要求先把不参与比较的样本删掉。
# 组名会拼进文件名和 DESeq2 的系数名，只允许字母开头，由字母、数字、下划线和点组成
group_values <- unique(as.character(sample_info[[d$group]]))
group_problem <- c(
  if (length(setdiff(d$levels, group_values)) > 0) paste0("分组列中找不到：", paste(setdiff(d$levels, group_values), collapse = ", ")),
  if (length(setdiff(group_values, d$levels)) > 0) paste0("分组列中还有其他取值：", paste(setdiff(group_values, d$levels), collapse = ", "), "；请从样本表中删去不参与比较的样本"),
  if (any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", d$levels))) "组名只能以字母开头，由字母、数字、下划线和点组成"
)

checks$groups <- new_check(
  "两组比较",
  if (length(group_problem) > 0) "FAIL" else "PASS",
  if (length(group_problem) > 0) paste(group_problem, collapse = "；") else paste0(d$treatment, "（处理组）对 ", d$control, "（对照组）")
)

stop_if_fail(checks, output_dir)

## 表达矩阵按样本信息表的顺序重排 ----

# 之后两者的样本顺序始终一致；矩阵里多出来的样本在这里舍弃
count_mat <- count_mat[, sample_info$sample, drop = FALSE]

## 连续型协变量 ----

# 连续型协变量必须在 config 中声明，否则会被当成分类变量，每个取值变成一个水平
continuous_vars <- as.character(unlist(config$design$continuous))
declared_cols <- sample_info[intersect(continuous_vars, design_vars)]
not_numeric <- names(declared_cols)[!map_lgl(declared_cols, is.numeric)]
has_na <- names(declared_cols)[map_lgl(declared_cols, anyNA)]
is_constant <- names(declared_cols)[map_lgl(declared_cols, ~ n_distinct(.x) == 1)]

continuous_problem <- c(
  if (length(setdiff(continuous_vars, design_vars)) > 0) paste0("不在设计公式中：", paste(setdiff(continuous_vars, design_vars), collapse = ", ")),
  if (any(continuous_vars %in% c(d$group, d$batch))) "分组列或批次列不能声明为连续型",
  if (length(not_numeric) > 0) paste0("不是数值列：", paste(not_numeric, collapse = ", ")),
  if (length(has_na) > 0) paste0("含缺失值：", paste(has_na, collapse = ", ")),
  if (length(is_constant) > 0) paste0("所有样本取值相同：", paste(is_constant, collapse = ", "))
)

# 未声明、但看起来是连续变量的数值列：不同取值数达到样本数的一半
other_cols <- sample_info[setdiff(design_vars, c(continuous_vars, d$group, d$batch))]
suspect_vars <- names(other_cols)[map_lgl(other_cols, ~ is.numeric(.x) && n_distinct(.x) > 2 && n_distinct(.x) >= nrow(sample_info) / 2)]

checks$continuous <- new_check(
  "连续型协变量",
  if (length(continuous_problem) > 0) "FAIL" else if (length(suspect_vars) > 0) "WARN" else "PASS",
  dplyr::case_when(
    length(continuous_problem) > 0 ~ paste(continuous_problem, collapse = "；"),
    length(suspect_vars) > 0 ~ paste0(paste(suspect_vars, collapse = ", "), " 是数值列但未声明，将按分类变量处理；如为年龄、RIN 等连续变量，请写进 config 的 design$continuous"),
    length(continuous_vars) > 0 ~ paste0("连续型：", paste(continuous_vars, collapse = ", "), "（已中心化、标准化）"),
    TRUE ~ "设计变量均为分类变量"
  )
)

## 每组生物学重复数 ----

group_sizes <- table(factor(sample_info[[d$group]], levels = d$levels))
min_n <- min(group_sizes)

checks$replicates <- new_check(
  "生物学重复数",
  if (min_n < 2) "FAIL" else if (min_n < 3) "WARN" else "PASS",
  paste0(paste0(names(group_sizes), " ", group_sizes, " 个", collapse = "，"), if (min_n < 3) "；每组少于 3 个重复，差异分析的检验效能有限" else "")
)

stop_if_fail(checks, output_dir)

## 设计变量的类型 ----

# 设计公式里的变量默认都是分类变量，转为因子；声明过的连续型协变量保持数值，并做中心化与标准化，
# 避免数值过大影响 GLM 拟合。数值编码的批次（1、2、3）没有声明，就按分类变量处理。
# 分组列的因子水平固定为“对照组在前”，这样 DESeq2 的系数就是“处理组 对 对照组”
categorical_vars <- setdiff(design_vars, continuous_vars)

sample_info <- sample_info %>%
  dplyr::mutate(
    dplyr::across(all_of(categorical_vars), as.factor),
    dplyr::across(all_of(continuous_vars), ~ as.numeric(scale(.x))),
    "{d$group}" := factor(as.character(.data[[d$group]]), levels = d$levels)
  )

## 设计矩阵满秩 ----

# 批次与分组完全混杂时设计矩阵不满秩，模型无法区分二者
design_matrix <- model.matrix(design_formula, data = sample_info)
full_rank <- qr(design_matrix)$rank == ncol(design_matrix)

checks$full_rank <- new_check(
  "设计矩阵满秩",
  if (full_rank) "PASS" else "FAIL",
  if (full_rank) paste0(ncol(design_matrix), " 个系数") else "设计矩阵不满秩：批次与分组可能完全混杂"
)



# 表达矩阵数值检查 ----
# DESeq2 只接受原始整数 counts；TPM、FPKM 或标准化后的数据会导致结果错误

## 缺失值与负值 ----

n_na <- sum(is.na(count_mat))
n_neg <- sum(count_mat < 0, na.rm = TRUE)

checks$missing <- new_check("缺失值", if (n_na > 0) "FAIL" else "PASS", paste0(n_na, " 个 NA"))
checks$negative <- new_check("负值", if (n_neg > 0) "FAIL" else "PASS", paste0(n_neg, " 个负值"))

## 整数 counts 与 TPM 特征 ----

is_integer_counts <- all(abs(count_mat - round(count_mat)) < 1e-8, na.rm = TRUE)
col_sums <- colSums(count_mat, na.rm = TRUE)
looks_like_tpm <- all(abs(col_sums - 1e6) / 1e6 < 0.02)
allow_rounding <- isTRUE(config$input$allow_rounding)

# 提供了基因长度矩阵时，表达矩阵应是 tximport 的估计 counts（countsFromAbundance = "no"），带小数是正常的，
# 取整与 DESeqDataSetFromTximport() 的做法相同，不算问题
checks$integer <- new_check(
  "原始整数 counts",
  dplyr::case_when(
    looks_like_tpm ~ "FAIL",
    is_integer_counts ~ "PASS",
    has_length ~ "PASS",
    allow_rounding ~ "WARN",
    TRUE ~ "FAIL"
  ),
  dplyr::case_when(
    looks_like_tpm ~ "每个样本列和约为 1e6，疑似 TPM 或 CPM，不能用于 DESeq2",
    is_integer_counts ~ "全部为整数 counts",
    has_length ~ "tximport 估计 counts，已取整（与 DESeqDataSetFromTximport 相同）",
    allow_rounding ~ "存在非整数，已按配置四舍五入（如 RSEM expected count）",
    TRUE ~ "存在非整数，可能是标准化数据；如确认是 expected count，可在 config 中设 allow_rounding: true"
  )
)

## 测序深度差异 ----

lib_ratio <- max(col_sums) / min(col_sums)

checks$depth <- new_check(
  "测序深度差异",
  if (lib_ratio > 3) "WARN" else "PASS",
  sprintf("文库大小 %.2f M ~ %.2f M，最大/最小 = %.1f 倍", min(col_sums) / 1e6, max(col_sums) / 1e6, lib_ratio)
)

stop_if_fail(checks, output_dir)

## 取整 ----

# 走到这里，非整数只可能是 tximport 的估计 counts 或配置允许四舍五入的 expected count；本来就是整数时取整不改变任何值
count_mat <- round(count_mat)



# 基因 ID 的识别与合并 ----

## ID 类型识别 ----

# config 填 auto 时按 ID 的样子判断：八成以上像 Ensembl ID 或纯数字，就认作对应的类型，否则当作基因名
id_type <- config$input$gene_id_type
if (id_type == "auto") {
  id_type <- dplyr::case_when(
    mean(grepl("^ENS[A-Z]*G[0-9]+", gene_ids)) > 0.8 ~ "ENSEMBL",
    mean(grepl("^[0-9]+$", gene_ids)) > 0.8 ~ "ENTREZID",
    TRUE ~ "SYMBOL"
  )
}

## Ensembl ID 去掉版本号 ----

# 版本号后缀如 ENSG00000000003.15。GENCODE 人类注释里拟常染色体区（PAR）在 Y 上的拷贝
# 写成 ENSG00000002586.20_PAR_Y，把 _PAR_Y 一并去掉，下面和 X 上的拷贝按同一个 ID 合并
is_par_y <- id_type == "ENSEMBL" & grepl("_PAR_Y$", rownames(count_mat))
if (id_type == "ENSEMBL") rownames(count_mat) <- sub("\\.[0-9]+$", "", sub("_PAR_Y$", "", rownames(count_mat)))

## 重复 ID 求和合并 ----

# PAR_Y 拷贝的合并是预期内的，不算重复；其余重复 ID 报 WARN。没有重复时 rowsum 原样返回
n_par_y <- sum(is_par_y)
n_dup <- sum(duplicated(rownames(count_mat)[!is_par_y]))
count_mat <- rowsum(count_mat, group = rownames(count_mat), reorder = FALSE)

checks$duplicated <- new_check(
  "重复基因 ID",
  if (n_dup > 0) "WARN" else "PASS",
  paste0(
    n_dup, " 个重复 ID", if (n_dup > 0) "，已按 ID 求和合并" else "",
    if (n_par_y > 0) paste0("；另有 ", n_par_y, " 个 PAR_Y 拷贝已并入 X 染色体上的同名基因") else ""
  )
)



# 基因长度矩阵 ----
# 可选输入：Salmon 等经 tximport 汇总后的平均转录本长度，格式与表达矩阵相同。
# 提供后，样本 QC 阶段用 DESeqDataSetFromTximport() 把长度作为偏移量放进模型。没有提供时 length_mat 为 NULL

length_mat <- NULL
if (has_length) {

  ## 读入并按 ID 合并 ----

  # ID 的清理与合并和表达矩阵相同，合并后的长度取平均
  raw_length <- readr::read_delim(length_path, delim = if (grepl("\\.csv(\\.gz)?$", length_path)) "," else "\t", show_col_types = FALSE)
  length_ids <- as.character(raw_length[[1]])
  if (id_type == "ENSEMBL") length_ids <- sub("\\.[0-9]+$", "", sub("_PAR_Y$", "", length_ids))

  length_sum <- rowsum(as.matrix(raw_length[, -1]), group = length_ids, reorder = FALSE)
  length_n <- as.vector(rowsum(rep(1, length(length_ids)), group = length_ids, reorder = FALSE))
  length_all <- length_sum / length_n

  ## 与表达矩阵是否一一对应 ----

  # 行（基因）和列（样本）要与表达矩阵一一对应，长度必须为正数
  missing_samples <- setdiff(colnames(count_mat), colnames(length_all))
  missing_genes <- setdiff(rownames(count_mat), rownames(length_all))
  length_problem <- c(
    if (length(missing_samples) > 0) paste0("缺少样本：", paste(missing_samples, collapse = ", ")),
    if (length(missing_genes) > 0) paste0("缺少 ", length(missing_genes), " 个基因"),
    if (anyNA(length_all) || any(length_all <= 0, na.rm = TRUE)) "存在缺失值、0 或负值"
  )

  checks$length <- new_check(
    "基因长度矩阵",
    if (length(length_problem) > 0) "FAIL" else "PASS",
    if (length(length_problem) > 0) paste(length_problem, collapse = "；") else "与表达矩阵一致，差异分析中作为偏移量校正样本间的长度偏差"
  )

  stop_if_fail(checks, output_dir)

  length_mat <- length_all[rownames(count_mat), colnames(count_mat), drop = FALSE]
}



# 基因注释 ----

## AnnotationDbi 查询 SYMBOL / ENTREZID / ENSEMBL ----

# 一个 ID 对应多条注释时只保留第一条
anno_cols <- setdiff(c("SYMBOL", "ENTREZID", "ENSEMBL", "GENENAME", "GENETYPE"), id_type)
anno_hits <- suppressMessages(
  AnnotationDbi::select(orgdb, keys = rownames(count_mat), keytype = id_type, columns = anno_cols)
) %>%
  dplyr::distinct(.data[[id_type]], .keep_all = TRUE) %>%
  dplyr::rename(gene_id = all_of(id_type))

## 按表达矩阵的基因顺序整理成注释表 ----

# 输入的 ID 本身就是 SYMBOL、ENTREZID、ENSEMBL 三者之一，对应的那一列直接填 gene_id
gene_anno <- tibble::tibble(gene_id = rownames(count_mat)) %>%
  dplyr::left_join(anno_hits, by = "gene_id") %>%
  dplyr::mutate("{id_type}" := gene_id) %>%
  dplyr::select(gene_id, SYMBOL, ENTREZID, ENSEMBL, GENENAME, GENETYPE)

readr::write_csv(gene_anno, file.path(output_dir, "gene_annotation.csv"))

## 注释率 ----

# 按有 counts 的基因计算，避免大量全零基因拉低比例
expressed <- rowSums(count_mat) > 0
anno_rate <- mean(!is.na(gene_anno$GENENAME[expressed]))

checks$annotation <- new_check(
  "基因注释率",
  if (anno_rate < 0.3) "FAIL" else if (anno_rate < 0.85) "WARN" else "PASS",
  sprintf("ID 类型 %s，%s 注释率 %.1f%%（有表达的基因）", id_type, sp$orgdb, anno_rate * 100)
)



# 数据概况表 ----

data_overview <- tibble::tibble(
  item = c("样本数", "基因数（输入）", "有表达的基因数", "基因 ID 类型", "物种"),
  value = c(ncol(count_mat), nrow(count_mat), sum(expressed), id_type, sp$label)
)
readr::write_csv(data_overview, file.path(output_dir, "data_overview.csv"))



# 保存清洗后的输入与检查结果 ----

## 清洗后的输入对象 ----

# 后面各阶段都从这里取：整数 counts、长度矩阵（没有则为 NULL）、设好类型的样本信息、基因注释
saveRDS(
  list(counts = count_mat, lengths = length_mat, sample_info = sample_info, gene_anno = gene_anno, id_type = id_type),
  "work/objects/01_input.rds"
)

## 检查表 ----

checks <- stop_if_fail(checks, output_dir)
print(checks, n = Inf)

log_msg("数据检查完成：", sum(checks$status == "PASS"), " PASS，", sum(checks$status == "WARN"), " WARN")
