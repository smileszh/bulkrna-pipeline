# bulkrna-pipeline 辅助函数 ----
# 各步骤脚本开头 source 本文件。这里只放辅助性质的东西：流程代码的位置、配色、设计信息、物种设置、
# 作图主题、检查项的记录、图的保存。分析计算（过滤、标准化、差异、富集）都直接写在各步骤的脚本里


# 流程代码的位置 ----

# 每个项目自带一份流程代码，放在项目的 code/ 下。run_pipeline.sh 运行时通过环境变量 BULKRNA_HOME 给出它的位置；
# 在 RStudio 里逐段运行时没有这个变量，把工作目录设为项目目录，就按默认的 code/ 找
pipeline_dir <- Sys.getenv("BULKRNA_HOME", "code")



# 命令行运行时关闭 ggview 预览 ----

# 脚本里的 ;p 在 RStudio 中会打开 ggview 预览；用 Rscript 批量运行时没有 RStudio，
# 打印会报错 "RStudio not running"，所以非交互模式下把打印改为不输出。保存不受影响
if (!interactive() && requireNamespace("ggview", quietly = TRUE)) {
  registerS3method("print", "ggview", function(x, ...) invisible(x), envir = asNamespace("ggview"))
  registerS3method("plot", "ggview", function(x, ...) invisible(x), envir = asNamespace("ggview"))
}



# 日志与阶段间的交接 ----

log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}

# 读上一阶段存下的对象；没有时说明该先跑哪个阶段
read_step <- function(file, stage) {
  path <- file.path("work/objects", file)
  if (!file.exists(path)) stop("找不到 ", path, "，请先运行 ", stage, " 阶段")
  readRDS(path)
}



# 报告配色 ----

# 取自 apple-tokens.css 的浅色部分（70_软件开发/apple-web-style/），与 report/style.css 一致。
# up / down 是发散色阶的两端；gray / green 是两组的颜色（靛蓝试过，和热图的低值蓝太接近）；seq_* 是单色蓝连续色阶（浅 → 深）
report_palette <- list(
  label = "#000000", label_2 = "#6C6C70",
  grid = "#EBEBEC", axis = "#C6C6C8", fill = "#F2F2F7",
  up = "#E31125", down = "#0479E3", mid = "#E5E5EA", ns = "#D1D1D6",
  gray = "#8E8E93", green = "#008932",
  seq_light = "#ACD1FF", seq_dark = "#024789"
)

# 上调、下调、不显著三类基因的颜色，火山图、MA 图、富集图和报告首屏共用。
# 红、蓝在全部图里只表示变化方向（高 / 低），分组不用这两种颜色
regulation_colors <- c(Up = report_palette$up, Down = report_palette$down, NS = report_palette$ns)



# 两组比较的设计信息 ----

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



# 物种对应的注释包与数据库代码 ----

# msigdb_db / hallmark：MSigDB 从 2022.1 起分人类（HS）和小鼠（MM）两部分，小鼠直接用原生的 MH 集合，不再从人类映射
species_info <- function(species) {
  switch(
    species,
    human = list(orgdb = "org.Hs.eg.db", kegg = "hsa", msigdb = "human", msigdb_db = "HS", hallmark = "H", label = "人"),
    mouse = list(orgdb = "org.Mm.eg.db", kegg = "mmu", msigdb = "mouse", msigdb_db = "MM", hallmark = "MH", label = "小鼠"),
    stop("暂不支持的物种：", species, "（目前支持 human / mouse）")
  )
}



# 检查项的记录 ----

# 检查结果统一为 check / status(PASS/WARN/FAIL) / detail 三列，供把关和报告读取
new_check <- function(check, status, detail) {
  tibble::tibble(check = check, status = status, detail = detail)
}

# 把到目前为止的检查项写进 checks.csv；有 FAIL 就打印检查表并停下。
# FAIL 表示数据或配置本身有错，后面的检查和分析都以它正确为前提，所以每检查完一组就调用一次
stop_if_fail <- function(checks, output_dir) {
  checks <- dplyr::bind_rows(checks)
  readr::write_csv(checks, file.path(output_dir, "checks.csv"))
  if (any(checks$status == "FAIL")) {
    print(checks, n = Inf)
    stop("数据检查未通过：见上面检查表中 status 为 FAIL 的行，改正后从 check 阶段重新运行")
  }
  invisible(checks)
}

# 把数据检查的 FAIL / WARN、离群样本、标签不一致样本整理成一张问题表，供报告读取。
# 只有 FAIL 拦报告（resolved = FALSE）：数据本身有错，只能修正后重跑。
# WARN、离群和标签不一致的样本只做标记：分组在实验前就定了，流程一路跑完，报告里列出这些提示
collect_issues <- function(checks, qc_metrics, label_check) {
  dplyr::bind_rows(
    checks %>%
      dplyr::filter(status != "PASS") %>%
      dplyr::transmute(source = paste("数据检查", status), item = check, detail = detail, resolved = status == "WARN"),
    qc_metrics %>%
      dplyr::filter(outlier_flag) %>%
      dplyr::transmute(
        source = "离群样本",
        item = sample,
        detail = paste0("与其他样本相关系数的中位数为 ", round(median_correlation, 4)),
        resolved = TRUE
      ),
    label_check %>%
      dplyr::filter(label_flag) %>%
      dplyr::transmute(
        source = "分组标签不一致",
        item = sample,
        detail = paste0("标为 ", group, "，表达谱更接近 ", other_group, "（距离比 ", distance_ratio, "）"),
        resolved = TRUE
      )
  )
}



# 绘图主题 ----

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



# ORA 结果的气泡图 ----

# GO 和 KEGG 的气泡图画法相同，所以写成一个作图函数；ora 是只留了显著条目的 enrichResult。
# 通路名较长：限制每行字符数、缩小字号，并按条目数加高画布，避免相邻条目的文字重叠。
# 颜色表示 p.adjust：用单色蓝连续色阶（越深越显著），不用红蓝，红蓝在全部图里只表示上调、下调
ora_dotplot <- function(ora, title) {
  n_show <- min(15, nrow(ora@result))
  enrichplot::dotplot(ora, showCategory = n_show, label_format = 45) +
    ggtitle(title) +
    scale_fill_gradient(low = report_palette$seq_dark, high = report_palette$seq_light) +
    theme_report() +
    theme(
      plot.title = element_text(size = 12, face = "bold"),
      axis.text.y = element_text(size = 9, lineheight = 0.85)
    ) +
    ggview::canvas(18, max(8, 0.95 * n_show + 4), "cm")
}



# 图形保存（ggview 无法处理的图） ----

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
