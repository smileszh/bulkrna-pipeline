# 使用说明

## 1. 准备机器（每台机器一次）

流程代码放在每个项目的 `code/` 下（见第 2 节），下面的命令都在项目目录里运行。环境是机器级的，装一次，所有项目共用。

```bash
bash code/run_pipeline.sh env
```

这条命令先检查，再决定要不要装：

- micromamba 和环境 `bulk` 都在：打印 R 和各包的版本，结束。
- 缺 micromamba：提示运行 `setup/setup_machine.sh`。它把 micromamba 装到 `~/bin`，设置 conda-forge 和 bioconda 两个频道，并在 `~/.bashrc`、`~/.bash_profile` 里各加一行配置。
- 缺环境：提示运行 `setup/setup_env.sh`，约需十几分钟和几个 GB 磁盘。

缺东西时它会列出要执行的命令并问一句“现在安装吗”，回答 `y` 才动手。不在终端里运行（例如写在作业脚本里）时只列命令，不安装。

装环境有两种方式，由 `setup_env.sh` 自动选择：

| 情况 | 做法 | 结果 |
|---|---|---|
| `setup/locks/` 下有本系统的锁定清单 | 按清单逐个下载安装 | 每个包都和发版时测试用的完全相同 |
| 没有清单，或设置 `USE_LOCK=0` | 按 `environment.yaml` 现场求解 | 装到当时最新的兼容版本，数字可能有小幅差异 |

国内服务器可以用镜像：`CONDA_MIRROR=http://镜像地址 bash setup/setup_env.sh`，镜像下要有 `conda-forge` 和 `bioconda` 两个子路径。ggview 从 CRAN 安装，镜像用 `CRAN_MIRROR` 指定。

装好后再运行一次 `env`，它会逐个加载流程用到的 R 包并打印版本，最后一行是“环境校验通过”就可以用了。

## 2. 新建项目

新建一个文件夹，把流程代码下载到里面的 `code/`，再建项目骨架：

```bash
mkdir ~/projects/我的项目 && cd ~/projects/我的项目
```

```bash
mkdir code && curl -L https://github.com/smileszh/bulkrna-pipeline/archive/refs/tags/v0.6.1.tar.gz | tar -xz --strip-components 1 -C code
```

下载的是这一版的压缩包，解开后只有代码文件，不带 git；版本号写在 `code/VERSION` 里。机器上没有 `curl` 时，也可以在浏览器里打开仓库的 Tags 页面下载压缩包，解压后把文件夹改名为 `code`。

```bash
bash code/run_pipeline.sh init .
```

```
我的项目/
├── code/                  流程代码，固定在下载的那个版本，不要改
├── config.yaml            从模板复制来，按项目修改
└── data/
    ├── counts.tsv         表达矩阵（自己放进来）
    └── sample_info.csv    样本信息表（自己放进来）
```

运行之后项目里会多出 `results/`（结果和报告）和 `work/`（`logs/` 日志、`objects/` 中间对象）。

每个项目带自己的一份代码，所以流程升级不影响旧项目。想让旧项目改用新版，把它的 `code/` 换成新版本再重新运行。

### 输入的格式要求

- **表达矩阵**：第一列是基因 ID，其余每列一个样本，值是原始整数 counts。文件名以 `.csv` 结尾按逗号读，其余按制表符读，可以是 `.gz`。第一列之后只能是样本列，不能夹着基因名、基因长度等注释列。
- **基因长度矩阵（Salmon 等才需要）**：上游是 Salmon、kallisto 这类按转录本定量的工具时，DESeq2 推荐的做法是用 tximport 汇总到基因，同时把每个样本里每个基因的平均转录本长度作为偏移量。这时表达矩阵放 tximport 的原始估计 counts（带小数，nf-core/rnaseq 的 `salmon.merged.gene_counts.tsv`），长度矩阵放 `salmon.merged.gene_lengths.tsv`，在 `input.gene_length_file` 里写上它的位置。格式和表达矩阵相同，基因和样本要一一对应。不要用 `gene_counts_length_scaled` 一类已经按长度校正过的矩阵配长度矩阵，那样会校正两次。featureCounts 的结果不需要这个文件。
- **样本信息表**：CSV。必须有 `sample` 列，取值与表达矩阵的列名逐字相同；还要有分组列，以及用到的批次列、协变量列。**只保留参与比较的两组样本**，分组列里出现第三种取值会报错。
- **命名**：列名和组名用字母开头，由字母、数字、下划线和点组成，不要有空格。组名会拼成比较名和文件名，如 `Dex_vs_Untreated`。
- 表达矩阵里多出来、样本表里没有的样本会被舍弃并给一条警告。想剔除某个样本，从样本表里删掉那一行。

### 配置文件

`config.yaml` 每个字段后面都有注释，分成三部分：

- **第一部分，每个项目都要填。** 标【必填】的 8 项：项目名、物种、两个输入文件的位置、分组列、对照组、处理组、设计公式。
- **第二部分，跑完 `check qc` 之后有提示才填。** 即 `review`，见下文“把关”。
- **第三部分，默认值，一般不用改。** 过滤、QC、差异和富集的阈值。它们是分析方法上的选择，改了会改变结果，实际用的值都会写进报告。

标【按需】的字段有那种情况才填，如批次、连续型协变量、关注基因。各节的内容：

| 节 | 决定什么 |
|---|---|
| `project` | 项目名、物种、背景说明、分析人 |
| `input` | 输入文件的位置（Salmon 等还要基因长度矩阵），基因 ID 类型，非整数 counts 是否允许四舍五入 |
| `design` | 分组列、对照组、处理组、批次列、设计公式、连续型协变量 |
| `filter` | 低表达基因的过滤规则 |
| `qc` | 离群样本和标签不一致的判定阈值 |
| `review` | 核实过的数据检查警告，见下文“把关” |
| `deg` | padj 和 log2FC 阈值，用收缩后还是未收缩的 log2FC，关注基因 |
| `enrichment` | 做哪几种富集，阈值，GO 是否合并近义条目 |
| `runtime` | 线程数、随机种子 |

可选项：

- **批次或配对**：在 `design.batch_column` 填列名，并把它写进公式，如 `~ batch + condition`，分组列放最后。
- **连续型协变量**：年龄、RIN 这类数值协变量写进公式，并在 `design.continuous` 里列出，流程会把它们中心化、标准化。没有列出的变量一律按分类变量处理，所以数值编码的批次不要列进去。
- **关注基因**：在 `deg.genes_of_interest` 里填基因名或基因 ID，会额外画出这些基因在各样本的标准化表达量，报告里多出“关注基因”一段。

## 3. 运行

分两段运行，中间人工看一眼：

```bash
bash code/run_pipeline.sh . check qc
```

看 `results/01_Data_Check/checks.csv` 有没有 WARN，需要的话确认后再继续。离群、标签不一致的样本只做标记，不会拦住流程，样本照常保留，报告里会标出来；看完报告再决定要不要改样本表重新分析。继续：

```bash
bash code/run_pipeline.sh . deg enrich report
```

不写阶段等于 `all`，五个阶段连着跑。某个阶段失败时会打印日志的最后 20 行，完整日志在项目的 `work/logs/` 下。

用别的环境名时在前面加 `ENV_NAME=环境名`。

## 4. 把关：最终报告只在一切正常时生成

`results/index.html` 是最终报告，所以 `report` 阶段会先把关。出现下面任何一种情况都不生成报告，并把原因写进 `results/report_blocked.txt`，同时删掉旧报告：

- 数据检查有 FAIL，或有还没确认的 WARN；
- 前面某个阶段没有运行或运行失败，结果文件不全。

处理办法：

| 情况 | 怎么办 |
|---|---|
| 数据检查 FAIL | 修正输入数据或配置，从 `check` 重新运行 |
| 数据检查 WARN，核实后可以接受 | 把检查项名称写进 `review.confirmed_checks` |


确认过的检查项在报告里显示为“已确认”。离群、标签不一致的样本不在把关范围内：报告照常生成并标出这些样本。看完报告认为标签写错了，改正 `sample_info.csv`；决定剔除，从 `sample_info.csv` 删掉那一行；两种情况都从 `check` 重新运行。

## 5. 交付

整个 `results/` 文件夹可以直接拷走或打包发送，`index.html` 用相对路径引用里面的图和表，离开项目目录也能打开。

脚本按 rstyle 风格平铺书写，想逐段检查某一步时，可以在 RStudio 里打开 `code/workflow/scripts/` 下的脚本，把工作目录设为项目目录后逐段运行。
