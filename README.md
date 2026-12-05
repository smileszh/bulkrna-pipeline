# bulkrna-pipeline

bulk RNA-seq 两组差异分析流程：从原始 counts 矩阵到一份可以直接给别人看的中文 HTML 报告。报告只呈现分析结果，不做生物学解读。

数据检查 → 样本 QC → DESeq2 差异分析 → GO / KEGG / GSEA 富集 → 报告

## 适用范围

- 输入是基因水平的**原始整数 counts**（featureCounts、HTSeq、STAR 等的输出，或公共数据库里的 raw counts）；Salmon 等经 tximport 汇总的结果可以配基因长度矩阵使用。
- 只做**一个比较：处理组 对 对照组**。可以带批次或配对因素，也可以带连续型协变量。
- 每组至少 2 个生物学重复，建议 3 个以上。
- 物种：人、小鼠。

不在范围内：多组比较、时间序列、交互项；TPM / FPKM 等标准化数据；表达芯片；单细胞。

## 快速开始

**1. 新建项目文件夹并进入。** 一个分析一个文件夹，后面的命令都在这里运行。

```bash
mkdir ~/projects/我的项目 && cd ~/projects/我的项目
```

**2. 下载流程代码到 `code/`。**

```bash
mkdir code && curl -L https://github.com/smileszh/bulkrna-pipeline/archive/refs/heads/main.tar.gz | tar -xz --strip-components 1 -C code
```

**3. 检查运行环境。** 缺 micromamba 或环境时会说明缺什么，问过之后才安装。每台机器只需一次。

```bash
bash code/run_pipeline.sh env
```

**4. 建项目骨架。** 生成 `data/` 和 `config.yaml`。

```bash
bash code/run_pipeline.sh init .
```

**5. 放入数据，填写配置。** 把表达矩阵和样本信息表放进 `data/`，修改 `config.yaml` 里标【必填】的项。

**6. 运行。** 五个阶段连着跑完，报告是 `results/index.html`。

```bash
bash code/run_pipeline.sh .
```

输入格式、配置字段、哪些情况会停下不出报告，见 [docs/usage.md](docs/usage.md)。

### 用示例数据试跑

运行包自带一份示例输入 `code/example/`：GEO GSE52778 的 8 个样本（地塞米松处理 对 未处理），配置已经写好。新机器装好环境后，在一个空文件夹里照上面第 2 步下载代码，然后：

```bash
cp -R code/example/. . && bash code/run_pipeline.sh .
```

一两分钟跑完，能打开 `results/index.html` 就说明这台机器上流程从头到尾可用。

## 文档

| 文档 | 内容 |
|---|---|
| [docs/usage.md](docs/usage.md) | 完整使用说明：安装环境、项目结构、输入格式、配置、运行、报告把关、交付 |
| [docs/output.md](docs/output.md) | 每个结果文件是什么、怎么读 |
| [CHANGELOG.md](CHANGELOG.md) | 各版本的变化，不兼容的改动会标明 |

## 分析步骤

| 阶段 | 脚本 | 做什么 | 结果 |
|---|---|---|---|
| `check` | `01_data_check.R` | 样本名、设计、协变量、重复数、满秩、整数 counts、基因 ID 等 12 项检查 | `results/01_Data_Check/` |
| `qc` | `02_sample_qc.R` | 低表达过滤、VST、PCA、样本相关性、离群样本、分组标签一致性 | `results/02_Sample_QC/` |
| `deg` | `03_deg.R` | DESeq2 Wald 检验、apeglm 收缩、火山图、MA 图、热图、关注基因 | `results/03_DEG/` |
| `enrich` | `04_enrichment.R` | GO / KEGG 过表达分析（上下调分开）、Hallmark GSEA | `results/04_Enrichment/` |
| `report` | `05_report.R` | 把关、归档配置与软件版本、生成报告 | `results/00_Project_Info/`、`results/index.html` |

## 仓库结构

```
bulkrna-pipeline/
├── run_pipeline.sh               唯一入口：env 检查环境、init 建项目、运行各阶段
├── VERSION                       版本号，发版时写入，运行时记进结果
├── README.md                     本文件
├── CHANGELOG.md                  各版本的变化
│
├── workflow/                     分析本身
│   ├── config_template.yaml        配置模板，init 时复制成项目的 config.yaml
│   ├── scripts/
│   │   ├── utils.R                   各阶段共用的函数：读配置、设计信息、物种注释、检查记录、作图主题
│   │   ├── 01_data_check.R           check 阶段：检查并整理输入，有失败项即停止
│   │   ├── 02_sample_qc.R            qc 阶段：低表达过滤、VST、PCA、离群样本、标签一致性
│   │   ├── 03_deg.R                  deg 阶段：DESeq2 差异分析与作图
│   │   ├── 04_enrichment.R           enrich 阶段：GO / KEGG 过表达分析、Hallmark GSEA
│   │   └── 05_report.R               report 阶段：把关、归档、渲染报告
│   └── report/
│       ├── report.Rmd                报告模板，只读取 results/ 里已生成的表和图
│       └── style.css                 报告样式
│
├── setup/                        运行环境
│   ├── setup_machine.sh            新机器准备：装 micromamba、配置频道和 shell，每台机器一次
│   ├── setup_env.sh                建流程的环境 bulk：有锁定清单按清单装，否则现场求解
│   ├── environment.yaml            需要哪些包，不写版本
│   ├── locks/
│   │   └── osx-arm64.lock            锁定清单：每个包的下载地址和校验值，按系统各一份
│   ├── export_lock.sh              把测试通过的环境导出成本系统的锁定清单
│   └── check_env.R                 逐个加载 R 包并打印版本，确认环境完整
│
├── example/                      示例输入，试跑用（GSE52778，8 个样本）
│   ├── config.yaml                 写好的配置
│   └── data/
│       ├── counts.tsv.gz             表达矩阵
│       └── sample_info.csv           样本信息表
│
└── docs/
    ├── usage.md                    完整使用说明
    └── output.md                   每个结果文件怎么读
```

运行时，`run_pipeline.sh` 依次用 `Rscript` 调用 `workflow/scripts/` 下的五个阶段脚本，阶段之间通过项目里 `work/objects/` 的中间对象传递数据。`setup/` 只在装环境时用到，分析过程中不调用。
