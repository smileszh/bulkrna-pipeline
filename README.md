# bulkrna-pipeline

bulk RNA-seq 两组差异分析流程：从原始 counts 矩阵到一份可以直接给别人看的中文 HTML 报告。

数据检查 → 样本 QC → DESeq2 差异分析 → GO / KEGG / GSEA 富集 → 报告

## 适用范围

- 输入是基因水平的**原始整数 counts**（featureCounts、HTSeq、STAR 等的输出，或公共数据库里的 raw counts）。
- 只做**一个比较：处理组 对 对照组**。可以带批次或配对因素，也可以带连续型协变量。
- 每组至少 2 个生物学重复，建议 3 个以上。
- 物种：人、小鼠。
- macOS 和 Linux 通用。

不在范围内：多组比较、时间序列、交互项；TPM / FPKM 等标准化数据；表达芯片；单细胞。

## 一个项目长什么样

每个项目自带一份流程代码，固定在某个版本上：

```
我的项目/
├── code/                 流程代码（就是本仓库的内容），不要改
├── data/                 表达矩阵、样本信息表
├── config.yaml           这个项目的配置
├── interpretation.md     可选，结果解读
├── results/              全部结果，index.html 是最终报告
└── work/                 日志和中间对象
```

升级流程不会影响旧项目：旧项目的 `code/` 停在当时的版本。

## 使用

下面的命令都在项目文件夹里运行，按顺序做。

**1. 新建项目文件夹并进入。** 一个分析一个文件夹。

```bash
mkdir ~/projects/我的项目 && cd ~/projects/我的项目
```

**2. 把流程代码下载到项目的 `code/` 里。** 下载的是 v0.5.3 这一版的压缩包，解开后只有代码文件，不带 git。换版本时改网址里的版本号。

```bash
mkdir code && curl -L https://github.com/smileszh/bulkrna-pipeline/archive/refs/tags/v0.5.3.tar.gz | tar -xz --strip-components 1 -C code
```

**3. 检查运行环境。** 齐全就打印各包版本；缺 micromamba 或缺环境时说明缺什么，问过之后才安装。每台机器只需要装一次，所有项目共用。

```bash
bash code/run_pipeline.sh env
```

**4. 建项目骨架。** 生成 `data/` 文件夹和 `config.yaml`。之后把表达矩阵和样本信息表放进 `data/`，按项目修改 `config.yaml`。

```bash
bash code/run_pipeline.sh init .
```

**5. 跑数据检查和样本 QC，然后停下。** 看 `results/01_Data_Check/checks.csv` 有没有警告，看 `results/02_Sample_QC/` 里的 PCA 图和相关性热图，确认没有离群或标错的样本。

```bash
bash code/run_pipeline.sh . check qc
```

**6. 跑差异分析、富集分析，生成报告。** 报告是 `results/index.html`。有没确认的问题时不生成报告，原因写在 `results/report_blocked.txt`。

```bash
bash code/run_pipeline.sh . deg enrich report
```

想五个阶段连着跑、中间不停，用 `bash code/run_pipeline.sh . all`。

### 用示例数据试跑

运行包里带一份示例输入 `code/example/`：GEO GSE52778 的 8 个样本（地塞米松处理 对 未处理），配置已经写好。新机器装好环境后，想确认流程能从头跑到报告，就另建一个空文件夹，照第 1、2 步下载代码，然后把示例输入复制成项目的输入，五个阶段连着跑。大约一两分钟，报告是 `results/index.html`。

```bash
cp -R code/example/. . && bash code/run_pipeline.sh . all
```

这一步要手动运行，`env` 不会自动跑它。跑完的文件夹可以直接删掉。

输入格式、配置项和报告把关规则见 [docs/usage.md](docs/usage.md)，每个结果文件的含义见 [docs/output.md](docs/output.md)。

## 仓库里有什么

```
bulkrna-pipeline/
├── run_pipeline.sh          唯一入口：env / init / 运行项目
├── README.md  CHANGELOG.md  VERSION
├── workflow/                流程本身
│   ├── scripts/               分析脚本，按运行顺序编号；utils.R 是共用的小函数
│   ├── report/                报告模板和样式
│   └── config_template.yaml   项目配置模板
├── example/                 示例输入：data/、config.yaml、interpretation.md，试跑用
├── setup/                   环境：安装脚本、包清单、每种系统的锁定清单
└── docs/                    usage.md 怎么用，output.md 结果怎么读
```

这里只有运行流程需要的文件。每个版本发布前都在已知答案的数据上验证过。

## 各步骤

| 阶段 | 脚本 | 作用 | 输出 |
|---|---|---|---|
| `check` | `01_data_check.R` | 样本名、设计、两组、协变量、重复数、满秩、整数 counts、ID 注释等 12 项检查；有 FAIL 即停止 | `01_Data_Check/` |
| `qc` | `02_sample_qc.R` | 低表达过滤、size factor、VST、PCA、相关性、离群标记、标签一致性 | `02_Sample_QC/` |
| `deg` | `03_deg.R` | DESeq2 Wald 检验、apeglm 收缩、火山图、MA 图、热图、关注基因 | `03_DEG/` |
| `enrich` | `04_enrichment.R` | GO / KEGG 过表达分析（上下调分开，背景为检验基因）、Hallmark GSEA | `04_Enrichment/` |
| `report` | `05_report.R` | 把关，归档配置与版本，渲染报告 | `00_Project_Info/`、`index.html` |

每次运行把 `code/` 的版本号写进 `results/00_Project_Info/pipeline_version.txt`，所以每个项目都能说明自己是用哪一版跑出来的。

版本变更见 [CHANGELOG.md](CHANGELOG.md)。
