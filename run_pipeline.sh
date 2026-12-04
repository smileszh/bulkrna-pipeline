#!/usr/bin/env bash
# bulkrna-pipeline 唯一入口
#
# 每个项目自带一份流程代码，放在项目的 code/ 下，所以平时是在项目目录里这样用：
#
#   bash code/run_pipeline.sh env               检查本机的运行环境，缺了可以当场安装
#   bash code/run_pipeline.sh init .            在项目里建 data/ 和 config.yaml
#   bash code/run_pipeline.sh . [阶段 ...]       运行分析
#       阶段：check qc deg enrich report，或 all（默认）
#       例：bash code/run_pipeline.sh . check qc            # 跑到 QC 停下，人工检查
#           bash code/run_pipeline.sh . deg enrich report
#
# 项目目录恰好叫 env 或 init 时，写成 ./env 这样的路径。
# 环境变量：ENV_NAME（默认 bulk）。线程数由 config.yaml 的 runtime.threads 决定
set -euo pipefail

PIPE_DIR="$(cd "$(dirname "$0")" && pwd)"
ENV_NAME="${ENV_NAME:-bulk}"
MM="$(command -v micromamba || echo "$HOME/bin/micromamba")"

usage () { sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'; }



# 运行环境检查 -----------------------------------------------------------------
# 环境齐全就直接返回。缺 micromamba 或缺环境时说明缺什么，问过之后才安装；
# 不在终端里运行（没法提问）时只给出安装命令并退出

ensure_env () {
  local missing=""
  if [ ! -x "$MM" ]; then
    missing="micromamba"
  elif ! "$MM" run -n "$ENV_NAME" Rscript --version > /dev/null 2>&1; then
    missing="环境 $ENV_NAME"
  fi
  [ -z "$missing" ] && return 0

  echo "本机缺少：$missing"
  echo "安装命令："
  [ "$missing" = "micromamba" ] && echo "  bash $PIPE_DIR/setup/setup_machine.sh    # 安装 micromamba，会在 ~/.bashrc 等文件里加一行配置"
  echo "  bash $PIPE_DIR/setup/setup_env.sh $ENV_NAME    # 创建环境，约需十几分钟和几个 GB 磁盘"
  [ -t 0 ] || exit 1

  local answer
  read -r -p "现在安装吗？[y/N] " answer
  case "$answer" in y|Y|yes) ;; *) echo "没有安装"; exit 1 ;; esac
  if [ "$missing" = "micromamba" ]; then
    bash "$PIPE_DIR/setup/setup_machine.sh"
    MM="$HOME/bin/micromamba"
  fi
  bash "$PIPE_DIR/setup/setup_env.sh" "$ENV_NAME"
}



# 流程版本 ---------------------------------------------------------------------
# 发布的运行包里带一个 VERSION 文件，写着版本号，不需要 git。
# 没有这个文件（开发文件夹）或代码目录本身是 git 仓库时，从 git 读：
# 不在版本标签上，或流程代码有未提交的改动，都算开发版

IS_DEV=""
if [ -f "$PIPE_DIR/VERSION" ] && [ ! -e "$PIPE_DIR/.git" ]; then
  VERSION="$(head -1 "$PIPE_DIR/VERSION")"
else
  VERSION="$(git -C "$PIPE_DIR" describe --always --tags 2>/dev/null || echo unversioned)"
  git -C "$PIPE_DIR" describe --exact-match --tags HEAD > /dev/null 2>&1 || IS_DEV=1
  if [ -n "$(git -C "$PIPE_DIR" status --porcelain -- run_pipeline.sh workflow setup 2>/dev/null)" ]; then
    VERSION="$VERSION-dirty"
    IS_DEV=1
  fi
fi



# 子命令 -----------------------------------------------------------------------

case "${1:-}" in
  ""|-h|--help|help)
    usage
    exit 0
    ;;
  env)
    ensure_env
    "$MM" run -n "$ENV_NAME" Rscript --no-init-file "$PIPE_DIR/setup/check_env.R"
    echo "bulkrna-pipeline $VERSION${IS_DEV:+（开发版）}"
    exit 0
    ;;
  init)
    NEW_DIR="${2:?用法：bash code/run_pipeline.sh init <项目目录>}"
    [ -e "$NEW_DIR/config.yaml" ] && { echo "$NEW_DIR 下已有 config.yaml，没有改动"; exit 1; }
    mkdir -p "$NEW_DIR/data"
    cp "$PIPE_DIR/workflow/config_template.yaml" "$NEW_DIR/config.yaml"
    echo "已建好项目：$(cd "$NEW_DIR" && pwd)"
    echo "  1. 把表达矩阵和样本信息表放进 data/（格式见 docs/usage.md）"
    echo "  2. 修改 config.yaml：标【必填】的 8 项都要改，标【按需】的有这种情况才填"
    echo "  3. bash $PIPE_DIR/run_pipeline.sh $NEW_DIR check qc"
    exit 0
    ;;
esac



# 运行分析 ---------------------------------------------------------------------

[ -d "$1" ] || { echo "项目目录不存在：$1"; exit 1; }
PROJ_DIR="$(cd "$1" && pwd)"
shift
STAGES=("${@:-all}")
[ "${STAGES[0]}" = "all" ] && STAGES=(check qc deg enrich report)
for s in "${STAGES[@]}"; do
  case "$s" in check|qc|deg|enrich|report) ;; *) echo "未知阶段：$s"; exit 1 ;; esac
done

cd "$PROJ_DIR"
[ -f config.yaml ] || { echo "项目目录下缺少 config.yaml，先运行：bash $PIPE_DIR/run_pipeline.sh init $PROJ_DIR"; exit 1; }
ensure_env

# --no-init-file：不读取 ~/.Rprofile，避免混入环境外的 R 包目录
RSCRIPT=("$MM" run -n "$ENV_NAME" Rscript --no-init-file)

# 共享服务器上限制底层线程数，并行只通过 config 中的 threads 控制
# 用 [[:space:]] 而不是 \s：macOS 自带的 BSD grep/sed 不认 \s
THREADS=$(grep -E '^[[:space:]]*threads:' config.yaml | head -1 | sed -E 's/.*threads:[[:space:]]*([0-9]+).*/\1/')
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "项目：$PROJ_DIR  环境：$ENV_NAME  线程：${THREADS:-?}  流程：$VERSION"
[ -n "$IS_DEV" ] && echo "注意：当前是开发版（不在版本标签上，或流程代码有未提交的改动）。正式项目请用 main 分支上打了标签的版本。"

# 脚本通过 BULKRNA_HOME 找到流程代码；日志和中间对象放在项目的 work/ 下
export BULKRNA_HOME="$PIPE_DIR"
mkdir -p work/logs work/objects results/00_Project_Info
echo "bulkrna-pipeline $VERSION  run at $(date '+%F %T')" > results/00_Project_Info/pipeline_version.txt

run_step () {
  local script="$1"
  echo "== $(date '+%T') 开始 $script"
  if "${RSCRIPT[@]}" "$PIPE_DIR/workflow/scripts/$script" > "work/logs/${script%.R}.log" 2>&1; then
    echo "== $(date '+%T') 完成 $script"
  else
    echo "!! $script 失败，日志：$PROJ_DIR/work/logs/${script%.R}.log"
    tail -20 "work/logs/${script%.R}.log"
    exit 1
  fi
}

for s in "${STAGES[@]}"; do
  case "$s" in
    check)  run_step 01_data_check.R ;;
    qc)     run_step 02_sample_qc.R ;;
    deg)    run_step 03_deg.R ;;
    enrich) run_step 04_enrichment.R ;;
    report) run_step 05_report.R ;;
  esac
done
echo "== 全部完成"
