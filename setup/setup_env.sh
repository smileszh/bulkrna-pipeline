#!/usr/bin/env bash
# 创建 bulkrna-pipeline 的 micromamba 环境（默认名 bulk）
# 用法：bash setup/setup_env.sh [环境名]
#
# 本平台在 setup/locks/ 下有锁定清单时，按清单逐个安装，得到与发版时完全相同的包；
# 没有清单（或 USE_LOCK=0）时，按 environment.yaml 现场求解，装到的是当时最新的兼容版本。
#
# 可选环境变量：
#   USE_LOCK=0                 忽略锁定清单，按 environment.yaml 求解
#   CONDA_MIRROR=http://镜像地址  镜像下需有 conda-forge 和 bioconda 两个子路径
#   CRAN_MIRROR=http://镜像地址   安装 ggview 用，默认 https://cloud.r-project.org
set -euo pipefail

ENV_NAME="${1:-bulk}"
GGVIEW_VERSION="0.2.2"   # conda 上没有 ggview，从 CRAN 装这个固定版本

# 隔离用户自己的 R 配置：~/.Rprofile 里的 .libPaths() 会让安装过程混入环境外的包
export R_PROFILE_USER=/dev/null R_ENVIRON_USER=/dev/null R_LIBS_USER=/nonexistent R_LIBS=
HERE="$(cd "$(dirname "$0")" && pwd)"
MM="$(command -v micromamba || echo "$HOME/bin/micromamba")"
[ -x "$MM" ] || { echo "找不到 micromamba，先运行 bash setup/setup_machine.sh"; exit 1; }

case "$(uname -s)-$(uname -m)" in
  Darwin-arm64)   PLATFORM=osx-arm64 ;;
  Darwin-x86_64)  PLATFORM=osx-64 ;;
  Linux-x86_64)   PLATFORM=linux-64 ;;
  Linux-aarch64)  PLATFORM=linux-aarch64 ;;
  *) echo "暂不支持的系统：$(uname -s) $(uname -m)"; exit 1 ;;
esac
LOCK="$HERE/locks/$PLATFORM.lock"

if [ -f "$LOCK" ] && [ "${USE_LOCK:-1}" != "0" ]; then
  echo "== 按锁定清单创建环境 $ENV_NAME（$PLATFORM）"
  SPEC="$LOCK"
  if [ -n "${CONDA_MIRROR:-}" ]; then
    # 清单里写的是官方地址，用镜像时换掉前缀；校验值不变
    SPEC="$(mktemp)"
    trap 'rm -f "$SPEC"' EXIT
    sed "s#https://conda.anaconda.org#${CONDA_MIRROR%/}#" "$LOCK" > "$SPEC"
  fi
  "$MM" create -y -n "$ENV_NAME" -f "$SPEC"
else
  echo "== 本平台（$PLATFORM）没有使用锁定清单，按 environment.yaml 求解创建环境 $ENV_NAME"
  if [ -n "${CONDA_MIRROR:-}" ]; then
    CHANNELS=(-c "${CONDA_MIRROR%/}/conda-forge" -c "${CONDA_MIRROR%/}/bioconda" --override-channels)
  else
    CHANNELS=(-c conda-forge -c bioconda)
  fi
  "$MM" create -y -n "$ENV_NAME" -f "$HERE/environment.yaml" "${CHANNELS[@]}" --channel-priority strict
fi

echo "== 安装 ggview $GGVIEW_VERSION（CRAN）"
# 当前版本在 src/contrib 下，被新版本取代后移到 Archive 下，两个地址依次尝试
"$MM" run -n "$ENV_NAME" Rscript --no-init-file -e '
  args <- commandArgs(trailingOnly = TRUE)
  version <- args[1]
  repos <- sub("/$", "", Sys.getenv("CRAN_MIRROR", "https://cloud.r-project.org"))
  installed <- function() requireNamespace("ggview", quietly = TRUE) && as.character(packageVersion("ggview")) == version
  urls <- sprintf(c("%s/src/contrib/ggview_%s.tar.gz", "%s/src/contrib/Archive/ggview/ggview_%s.tar.gz"), repos, version)
  for (u in urls) {
    if (installed()) break
    try(suppressWarnings(install.packages(u, repos = NULL, type = "source", quiet = TRUE)), silent = TRUE)
  }
  if (!installed()) stop("ggview ", version, " 安装失败")
' "$GGVIEW_VERSION"

echo "== 校验所有包能否加载"
"$MM" run -n "$ENV_NAME" Rscript --no-init-file "$HERE/check_env.R"
