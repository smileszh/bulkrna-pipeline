#!/usr/bin/env bash
# 把一个已经装好、测试通过的环境导出为本平台的锁定清单 setup/locks/<平台>.lock
# 用法：bash setup/export_lock.sh [环境名]
#
# 清单逐行记录每个包的下载地址和校验值，只对导出它的那种系统有效，
# 所以每种要用的系统各导出一次。改动 environment.yaml 之后要重新导出。
# 先用这个环境跑通过一个项目，确认结果正常，再导出
set -euo pipefail

ENV_NAME="${1:-bulk}"
HERE="$(cd "$(dirname "$0")" && pwd)"
MM="$(command -v micromamba || echo "$HOME/bin/micromamba")"

case "$(uname -s)-$(uname -m)" in
  Darwin-arm64)   PLATFORM=osx-arm64 ;;
  Darwin-x86_64)  PLATFORM=osx-64 ;;
  Linux-x86_64)   PLATFORM=linux-64 ;;
  Linux-aarch64)  PLATFORM=linux-aarch64 ;;
  *) echo "暂不支持的系统：$(uname -s) $(uname -m)"; exit 1 ;;
esac

mkdir -p "$HERE/locks"
"$MM" env export -n "$ENV_NAME" --explicit > "$HERE/locks/$PLATFORM.lock"
echo "已写入 setup/locks/$PLATFORM.lock（$(grep -c '^https' "$HERE/locks/$PLATFORM.lock") 个包）"
