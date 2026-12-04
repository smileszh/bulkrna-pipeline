#!/usr/bin/env bash
# 新机器初始化：micromamba、软件频道、shell 配置
#
# 用法：bash setup/setup_machine.sh
#   macOS（Apple 芯片 / Intel）和 Linux（x86_64 / aarch64）通用。可以重复运行，已完成的步骤会跳过。
#   只做机器级的准备，不装任何分析软件。每条流程的软件环境由流程自己的 setup_env.sh 创建，
#   一条流程一个环境，互不影响。
#
# 思路来自 Biostar Handbook 的 install.sh，按自己的需要精简：
#   保留  运行前检查、micromamba、频道配置、shell 配置
#   去掉  bioinfo 工具环境、bio 包、Entrez Direct、SRA toolkit、doctor.py
#   改动  按芯片类型下载 micromamba；全部用 https，不把远程脚本直接交给 bash 执行；
#         不设置 LC_ALL=C（会让终端和 R 里的中文出问题）
#
# 可选环境变量：
#   MICROMAMBA_URL   micromamba 压缩包的下载地址，默认官方地址；网络不通时可换成镜像


# ---------- A. 运行前检查 ----------

if [ -z "${BASH_VERSION:-}" ]; then
  echo "请用 bash 运行：bash setup_machine.sh"
  exit 1
fi
set -euo pipefail

for cmd in curl tar bzip2; do
  if ! command -v "$cmd" > /dev/null 2>&1; then
    echo "缺少命令 $cmd，请先安装（Ubuntu/Debian：sudo apt install -y $cmd）"
    exit 1
  fi
done

# 系统和芯片决定下载哪个版本的 micromamba
case "$(uname -s)-$(uname -m)" in
  Darwin-arm64)   PLATFORM=osx-arm64 ;;
  Darwin-x86_64)  PLATFORM=osx-64 ;;
  Linux-x86_64)   PLATFORM=linux-64 ;;
  Linux-aarch64)  PLATFORM=linux-aarch64 ;;
  *) echo "暂不支持的系统：$(uname -s) $(uname -m)"; exit 1 ;;
esac

BIN_DIR="$HOME/bin"                 # micromamba 可执行文件放这里
ROOT_PREFIX="$HOME/micromamba"      # 所有环境装在这里
PROFILE="$HOME/.bioenv.sh"          # 本脚本管理的 shell 配置，每次运行都会重写
MM="$BIN_DIR/micromamba"

echo "== 系统：$PLATFORM"


# ---------- B. 安装 micromamba ----------

if [ -x "$MM" ] && "$MM" --version > /dev/null 2>&1; then
  echo "== 1/4 micromamba 已安装（$("$MM" --version)），跳过"
else
  echo "== 1/4 下载 micromamba"
  URL="${MICROMAMBA_URL:-https://micro.mamba.pm/api/micromamba/$PLATFORM/latest}"
  TMP_TAR="$(mktemp)"
  trap 'rm -f "$TMP_TAR"' EXIT
  # 先完整下载到临时文件再解压，下载中断时不会留下损坏的可执行文件
  curl -fsSL --retry 3 --connect-timeout 20 -o "$TMP_TAR" "$URL"
  mkdir -p "$BIN_DIR"
  tar -xjf "$TMP_TAR" -C "$HOME" bin/micromamba
  "$MM" --version > /dev/null
  echo "   已安装到 $MM（$("$MM" --version)）"
fi


# ---------- C. 配置软件频道 ----------

echo "== 2/4 配置频道：conda-forge 优先，其次 bioconda，严格优先级"
# prepend 会把已有的频道移到最前面，重复运行不会产生重复条目；后执行的排在更前
"$MM" config prepend channels bioconda > /dev/null
"$MM" config prepend channels conda-forge > /dev/null
"$MM" config set channel_priority strict > /dev/null


# ---------- D. 配置 shell ----------

echo "== 3/4 配置 shell"

# 让 micromamba activate 可用。它会往 bash 的启动文件里写一段带标记的代码，重复运行只会更新这一段
"$MM" shell init -s bash -r "$ROOT_PREFIX" -q > /dev/null

# 自己的配置集中放在一个文件里，启动文件只负责加载它。想去掉某一项，删掉或注释对应的那一行即可
cat > "$PROFILE" <<'EOF'
# 生信工作环境的 shell 配置。由 setup_machine.sh 生成，重新运行 setup_machine.sh 会覆盖本文件

# 自己装的可执行文件放在 ~/bin
case ":$PATH:" in
  *":$HOME/bin:"*) ;;
  *) export PATH="$HOME/bin:$PATH" ;;
esac

# 网上的教程多写 conda / mamba，统一指向 micromamba
alias conda=micromamba
alias mamba=micromamba

# ls 带颜色、文件大小用易读的单位。macOS 和 Linux 的参数不同
if [ "$(uname)" = "Darwin" ]; then
  alias ls='ls -hG'
else
  alias ls='ls -h --color=auto'
fi

# 覆盖或删除文件前先询问。只对手动敲的命令生效，不影响脚本
alias rm='rm -i'
alias mv='mv -i'
alias cp='cp -i'

# 提示符显示 用户名@主机 和当前路径，命令另起一行
if [ -n "${BASH_VERSION:-}" ]; then
  export PS1='\[\e]0;\w\a\]\n\[\e[32m\]\u@\h \[\e[33m\]\w\[\e[0m\]\n\$ '
fi

# macOS 默认 shell 是 zsh，用 bash 时会提示一句，这里关掉
export BASH_SILENCE_DEPRECATION_WARNING=1
EOF

# ~/.bashrc 加载上面的配置
touch "$HOME/.bashrc"
if ! grep -q '\.bioenv\.sh' "$HOME/.bashrc"; then
  printf '\n# 生信工作环境（由 setup_machine.sh 添加）\n[ -f ~/.bioenv.sh ] && source ~/.bioenv.sh\n' >> "$HOME/.bashrc"
fi

# 登录 shell（macOS 的终端、ssh 登录）只读 ~/.bash_profile，让它转去加载 ~/.bashrc
touch "$HOME/.bash_profile"
if ! grep -q '\.bashrc' "$HOME/.bash_profile"; then
  printf '\n# 加载 ~/.bashrc（由 setup_machine.sh 添加）\n[ -f ~/.bashrc ] && source ~/.bashrc\n' >> "$HOME/.bash_profile"
fi


# ---------- 完成 ----------

echo "== 4/4 完成"
echo
echo "重新打开终端，或运行  source ~/.bash_profile  使配置生效。"
echo "接下来在各流程的仓库里运行  bash setup/setup_env.sh  创建该流程自己的环境。"
