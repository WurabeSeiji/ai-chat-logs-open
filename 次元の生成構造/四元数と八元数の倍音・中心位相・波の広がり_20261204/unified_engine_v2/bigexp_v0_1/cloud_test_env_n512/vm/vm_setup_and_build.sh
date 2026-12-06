#!/usr/bin/env bash
# VM の上で実行する。コンパイラと GMP を入れ、エンジンをソースのままコンパイルする。
# ソース（tri_bigexp_mp_engine.cpp）は 1 文字も変えない。Makefile は Mac 用なので使わない。
set -euo pipefail
cd "$(dirname "$0")/.."
sudo apt-get update -qq
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq g++ libgmp-dev time python3 > /dev/null
g++ -std=c++17 -O3 -Wall -Wextra -o tri_bigexp_mp_engine tri_bigexp_mp_engine.cpp -lgmp -pthread
{
  echo "date_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "uname: $(uname -srm)"
  echo "cpu: $(lscpu | grep 'Model name' | sed 's/.*: *//')"
  echo "vcpus: $(nproc)"
  echo "mem_total_kb: $(grep MemTotal /proc/meminfo | awk '{print $2}')"
  echo "gxx: $(g++ --version | head -1)"
  echo "libgmp: $(dpkg -s libgmp-dev | grep '^Version' | sed 's/Version: //')"
  echo "source_sha256: $(sha256sum tri_bigexp_mp_engine.cpp | awk '{print $1}')"
} > build_info.txt
cat build_info.txt
