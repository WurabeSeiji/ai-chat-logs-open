#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""種 (0,1,0) を足した背景（I1）で、非零成分がどの位置に入るかを調べる（2026-12-08）。

八元数の積表（ケーリー＝ディクソン）とその直積では、e_i e_j = ± e_{i XOR j} なので、
初期値の成分は k = i XOR j の位置にちょうど 1 個ずつある（N² 個）。
種 (i,j,k) = (0,1,0) は d := i XOR j XOR k = 1 の位置にある。

各保存状態について、非零成分を d = i XOR j XOR k の値で分けて数える。
あわせて、d ごとの成分の大きさ（2 進指数の最大・最小）を出す。

対象（読むだけ）：
  N = 8  ：bigexp_v0_1/runs/n8_control_bigexp_v0_1/I1_prec256
  N = 64 ：bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec256（論文 1 の背景の生成）
  N = 512：runs/n512_background_20261208/I1_prec256
出力：runs/seed_support_20261208/summary.json
"""
import json
import pathlib
from collections import Counter, defaultdict

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "bigexp_v0_1" / "runs"
RUNS = {
    8: OLD / "n8_control_bigexp_v0_1" / "I1_prec256",
    64: OLD / "n64_control_bigexp_500" / "I1_prec256",
    512: HERE / "runs" / "n512_background_20261208" / "I1_prec256",
}
OUT = HERE / "runs" / "seed_support_20261208"


def scan(path: pathlib.Path):
    cnt = Counter()
    emax = defaultdict(lambda: None)
    emin = defaultdict(lambda: None)
    per_ij = Counter()
    fmt = None
    with open(path) as f:
        for ln in f:
            s = ln.split()
            if not s:
                continue
            if s[0] == "FORMAT":
                fmt = s[1]
                continue
            if fmt is None:
                continue
            i, j, k = int(s[0]), int(s[1]), int(s[2])
            d = i ^ j ^ k
            cnt[d] += 1
            per_ij[(i, j)] += 1
            if fmt == "BIGEXP_HEX":
                e = int(s[4])
                emax[d] = e if emax[d] is None else max(emax[d], e)
                emin[d] = e if emin[d] is None else min(emin[d], e)
    return {
        "nz": sum(cnt.values()),
        "count_by_d": {str(d): c for d, c in sorted(cnt.items())},
        "exp2_max_by_d": {str(d): emax[d] for d in sorted(emax)},
        "exp2_min_by_d": {str(d): emin[d] for d in sorted(emin)},
        "entries_per_ij_histogram": {str(n): c for n, c in sorted(Counter(per_ij.values()).items())},
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    for N, rd in RUNS.items():
        for f in sorted((rd / "states").glob("state_tau_*.tri2")):
            tau = int(f.stem.split("_")[-1])
            if tau > 100:
                continue
            r = scan(f)
            res.setdefault(f"N{N}", {})[tau] = r
            print(N, tau, r, flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
