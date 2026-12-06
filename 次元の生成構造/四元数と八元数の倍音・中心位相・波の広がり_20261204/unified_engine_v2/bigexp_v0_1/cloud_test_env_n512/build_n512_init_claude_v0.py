#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N=512 の初期値（O8 (x) O8 (x) O8 の積の表）を .tri2 形式で作る。Claude Code、2026-12-06。

- 値は 0 と ±1 だけ。乱数・割り算・規格化は使わない。
- 欠陥（種）はこのファイルに入れない。走行時にエンジンの --seed で足す
  （N=64・N=256 の対照実験と同じ流儀。例: --seed 0,1,0,1/10000）。
- 添字の並べ方は外側から順に i = 64*S + 8*A + a。
  同じ関数で N=64（O8 (x) O8）と N=256（H4 (x) O8 (x) O8）も作り、既存のファイルと
  全成分が一致することを確かめてから N=512 を書き出す（--no-check で省略可）。

実行: /usr/bin/python3 build_n512_init_claude_v0.py
出力: inits/init_O8xO8xO8_N512.tri2, inits/build_n512_init_claude_v0.log
"""
import argparse
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ENGINE_DIR = os.path.dirname(HERE)
TRI_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(ENGINE_DIR))),
    "三次元正方配列の積と自己無撞着_20261127",
)
sys.path.insert(0, TRI_DIR)
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

OUT_DIR = os.path.join(HERE, "inits")
OUT_PATH = os.path.join(OUT_DIR, "init_O8xO8xO8_N512.tri2")
LOG_PATH = os.path.join(OUT_DIR, "build_n512_init_claude_v0.log")

REF_N64 = os.path.join(ENGINE_DIR, "runs", "n64_control_bigexp_500", "I0_prec256", "states", "state_tau_000000.tri2")
REF_N256 = os.path.join(ENGINE_DIR, "runs", "bench_i1_vacuum", "init_I1_N256.tri2")

lines = []


def out(s=""):
    print(s, flush=True)
    lines.append(s)


def table_entries(n):
    """積の表の 0 でない成分を {(i,j,k): ±1} で返す。"""
    T = make_mult_table(n)
    ent = {}
    for i in range(n):
        for j in range(n):
            for k in range(n):
                v = int(T[i][j][k])
                if v != 0:
                    ent[(i, j, k)] = v
    return ent


def kron(A, B, nb):
    """A (x) B。添字は i = nb*iA + iB（A が外側）。"""
    C = {}
    for (ia, ja, ka), va in A.items():
        for (ib, jb, kb), vb in B.items():
            C[(nb * ia + ib, nb * ja + jb, nb * ka + kb)] = va * vb
    return C


def read_tri2_signs(path):
    """既存の .tri2 を読み、{(i,j,k): 符号} を返す。値が ±1 でなければ例外。"""
    ent = {}
    fmt = None
    with open(path, encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if not p or p[0].startswith("#"):
                continue
            if p[0] == "FORMAT":
                fmt = p[1]
                continue
            if p[0] in ("N", "PREC_BITS", "TAU", "E_DEC", "NZ"):
                continue
            i, j, k = int(p[0]), int(p[1]), int(p[2])
            if fmt == "DEC":
                v = int(p[3])
            elif fmt == "BIGEXP_HEX":
                # 仮数 ±0.8@0（16 進の 0.5）、指数 1 → ±1
                m, e = p[3], int(p[4])
                if m.lstrip("-") != "0.8@0" or e != 1:
                    raise ValueError(f"±1 でない成分: {line.strip()}")
                v = -1 if m.startswith("-") else 1
            else:
                raise ValueError(f"未対応の FORMAT: {fmt}")
            if v not in (1, -1):
                raise ValueError(f"±1 でない成分: {line.strip()}")
            ent[(i, j, k)] = v
    return ent


def write_tri2(path, n, ent):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("# TRI_BIGEXP_STATE_V1\n")
        f.write(f"N {n}\nPREC_BITS 256\nTAU 0\nE_DEC 0\nNZ {len(ent)}\nFORMAT DEC\n")
        for (i, j, k) in sorted(ent):
            f.write(f"{i} {j} {k} {ent[(i, j, k)]}\n")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-check", action="store_true", help="既存ファイルとの照合を省く")
    args = ap.parse_args()

    out("N=512 初期値の生成（O8 (x) O8 (x) O8）")
    H4 = table_entries(4)
    O8 = table_entries(8)
    out(f"  H4 の 0 でない成分 = {len(H4)}, O8 の 0 でない成分 = {len(O8)}")
    O8O8 = kron(O8, O8, 8)

    if not args.no_check:
        ok = True
        for name, mine, ref in (
            ("N=64  O8(x)O8      ", O8O8, REF_N64),
            ("N=256 H4(x)O8(x)O8 ", kron(H4, O8O8, 64), REF_N256),
        ):
            if not os.path.exists(ref):
                out(f"  [照合] {name}: 参照ファイルが無い → {ref}")
                ok = False
                continue
            r = read_tri2_signs(ref)
            same = (mine == r)
            out(f"  [照合] {name}: 自作 {len(mine)} 個 / 既存 {len(r)} 個 → {'全成分一致' if same else '不一致'}")
            ok = ok and same
        if not ok:
            out("  照合に失敗したので N=512 は書き出さない。")
            with open(LOG_PATH, "w", encoding="utf-8") as f:
                f.write("\n".join(lines) + "\n")
            sys.exit(1)

    T512 = kron(O8, O8O8, 64)
    write_tri2(OUT_PATH, 512, T512)
    out(f"  N=512 の 0 でない成分 = {len(T512)}（期待値 64^3 = {64 ** 3}）")
    out(f"  +1 の個数 = {sum(1 for v in T512.values() if v == 1)}, -1 の個数 = {sum(1 for v in T512.values() if v == -1)}")
    out(f"  保存: {os.path.relpath(OUT_PATH, HERE)}  ({os.path.getsize(OUT_PATH)} バイト)")
    out(f"  sha256 = {sha256(OUT_PATH)}")
    with open(LOG_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
