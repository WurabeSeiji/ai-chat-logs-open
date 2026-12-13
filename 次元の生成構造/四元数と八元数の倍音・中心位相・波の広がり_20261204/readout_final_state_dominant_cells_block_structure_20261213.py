#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""保存済みの状態ファイル（.tri2、BIGEXP_HEX）を読むだけの読出し（2026-12-13）。

問い（木原さん）：N=64 の最後の安定した形そのものが答え（初期値）ではないか。
  3D 表示では、8 個の球のかたまりが、八元数の表の形に並んで見える。

ここでやること（状態には触らない。走行もしない）：
  1. 各マスの d = log2(最大の |x|) − log2|x| を出し、d の分布（すき間）を見る。
  2. d がしきい値以下のマス（大きいマス）について、
     添字を 外側 = 添字 // 8、内側 = 添字 % 8 に分け、
     外側の区画ごとの個数、内側の添字の集合、符号、大きさの種類を数える。
  3. 外側の区画の並びが八元数の表 O8 の 0 でないマスと一致するか、符号が一致するかを見る。
  4. 各区画の中の大きいマスを書き出す。

申告：d は仮数の上位 13 桁（16 進）と指数から作る表示用の値（7 桁程度）。割り算は読出しの比（log の差）だけ。
使い方: python3 readout_final_state_dominant_cells_block_structure_20261213.py <state.tri2> --block 8 --thresholds 1,8,64,512,2048 --tag n64_tau5000
"""
import argparse
import collections
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "三次元正方配列の積と自己無撞着_20261127"))


def read_state(path):
    N = tau = None
    cells = []
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            c = line[0]
            if c == "#":
                continue
            if c.isalpha():
                key, _, val = line.partition(" ")
                if key == "N":
                    N = int(val)
                elif key == "TAU":
                    tau = int(val)
                continue
            a, b, c2, tok, e2 = line.split()
            neg = tok[0] == "-"
            if neg:
                tok = tok[1:]
            mant, _, e16 = tok.partition("@")
            hx = mant[2:15]
            m = int(hx, 16)
            if m == 0:
                continue
            cells.append((int(a), int(b), int(c2), -1 if neg else 1, 4 * int(e16) + int(e2), math.log2(m) - 4 * len(hx)))
    return N, tau, cells


def o8_table():
    from bm_product_algebra_tables_v0 import make_mult_table
    T = make_mult_table(8)
    out = {}
    for a in range(8):
        for b in range(8):
            for c in range(8):
                v = T[a][b][c]
                if v != 0:
                    out[(a, b, c)] = 1 if v > 0 else -1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("--block", type=int, default=8)
    ap.add_argument("--thresholds", default="1,8,64,512,2048")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--list-threshold", type=float, default=None, help="この d 以下のマスを全部書き出す")
    args = ap.parse_args()
    N, tau, cells = read_state(args.state)
    B = args.block
    emax = max(c[4] for c in cells)
    rel = [float(c[4] - emax) + c[5] if (emax - c[4]) < 10**30 else -1e30 for c in cells]
    top = max(rel)
    d = [top - r for r in rel]
    out_dir = os.path.join(HERE, "results")
    base = os.path.join(out_dir, f"readout_final_state_dominant_cells_block_structure_20261213_{args.tag}")
    L = []
    P = L.append
    P(f"# {os.path.basename(__file__)} {os.path.relpath(args.state, HERE)} --block {B} --tag {args.tag}")
    P(f"# sha256 {hashlib.sha256(open(args.state, 'rb').read()).hexdigest()}")
    P(f"N={N} tau={tau} 0 でないマス {len(cells)}")
    ds = sorted(d)
    P("")
    P("d（最大から何ビット下か）を小さい順に並べたときの、大きなすき間（10 ビット以上、上位 30 個まで）：")
    gaps = [(ds[i + 1] - ds[i], i + 1, ds[i], ds[i + 1]) for i in range(len(ds) - 1) if ds[i + 1] - ds[i] >= 10]
    for g, n, lo, hi in gaps[:30]:
        P(f"  上から {n} 個目までが d <= {lo:.4f}、次は d = {hi:.4f}（すき間 {g:.4f}）")
    P(f"  d の最大 {ds[-1]:.6g}")
    P("")
    P("d の値の種類（小数 3 桁に丸めて、小さい順に 40 種類まで）：個数")
    cnt = collections.Counter(round(x, 3) for x in d)
    for v in sorted(cnt)[:40]:
        P(f"  d={v:.3f}: {cnt[v]}")
    o8 = o8_table()
    ths = [float(x) for x in args.thresholds.split(",")]
    summary = {}
    for th in ths:
        sel = [(c, dd) for c, dd in zip(cells, d) if dd <= th]
        P("")
        P(f"== d <= {th:g} のマス {len(sel)} 個 ==")
        blocks = collections.defaultdict(list)
        for c, dd in sel:
            blocks[(c[0] // B, c[1] // B, c[2] // B)].append((c[0] % B, c[1] % B, c[2] % B, c[3], dd))
        sizes = collections.Counter(len(v) for v in blocks.values())
        P(f"  外側の区画（添字 // {B}）の数 {len(blocks)}、区画ごとの個数の分布 {dict(sorted(sizes.items()))}")
        if N // B == 8:
            same = set(blocks) == set(o8)
            P(f"  外側の区画の集合が O8 の 0 でないマス 64 個と一致：{same}"
              f"（共通 {len(set(blocks) & set(o8))}、状態だけ {len(set(blocks) - set(o8))}、O8 だけ {len(set(o8) - set(blocks))}）")
        for leg in range(3):
            P(f"  内側の添字（脚 {leg + 1}）の集合：{sorted(set(x[leg] for v in blocks.values() for x in v))}")
        shapes = collections.Counter()
        for key, v in blocks.items():
            shapes[(tuple(sorted(set(x[0] for x in v))), tuple(sorted(set(x[1] for x in v))), tuple(sorted(set(x[2] for x in v))))] += 1
        P(f"  区画の中の内側の添字の集合（脚 1 / 脚 2 / 脚 3）の種類 {len(shapes)}：")
        for s, n in shapes.most_common(40):
            P(f"    {s[0]} / {s[1]} / {s[2]}：{n} 区画")
        summary[str(th)] = dict(count=len(sel), blocks=len(blocks), sizes=dict(sizes))
    lt = args.list_threshold
    if lt is not None:
        rows = ["I\tJ\tK\ti_in\tj_in\tk_in\tsign\td\to8_sign_outer\to8_sign_inner"]
        for c, dd in sorted(zip(cells, d), key=lambda t: (t[0][0] // B, t[0][1] // B, t[0][2] // B, t[0][0], t[0][1], t[0][2])):
            if dd <= lt:
                ko = (c[0] // B, c[1] // B, c[2] // B)
                ki = (c[0] % B, c[1] % B, c[2] % B)
                rows.append("\t".join(map(str, (*ko, *ki, c[3], f"{dd:.6f}", o8.get(ko, 0) if N // B == 8 else "", o8.get(ki, 0) if B == 8 else ""))))
        open(base + "_cells.tsv", "w", encoding="utf-8").write("\n".join(rows) + "\n")
        P("")
        P(f"d <= {lt:g} のマス {len(rows) - 1} 個を {os.path.basename(base)}_cells.tsv に書いた")
    open(base + ".txt", "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(dict(N=N, tau=tau, nonzero=len(cells), summary=summary), open(base + ".json", "w"), ensure_ascii=False, indent=1)
    print("\n".join(L))


if __name__ == "__main__":
    main()
