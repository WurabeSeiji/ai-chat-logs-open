#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N = 512 の保存済み状態から、内側の 8×8×8 の因子を取り出して読む。2026-12-14

問い（木原さん、12/14）: c の図で τ = 33 に谷があるのはなぜか。τ = 34〜356 の揺れている区間は何か。

読み方（新しい走行はしない。保存済みの状態ファイルを読むだけ）:
  1. 外側の添字 (i//8, j//8, k//8) が (0,0,0) の区画の 8×8×8 を C とする。
  2. 外側の添字が {0,1}×{0,1}×{0,1} の範囲で、0 でない区画がどれも「C の定数倍」になっているかを見る
     （状態が 外側 ⊗ C の形かどうかの確認。全区画は見ていない）。
  3. C だけで c_C = log2 Σ Tri(C)² − 3·log2 Σ C² を計算し、軌跡からの実測 c(τ+1) + 2a と比べる
     （a = 12 − 2·log2 6。外側の O8⊗O8 の分が −2a なら一致するはず）。
  4. C を P（τ = 0 の表の 64 個の位置）と Q（それ以外の位置）に分け、Tri(P+Q) を Q の次数で
     T0（PPP）, T1（Q が 1 個）, T2, T3（QQQ）に分けて、Σ(T0+T1+T2+T3)² の内訳（2 乗の項と交差項）を出す。
     全部 (ΣC²)³ で割った値で出す（これは読出しのための割り算。状態には触らない）。
  5. C の 0 でないマスを「最大から何ビット下か」で段に分けて数える。

入力:
  unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212/stage*/states
  results/readout_sum_of_squares_step_increment_from_trajectory_20261214_N512.tsv
出力:
  results/readout_inner_8x8x8_factor_tri_decomposition_20261214.txt / .tsv / .json
使い方: python3 readout_inner_8x8x8_factor_tri_decomposition_20261214.py
"""
import csv
import json
import os
import sys
import time

import mpmath as mp

mp.mp.prec = 700
HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, "unified_engine_v2", "bigexp_v0_3_sparse_fullsave", "runs",
                   "n512_uniform_thin_seed_tau5000_20261212")
DIRS = [os.path.join(RUN, "stage1_tau0_to_400", "states"), os.path.join(RUN, "stage2_tau400_to_5000", "states")]
RES = os.path.join(HERE, "results")
OUT = os.path.join(RES, "readout_inner_8x8x8_factor_tri_decomposition_20261214")
TAUS = [0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 80, 90, 100, 150, 200, 250, 300, 350, 375, 400]
B = 8


def state_path(tau):
    for d in DIRS:
        p = os.path.join(d, f"state_tau_{tau:06d}.tri2")
        if os.path.exists(p):
            return p
    return None


def read_low_cells(path, lim):
    """i, j, k < lim のマスを全部読む。戻り値 {(i,j,k): (符号つき仮数の整数, 2 の指数)}。値 = m·2^e。"""
    got = {}
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            c = line[0]
            if c == "#" or c.isalpha():
                continue
            s1 = line.find(" ")
            i = int(line[:s1])
            if i >= lim:
                break                       # ファイルは i の昇順
            s2 = line.find(" ", s1 + 1)
            s3 = line.find(" ", s2 + 1)
            j = int(line[s1 + 1:s2])
            k = int(line[s2 + 1:s3])
            if j >= lim or k >= lim:
                continue
            tok, e2 = line[s3 + 1:].split()
            neg = tok[0] == "-"
            if neg:
                tok = tok[1:]
            mant, _, e16 = tok.partition("@")
            hx = mant[2:]
            m = int(hx, 16)
            if m == 0:
                continue
            got[(i, j, k)] = (-m if neg else m, 4 * int(e16) + int(e2) - 4 * len(hx))
    return got


def to_mpf(cells):
    emax = max(e + m.bit_length() for m, e in ((abs(m), e) for m, e in cells.values()))
    return {key: mp.mpf(m) * mp.mpf(2) ** (e - emax) for key, (m, e) in cells.items()}


def tri3(X, Y, Z):
    """M(X,Y,Z)_{ijk} = Σ_{p,q,r} X_{ipq} Y_{qjr} Z_{rpk}（疎な辞書）。Tri(T) = M(T,T,T)。"""
    Yq = {}
    for (q, j, r), v in Y.items():
        Yq.setdefault(q, []).append((j, r, v))
    Zrp = {}
    for (r, p, k), v in Z.items():
        Zrp.setdefault((r, p), []).append((k, v))
    out = {}
    for (i, p, q), x in X.items():
        for j, r, y in Yq.get(q, ()):
            xy = x * y
            for k, z in Zrp.get((r, p), ()):
                key = (i, j, k)
                out[key] = out.get(key, 0) + xy * z
    return out


def add(*ds):
    out = {}
    for d in ds:
        for k, v in d.items():
            out[k] = out.get(k, 0) + v
    return out


def dot(A, Bd):
    if len(A) > len(Bd):
        A, Bd = Bd, A
    return sum((v * Bd[k] for k, v in A.items() if k in Bd), mp.mpf(0))


def log2(x):
    return mp.log(x) / mp.log(2)


def main():
    meas = {}
    with open(os.path.join(RES, "readout_sum_of_squares_step_increment_from_trajectory_20261214_N512.tsv"), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meas[int(row["tau"])] = float(row["c"])
    a = 12 - 2 * log2(mp.mpf(6))
    lines = ["# readout_inner_8x8x8_factor_tri_decomposition_20261214.py",
             f"# a = 12 - 2 log2 6 = {mp.nstr(a, 18)}",
             "# c_C(tau) = log2 sum Tri(C)^2 - 3 log2 sum C^2, C = inner 8x8x8 of outer block (0,0,0) at step tau",
             "# measured c(tau+1) is the increment of the step tau -> tau+1 from the trajectory",
             "# S_ab = <T_a, T_b> / (sum C^2)^3 ; T_a = part of Tri(P+Q) with a factors of Q ; total = sum of all S_ab",
             ""]
    rows = []
    P_support = None
    t0 = time.time()
    for tau in TAUS:
        path = state_path(tau)
        if path is None:
            continue
        raw = read_low_cells(path, 2 * B)
        blocks = {}
        for (i, j, k), v in raw.items():
            blocks.setdefault((i // B, j // B, k // B), {})[(i % B, j % B, k % B)] = v
        if (0, 0, 0) not in blocks:
            sys.exit(f"区画 (0,0,0) が空: tau={tau}")
        C = to_mpf(blocks[(0, 0, 0)])
        # 2. 他の区画が C の定数倍か
        worst = None
        nb = 0
        for key, blk in blocks.items():
            if key == (0, 0, 0):
                continue
            nb += 1
            Bm = to_mpf(blk)
            if set(Bm) != set(C):
                worst = mp.inf
                continue
            ref = max(C, key=lambda kk: abs(C[kk]))
            s = Bm[ref] / C[ref]
            dev = max(abs(Bm[kk] / (s * C[kk]) - 1) for kk in C)
            dv = log2(dev) if dev != 0 else -mp.inf
            worst = dv if worst is None else max(worst, dv)
        # 3. c_C
        n2 = sum(v * v for v in C.values())
        T = tri3(C, C, C)
        cC = log2(sum(v * v for v in T.values())) - 3 * log2(n2)
        m = meas.get(tau + 1)
        # 5. 段
        vmax = max(abs(v) for v in C.values())
        ds = sorted(float(log2(vmax / abs(v))) for v in C.values())
        levels = {}
        for d in ds:
            levels[round(d, 2)] = levels.get(round(d, 2), 0) + 1
        within = [sum(1 for d in ds if d <= b) for b in (1, 8, 32)]
        # 4. P / Q
        if P_support is None:
            # τ = 0 の表の位置 = 最大と同じ大きさのマス（種のマスは小さい）
            P_support = {k for k, v in C.items() if abs(v) > vmax / 2}
        Pd = {k: v for k, v in C.items() if k in P_support}
        Qd = {k: v for k, v in C.items() if k not in P_support}
        parts = [None] * 4
        parts[0] = tri3(Pd, Pd, Pd)
        parts[1] = add(tri3(Qd, Pd, Pd), tri3(Pd, Qd, Pd), tri3(Pd, Pd, Qd))
        parts[2] = add(tri3(Qd, Qd, Pd), tri3(Qd, Pd, Qd), tri3(Pd, Qd, Qd))
        parts[3] = tri3(Qd, Qd, Qd)
        n6 = n2 ** 3
        S = [[dot(parts[x], parts[y]) / n6 for y in range(4)] for x in range(4)]
        total = sum(S[x][y] for x in range(4) for y in range(4))
        diag = sum(S[x][x] for x in range(4))
        cross = total - diag
        qfrac = sum(v * v for v in Qd.values()) / n2
        row = dict(tau=tau, cells=len(C), other_blocks=nb,
                   product_dev_log2=(None if worst is None else float(worst)),
                   c_C=float(cC), measured_next=m, measured_plus_2a=(None if m is None else float(m + 2 * a)),
                   diff=(None if m is None else float(cC - (m + 2 * a))),
                   within_1_8_32=within, n_levels=len(levels),
                   Q_fraction=float(qfrac), log2_total=float(log2(total)),
                   diag=float(diag), cross=float(cross),
                   S=[[float(S[x][y]) for y in range(4)] for x in range(4)])
        rows.append(row)
        print(f"tau={tau} cells={len(C)} c_C={float(cC):.9f} meas+2a={row['measured_plus_2a']} "
              f"Qfrac={float(qfrac):.3e} diag={float(diag):.3e} cross={float(cross):.3e} ({time.time()-t0:.0f}s)", flush=True)

    lines.append("tau  cells  other_blocks  log2(max dev from 'constant multiple of C')  c_C  measured c(tau+1)+2a  c_C - that   cells within 1/8/32 bits of max")
    for r in rows:
        lines.append(f"{r['tau']:>4} {r['cells']:>5} {r['other_blocks']:>3}  {r['product_dev_log2']!s:>22}  {r['c_C']:.12f}  "
                     f"{('%.12f' % r['measured_plus_2a']) if r['measured_plus_2a'] is not None else '-':>16}  "
                     f"{('%.3e' % r['diff']) if r['diff'] is not None else '-':>10}   {r['within_1_8_32']}")
    lines.append("")
    lines.append("Decomposition of sum Tri(C)^2 / (sum C^2)^3 by the number of Q factors (P = the 64 cells of the tau=0 table, Q = the rest)")
    lines.append("tau  Q share of sum C^2   total   sum of squares (diag)   sum of cross terms   |  S00  S11  S22  S33  |  2*S01  2*S02  2*S03  2*S12  2*S13  2*S23")
    for r in rows:
        S = r["S"]
        lines.append(f"{r['tau']:>4}  {r['Q_fraction']:.6e}  {2 ** r['log2_total']:.6e}  {r['diag']:.6e}  {r['cross']:+.6e}  |  "
                     + "  ".join(f"{S[x][x]:.4e}" for x in range(4)) + "  |  "
                     + "  ".join(f"{2 * S[x][y]:+.4e}" for x in range(4) for y in range(x + 1, 4)))
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(dict(a=mp.nstr(a, 30), rows=rows), f, indent=1, ensure_ascii=False)
    with open(OUT + ".tsv", "w", encoding="utf-8") as f:
        f.write("tau\tcells\tc_C\tmeasured_plus_2a\tdiff\tQ_fraction\ttotal\tdiag\tcross\tS00\tS11\tS22\tS33\tS01x2\tS02x2\tS03x2\tS12x2\tS13x2\tS23x2\n")
        for r in rows:
            S = r["S"]
            f.write("\t".join(str(x) for x in [r["tau"], r["cells"], r["c_C"], r["measured_plus_2a"], r["diff"], r["Q_fraction"],
                                                2 ** r["log2_total"], r["diag"], r["cross"]]
                              + [S[x][x] for x in range(4)] + [2 * S[x][y] for x in range(4) for y in range(x + 1, 4)]) + "\n")
    print("wrote", os.path.relpath(OUT + ".txt", HERE))


if __name__ == "__main__":
    main()
