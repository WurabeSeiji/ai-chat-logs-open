#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""残った 2×2×2（実数 8 個）を、大きい数の体系から順に読めるか調べる（2026-12-13）。

木原さんの指示：「大きい方から逆順によめるか調べてください。複数の読み方が成立する可能性もありますし、
当然実数８個としては必ずよめます」

状態ファイルは読むだけ。エンジンの走行はしない。乱数は使わない。

「読める」の判定（申告。ここで置いた基準）：
  その数の体系の積・共役だけで、1 歩の Tri が書けること。
  書けるなら、その体系の自己同型（積と共役を保つ変換）は Tri の対称性になっていなければならない。
  そこで、2×2×2 の Tri の対称性を全部求め（A 部）、体系ごとに必要な自己同型が入るかを見る。
  あわせて、書ける場合は式を厳密に確かめる（B 部）。実際の状態の 8 個で確かめる（C 部）。

A 部：2×2×2 の Tri（8 変数の 3 次の写像 F）の対称性を厳密に求める。
      8×8 行列の組 (A, B) で、すべての W について  dF_W[A W] = B F(W)  となるもの全部（有理数の連立 1 次方程式）。
B 部：恒等式を記号で確かめる。
      中央の脚で切った 2 枚を M_0, M_1（2×2 実行列）として  Tri: M_j → Σ_p M_p M_j M_p。
      X = M_0 + i M_1（2×2 複素行列）として  X → (X X X̄ + X̄ X X)/2  （X̄ は成分ごとの複素共役）。
C 部：状態ファイルの 8 個を全桁で読み、
      (1) 8 個の間の等式、(2) 各読み方での量、(3) 2 つの複素数 ξ± への分解と不変量、
      (4) 保存した 2 つの歩の間で「位相の差が 1 歩ごとに 3 倍」が成り立つか、を見る。

使い方: python3 readout_final_state_eight_reals_readings_20261213.py
"""
import itertools
import json
import os
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ENG = os.path.join(HERE, "unified_engine_v2")
N64 = os.path.join(ENG, "bigexp_v0_1", "runs", "n64_bg_generation_states_to_tau5000_20261212", "I1_prec512", "states")
N512a = os.path.join(ENG, "bigexp_v0_3_sparse_fullsave", "runs", "n512_uniform_thin_seed_tau5000_20261212", "stage1_tau0_to_400", "states")
N512b = os.path.join(ENG, "bigexp_v0_3_sparse_fullsave", "runs", "n512_uniform_thin_seed_tau5000_20261212", "stage2_tau400_to_5000", "states")
OUT = os.path.join(HERE, "results", "readout_final_state_eight_reals_readings_20261213")
L = []


def P(s=""):
    L.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- A 部・B 部（記号、厳密）
def tri_sym(W):
    """W[i][j][k]（2×2×2）に Tri を 1 回。Tri_ijk = Σ_pqr W_ipq W_qjr W_rpk。"""
    R = range(2)
    return [[[sp.expand(sum(W[i][p][q] * W[q][j][r] * W[r][p][k] for p in R for q in R for r in R))
              for k in R] for j in R] for i in R]


def part_AB():
    w = sp.symbols("w0:8")
    W = [[[w[4 * i + 2 * j + k] for k in range(2)] for j in range(2)] for i in range(2)]
    F3 = tri_sym(W)
    F = [F3[i][j][k] for i in range(2) for j in range(2) for k in range(2)]
    P("== B 部：恒等式（記号、厳密） ==")
    M = [sp.Matrix(2, 2, lambda i, k, j=j: W[i][j][k]) for j in range(2)]
    ok1 = True
    for j in range(2):
        Mj = sum((M[p] * M[j] * M[p] for p in range(2)), sp.zeros(2, 2))
        for i in range(2):
            for k in range(2):
                ok1 &= sp.expand(Mj[i, k] - F3[i][j][k]) == 0
    P(f"  Tri は「M_j → Σ_p M_p M_j M_p」（M_0, M_1 は中央の脚で切った 2×2 実行列）：{ok1}")
    X = M[0] + sp.I * M[1]
    Xb = M[0] - sp.I * M[1]
    Xn = (X * X * Xb + Xb * X * X) / 2
    Fx = sp.Matrix(2, 2, lambda i, k: F3[i][0][k] + sp.I * F3[i][1][k])
    ok2 = all(sp.expand(Xn[i, k] - Fx[i, k]) == 0 for i in range(2) for k in range(2))
    P(f"  X = M_0 + i M_1（2×2 複素行列）で「X → (X X X̄ + X̄ X X)/2」：{ok2}")
    # ハミルトンの四元数 2 個（脚 2 で切った 2 枚を、成分の並び (i,k) = (0,0),(0,1),(1,0),(1,1) で四元数と読む）で
    # 同じ形の式 q_j → Σ_p q_p q_j q_p になるか（ならないことの確認）
    def qmul(a, b):
        a0, a1, a2, a3 = a
        b0, b1, b2, b3 = b
        return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
                a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0)
    q = [(W[0][j][0], W[0][j][1], W[1][j][0], W[1][j][1]) for j in range(2)]
    same = True
    for j in range(2):
        acc = [0, 0, 0, 0]
        for p in range(2):
            t = qmul(qmul(q[p], q[j]), q[p])
            acc = [x + y for x, y in zip(acc, t)]
        tgt = (F3[0][j][0], F3[0][j][1], F3[1][j][0], F3[1][j][1])
        same &= all(sp.expand(x - y) == 0 for x, y in zip(acc, tgt))
    P(f"  同じ 4 成分をハミルトンの四元数と読んで「q_j → Σ_p q_p q_j q_p」と一致するか：{same}")

    P("")
    P("== A 部：2×2×2 の Tri の対称性（厳密） ==")
    a = sp.symbols("a0:64")
    b = sp.symbols("b0:64")
    A = sp.Matrix(8, 8, a)
    B = sp.Matrix(8, 8, b)
    wv = sp.Matrix(w)
    Jac = sp.Matrix(F).jacobian(wv)
    expr = Jac * (A * wv) - B * sp.Matrix(F)
    eqs = []
    for c in range(8):
        poly = sp.Poly(sp.expand(expr[c]), *w)
        eqs.extend(poly.coeffs())
    unknowns = list(a) + list(b)
    Mx, _ = sp.linear_eq_to_matrix(eqs, unknowns)
    ns = Mx.nullspace()
    P(f"  (A, B) の解の空間の次元：{len(ns)}")
    As = [sp.Matrix(8, 8, list(v[:64])) for v in ns]
    Bs = [sp.Matrix(8, 8, list(v[64:])) for v in ns]
    rankA = sp.Matrix([list(x) for x in As]).rank()
    P(f"  A の張る空間の次元：{rankA}（A = 0 で B ≠ 0 の解は {len(ns) - rankA} 個）")
    # 既知の生成元：脚 1 に g・脚 3 に −g^T（g は 2×2）、脚 2 に回転、全体の定数倍
    I2 = sp.eye(2)
    K = sp.kronecker_product
    Jm = sp.Matrix([[0, 1], [-1, 0]])
    gens = {}
    for name, g in (("h", sp.Matrix([[1, 0], [0, -1]])), ("s", sp.Matrix([[0, 1], [1, 0]])), ("J", Jm)):
        gens[f"脚1・3 に {name}"] = K(g, I2, I2) - K(I2, I2, g.T)
    gens["脚2 に J（2 枚の回転）"] = K(I2, Jm, I2)
    gens["全体の定数倍"] = sp.eye(8)
    basisA = sp.Matrix([list(x) for x in As]).T          # 64 × 解の数
    for name, G in gens.items():
        aug = basisA.row_join(sp.Matrix(64, 1, list(G)))
        P(f"  既知の生成元「{name}」は解に入る：{aug.rank() == basisA.rank()}")
    Gm = sp.Matrix([list(G) for G in gens.values()]).T
    P(f"  既知の生成元 5 個の階数 {Gm.rank()}、解の A の空間と一致：{Gm.rank() == rankA and Gm.row_join(basisA).rank() == rankA}")
    # コンパクトな部分（反対称な A）の次元
    sym_rows = []
    cs = sp.symbols("c0:%d" % len(gens))
    comb = sum((c * G for c, G in zip(cs, gens.values())), sp.zeros(8, 8))
    eq_anti = [comb[i, j] + comb[j, i] for i in range(8) for j in range(i, 8)]
    Ma, _ = sp.linear_eq_to_matrix(eq_anti, cs)
    P(f"  そのうち回転（反対称な A）の空間の次元：{len(Ma.nullspace())}"
      f"（ハミルトンの四元数には 3、八元数には 14 が要る）")
    # キリング形式の符号（脚1・3 の 3 個が生成する部分）
    g3 = [gens["脚1・3 に h"], gens["脚1・3 に s"], gens["脚1・3 に J"]]
    def coords(Mat):
        sol = sp.Matrix([list(x) for x in g3]).T.gauss_jordan_solve(sp.Matrix(64, 1, list(Mat)))[0]
        return list(sol)
    ad = []
    for x in g3:
        ad.append(sp.Matrix([coords(x * y - y * x) for y in g3]).T)
    kil = sp.Matrix(3, 3, lambda i, j: (ad[i] * ad[j]).trace())
    ev = sorted(kil.eigenvals().items())
    P(f"  脚 1・3 の 3 個のキリング形式の固有値：{ev}（正 2・負 1 なら sl(2,R)、全部負なら su(2)）")
    return dict(identity_slices=bool(ok1), identity_complex_matrix=bool(ok2), hamilton_same=bool(same),
                sym_dim=len(ns), sym_dim_A=int(rankA), compact_dim=len(Ma.nullspace()),
                killing_eigs=[[str(k), int(v)] for k, v in ev])


# ---------------------------------------------------------------- C 部（データ、全桁）
def read_cells(path, wanted):
    """wanted = {(i,j,k)}。戻り値 {(i,j,k): (符号つき整数の仮数, 16 進の桁数, 2 の指数)}。"""
    got = {}
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            c = line[0]
            if c == "#" or c.isalpha():
                continue
            sp1 = line.find(" ")
            sp2 = line.find(" ", sp1 + 1)
            sp3 = line.find(" ", sp2 + 1)
            key = (int(line[:sp1]), int(line[sp1 + 1:sp2]), int(line[sp2 + 1:sp3]))
            if key not in wanted:
                continue
            tok, e2 = line[sp3 + 1:].split()
            neg = tok[0] == "-"
            if neg:
                tok = tok[1:]
            mant, _, e16 = tok.partition("@")
            hx = mant[2:]
            m = int(hx, 16)
            got[key] = (-m if neg else m, len(hx), 4 * int(e16) + int(e2))
            if len(got) == len(wanted):
                break
    return got


def block_values(path, base, inner):
    """区画（外側の添字 base、内側の添字 inner = (脚1 の 2 個, 脚2 の 2 個, 脚3 の 2 個)）の 8 個を、
    最大の指数を基準にした mpf で返す。W[a][b][c]、a,b,c ∈ {0,1}。"""
    wanted = {}
    for a in range(2):
        for b in range(2):
            for c in range(2):
                wanted[(base[0] + inner[0][a], base[1] + inner[1][b], base[2] + inner[2][c])] = (a, b, c)
    got = read_cells(path, set(wanted))
    if len(got) != 8:
        sys.exit(f"8 個そろわない：{path} {len(got)}")
    emax = max(e - 4 * n for (m, n, e) in got.values())
    W = [[[None] * 2 for _ in range(2)] for _ in range(2)]
    digits = set()
    for key, (m, n, e) in got.items():
        a, b, c = wanted[key]
        W[a][b][c] = mp.mpf(m) * mp.mpf(2) ** (e - 4 * n - emax)
        digits.add(n)
    return W, sorted(digits)


def tri_num(W):
    R = range(2)
    return [[[sum(W[i][p][q] * W[q][j][r] * W[r][p][k] for p in R for q in R for r in R) for k in R] for j in R] for i in R]


def xi_pm(W):
    """M_p = a_p I + b_p Jm（Jm = [[0,1],[-1,0]]）のとき、X = M_0 + i M_1 の 2 つの固有値。"""
    a0, b0 = W[0][0][0], W[0][0][1]
    a1, b1 = W[0][1][0], W[0][1][1]
    return mp.mpc(a0 - b1, b0 + a1), mp.mpc(a0 + b1, a1 - b0)


def angle_diff(x, y):
    d = (x - y) / (2 * mp.pi)
    return (d - mp.nint(d)) * 2 * mp.pi


def nb(x):
    """|x| が 2 の何乗か（0 なら '−∞'）。"""
    x = abs(x)
    return "-inf" if x == 0 else mp.nstr(mp.log(x, 2), 8)


def part_C():
    mp.mp.prec = 2400
    P("")
    P("== C 部：状態ファイルの 8 個（全桁） ==")
    series = [
        ("N=64", N64, (0, 0, 0), ((2, 3), (0, 1), (2, 3)), [400, 1000, 3000, 4500, 4750, 5000]),
        ("N=512 区画(55,0,55)", None, (55 * 8, 0, 55 * 8), ((4, 5), (0, 1), (4, 5)),
         [400, 500, 1000, 1250, 1500, 1750, 2000, 2250, 2500, 2750, 3000]),
    ]
    out = {}
    for name, d, base, inner, taus in series:
        P("")
        P(f"-- {name}、内側の添字 脚1 {inner[0]} / 脚2 {inner[1]} / 脚3 {inner[2]} --")
        rows = []
        prev = None
        for tau in taus:
            if d is None:
                path = os.path.join(N512a if tau < 400 else N512b, f"state_tau_{tau:06d}.tri2")
                if not os.path.exists(path):
                    path = os.path.join(N512a, f"state_tau_{tau:06d}.tri2")
            else:
                path = os.path.join(d, f"state_tau_{tau:06d}.tri2")
            if not os.path.exists(path):
                P(f"  τ={tau}：ファイルなし")
                continue
            W, digits = block_values(path, base, inner)
            a0, b0, a1, b1 = W[0][0][0], W[0][0][1], W[0][1][0], W[0][1][1]
            big = max(abs(W[a][b][c]) for a in range(2) for b in range(2) for c in range(2))
            # (1) 8 個の間の等式（全桁）
            e1 = [abs(W[1][0][1] - a0) / big, abs(W[1][0][0] + b0) / big, abs(W[1][1][1] - a1) / big, abs(W[1][1][0] + b1) / big]
            # (3) ξ± と 1 歩の式の確認
            xp, xm = xi_pm(W)
            W2 = tri_num(W)
            xp2, xm2 = xi_pm(W2)
            law = max(abs(xp2 - xp * xp * mp.conj(xm)) / abs(xp2), abs(xm2 - xm * xm * mp.conj(xp)) / abs(xm2))
            e2 = [abs(W2[1][0][1] - W2[0][0][0]), abs(W2[1][0][0] + W2[0][0][1])]
            tp, tm = mp.arg(xp), mp.arg(xm)
            row = dict(tau=tau, hex_digits=digits,
                       eq_bits=[nb(x) for x in e1],
                       a0=mp.nstr(a0, 20), b0=mp.nstr(b0, 20), a1=mp.nstr(a1, 20), b1=mp.nstr(b1, 20),
                       log2_ratio_xi=mp.nstr(mp.log(abs(xp) / abs(xm), 2), 30),
                       theta_sum=mp.nstr(angle_diff(tp + tm, 0), 30),
                       theta_diff=mp.nstr(angle_diff(tp - tm, 0), 30),
                       law_bits=nb(law))
            P(f"  τ={tau}（仮数 {digits} 桁）")
            P(f"    8 個：(a0, b0 / −b0, a0)、(a1, b1 / −b1, a1) の形からのずれ（2 の何乗か）：{row['eq_bits']}")
            P(f"    a0={row['a0']}  b0={row['b0']}  a1={row['a1']}  b1={row['b1']}（最大の指数を基準）")
            P(f"    ξ+ = (a0−b1) + i(b0+a1)、ξ− = (a0+b1) + i(a1−b0)：log2(|ξ+|/|ξ−|) = {row['log2_ratio_xi']}")
            P(f"    位相の和 θ+ + θ− = {row['theta_sum']}、位相の差 θ+ − θ− = {row['theta_diff']}")
            P(f"    この 8 個に Tri を 1 回かけて「ξ± → ξ±² × conj(ξ∓)」と比べた相対差（2 の何乗か）：{row['law_bits']}")
            # (2) 読み方ごとの量
            sq = lambda xs: sum(x * x for x in xs)
            q_leg2 = [[W[i][j][k] for i in range(2) for k in range(2)] for j in range(2)]
            q_leg1 = [[W[i][j][k] for j in range(2) for k in range(2)] for i in range(2)]
            q_leg3 = [[W[i][j][k] for i in range(2) for j in range(2)] for k in range(2)]
            for nm, qq in (("脚2", q_leg2), ("脚1", q_leg1), ("脚3", q_leg3)):
                n0, n1 = sq(qq[0]), sq(qq[1])
                dot = sum(x * y for x, y in zip(qq[0], qq[1]))
                row[f"quat_{nm}"] = dict(log2_norm_ratio=mp.nstr(mp.log(n1 / n0, 2), 20), cos=mp.nstr(dot / mp.sqrt(n0 * n1), 20))
                P(f"    4 個ずつ 2 組（{nm} で分ける）：ノルムの比 log2 = {row[f'quat_{nm}']['log2_norm_ratio']}、"
                  f"2 組のなす角の cos = {row[f'quat_{nm}']['cos']}")
            # (4) 3 倍則
            if prev is not None:
                ptau, ptp, ptm, plr = prev
                dt = tau - ptau
                pred = (ptp - ptm) * mp.mpf(3) ** dt
                err = angle_diff(tp - tm, pred)
                errs = angle_diff(tp + tm, ptp + ptm)
                dl = mp.log(abs(xp) / abs(xm), 2) - plr
                row["triple_check"] = dict(from_tau=ptau, steps=dt, diff_err_bits=nb(err), sum_err_bits=nb(errs), ratio_err_bits=nb(dl))
                ok3 = dt * 1.585 < 400      # 3^dt が 512 ビットの仮数を超えると、3 倍則は読めない
                row["triple_check"]["readable"] = ok3
                P(f"    τ={ptau} から {dt} 歩：位相の差が 3^{dt} 倍（2π を法）からのずれ "
                  + (f"2^{nb(err)}" if ok3 else "（3^歩数 が仮数 512 ビットを超えるので読めない）") + "、"
                  f"位相の和の変化 2^{nb(errs)}、log2(|ξ+|/|ξ−|) の変化 2^{nb(dl)}")
            prev = (tau, tp, tm, mp.log(abs(xp) / abs(xm), 2))
            rows.append(row)
        out[name] = rows
    return out


def main():
    t0 = time.time()
    P(f"# {os.path.basename(__file__)}")
    res = dict(AB=part_AB())
    P(f"  （A・B 部 {time.time() - t0:.1f} 秒）")
    res["C"] = part_C()
    P("")
    P(f"所要 {time.time() - t0:.1f} 秒")
    open(OUT + ".txt", "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(res, open(OUT + ".json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
