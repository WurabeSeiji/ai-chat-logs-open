#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：種ありの 2×2×2（スカスカ N=8、正規化なし）で、小さい値が 1 歩で何倍に育つか。粒の計算（readout_growth_per_step_of_small_values_outside_…py）と同じ写像・同じ数え方。新しい走行はしない。2026-12-23
【置き換え済み】保存の無い歩を倍精度で補い、F の式は一部の成分を省いた近似である。厳密な計算は check_exact_rule_of_the_2x2x2_…_multiprecision_20261223.py。やり直しの記録として残す。
使う状態: 正式なエンジンが保存した runs/five_ways_20261222/none/sparse_n8__noseed（基準）と sparse_n8__seed（隣の 3 マスを 17/16 倍）。
  保存の無い歩は、直前の保存した状態から定義どおりの和（倍精度）で進め、次の保存した状態と比べる（差を書く）。100 歩まで。
1 歩の写像 J: δ' = [Tri(δ,T,T) + Tri(T,δ,T) + Tri(T,T,δ)] / |Tri(T)|、|T| = 1。粒の大きさにあたるのは全体の大きさ。倍率 1 = 全体に対する比が変わらない。
  全体の大きさの方向（T 自身）は除く（J の後に次の状態の方向の成分を引く）。
読むもの:
  A 基準の状態: 2 歩の写像の固有値の大きさの平方根（1 歩あたりの倍率）。512 方向
  B 種ありの各歩: 同じもの（状態がゆっくり変わる間は、その時点の倍率と読める）。値がある 8 席の中と、残り 504 席に分ける（混ざる量も書く）
  C 種ありの状態と基準の状態のずれ |d|（大きさを 1 にそろえ、全体の符号を合わせる）と、その 1 歩あたりの伸び。基準での 1 次の写像だけで進めたときのずれと比べる
  D g = |Tri(T)| / |T|³（全体の伸び。寄与が全部そろうと最大の 1）
  E 100 歩まで続けて掛けたときの、1 歩あたりの平均の倍率の最大（区間ごと）
  F 板 j ごとの 2×2 を M_j = e_j·1 + b_j·J + s_j（1 = 単位行列、J = 90 度回転、s_j = 対角の和が 0 の対称な部分）に分け、二乗和の割合を読む（添字の基底の取り替え〔i と k は同じ回転、j は別の回転〕によらない量）
    式: M_0 = aZ + e·1, M_1 = bJ（Z = diag(1, −1)）は Tri で同じ形に移り、a' = a(a²+b²+3e²)、b' = −b(a²+b²−e²)、e' = e(3a²−b²+e²)。分数で厳密に確かめ、種ありの走行のある歩の割合から始めて比べる（1 の部分は、J の板に載る分 W を除いた残りを e とする。W は 0 とみなすので近似）
出力: runs/readout_growth_seeded_2x2x2_20261223/summary.txt、table.tsv
"""
import importlib, pathlib
import numpy as np
G = importlib.import_module("readout_growth_per_step_of_small_values_outside_one_pair_and_two_pairs_first_order_20261223"); G.N = N = 8; RO, tri, jac, state = G.RO, G.tri, G.jac, G.state
H = pathlib.Path(__file__).resolve().parent; F = H / "runs/five_ways_20261222/none"; OUT = H / "runs/readout_growth_seeded_2x2x2_20261223"; TXT, LAST = [], 100


def say(s):
    TXT.append(s); print(s, flush=True)


def path(d):
    """0..LAST+2 歩の状態（大きさ 1）。保存した歩は保存した状態に置き換える。戻り値: 状態、保存した歩での差の最大"""
    sv = {int(p.stem[-6:]) for p in (d / "states").glob("*.tri2")}; T = [state(d, 0)]; e = 0
    for t in range(1, LAST + 3):
        X = tri(T[-1], T[-1], T[-1]); X /= np.linalg.norm(X)
        if t in sv:
            Y = state(d, t); e = max(e, np.abs(X - Y).max()); X = Y
        T.append(X)
    return T, e


def step(T, U, idx):
    """T → U の 1 歩の写像を席 idx に限り、U の方向（全体の大きさ）を引いたもの"""
    J = jac(T); u = U.ravel(); J = J - np.outer(u, u @ J); return J[np.ix_(idx, idx)], J


def two(Ts, t, idx):
    a, A = step(Ts[t], Ts[t + 1], idx); b, B = step(Ts[t + 1], Ts[t + 2], idx); u = Ts[t].ravel()[idx]; P = np.eye(len(idx)) - np.outer(u, u) / max(u @ u, 1e-300) * (u @ u > .5); return np.sort(np.sqrt(np.abs(np.linalg.eigvals(b @ a @ P))))[::-1]


def cnt(r):
    return f"above 1.0001: {(r > 1.0001).sum()}, 1 (within 1e-4): {(np.abs(r - 1) <= 1e-4).sum()}, between 0.001 and 0.9999: {((r < .9999) & (r > 1e-3)).sum()}, below 0.001: {(r <= 1e-3).sum()}"


def main():
    OUT.mkdir(parents=True, exist_ok=True); B, eb = path(F / "sparse_n8__noseed"); S, es = path(F / "sparse_n8__seed"); say(f"steps filled in by the definition against the saved states, largest difference: no seed {eb:.1e}, seed {es:.1e}"); assert max(eb, es) < 1e-12
    m = B[0].ravel() != 0; i8, o = np.flatnonzero(m), np.flatnonzero(~m); assert len(i8) == 8 and all((T.ravel()[o] == 0).all() for T in S + B); mix = max(max(np.abs(jac(T)[np.ix_(i8, o)]).max(), np.abs(jac(T)[np.ix_(o, i8)]).max()) for T in S[:LAST:10]); say(f"mix between the 8 seats and the other 504 (first order): {mix:.1e}")
    say("A state without seed, factor per step (from the map of 2 steps)"); say("  8 seats:   " + cnt(two(B, 0, i8)) + "   largest " + f"{two(B, 0, i8)[0]:.6f}"); say("  504 seats: " + cnt(two(B, 0, o)) + "   largest " + f"{two(B, 0, o)[0]:.6f}")
    dv = lambda t: min((S[t] - s * B[t] for s in (1, -1)), key=np.linalg.norm).ravel(); d = [np.linalg.norm(dv(t)) for t in range(LAST + 1)]; g = [np.linalg.norm(tri(T, T, T)) for T in S]; v = dv(0)[i8]; lin = []
    for t in range(LAST + 1):
        lin.append(np.linalg.norm(v)); v = step(B[t], B[t + 1], i8)[0] @ v
    rows = ["tau\tdeviation\tdeviation_first_order_from_the_seedless_state\tgrowth_of_the_deviation_in_this_step\tg\tlargest_factor_8_seats\tabove_1_8_seats\tlargest_factor_504_seats\tabove_1_504_seats"]; say("B, C, D seeded state")
    for t in range(LAST + 1):
        a, b = two(S, t, i8), two(S, t, o); r = (t, d[t], lin[t], d[t + 1] / d[t] if t < LAST else np.nan, g[t], a[0], int((a > 1.0001).sum()), b[0], int((b > 1.0001).sum())); rows.append("\t".join(f"{x:.9g}" for x in r))
        if t in (0, 1, 2, 3, 4, 5) or t % 10 == 0 or 60 <= t <= 80 and t % 2 == 0:
            say(f"  step {t:3d}: deviation {d[t]:.5f} (first order {lin[t]:.5f}, this step x{r[3]:.4f})  g {g[t]:.5f}  8 seats: {', '.join(f'{x:.4f}' for x in a)}  504 seats: largest {b[0]:.4f}, {cnt(b)}")
    say("E factor per step averaged over a stretch, multiplied step by step (largest singular value of the product)")
    for a, b in ((0, 20), (20, 40), (40, 60), (60, 80), (80, 100)):
        w = []
        for idx in (i8, o):
            P = np.eye(len(idx))
            for t in range(a, b):
                P = step(S[t], S[t + 1], idx)[0] @ P
            w.append(np.linalg.svd(P, compute_uv=False)[0] ** (1 / (b - a)))
        say(f"  steps {a:3d}..{b:3d}: 8 seats {w[0]:.4f}, 504 seats {w[1]:.4f}")
    say("F the three parts of the plates: share of the sum of squares (unit part, antisymmetric part J, symmetric part with zero trace)")
    from fractions import Fraction as Q
    def tq(T):
        R = range(2); return {(i, j, k): sum(T[i, p, q] * T[q, j, r] * T[r, p, k] for p in R for q in R for r in R) for i in R for j in R for k in R}
    fam = lambda a, b, e: {(0, 0, 0): a + e, (1, 0, 1): e - a, (0, 0, 1): 0, (1, 0, 0): 0, (0, 1, 0): 0, (1, 1, 1): 0, (0, 1, 1): b, (1, 1, 0): -b}; f3 = lambda a, b, e: (a * (a * a + b * b + 3 * e * e), -b * (a * a + b * b - e * e), e * (3 * a * a - b * b + e * e)); q3 = [(Q(x), Q(y), Q(z, 7)) for x in (1, 2, 5) for y in (1, 3, -4) for z in (0, 1, -3)]; ok = all(tq(fam(*q)) == fam(*f3(*q)) for q in q3); say(f"  the three-number rule against the sum by the definition, exact fractions, {len(q3)} cases: {ok}"); assert ok
    sub = lambda T: T[np.ix_(sorted({int(x) // 64 for x in i8}), sorted({int(x) // 8 % 8 for x in i8}), sorted({int(x) % 8 for x in i8}))]
    def parts(T):
        M = sub(T); e = (M[0, :, 0] + M[1, :, 1]) / 2; b = (M[0, :, 1] - M[1, :, 0]) / 2; E, A = 2 * e @ e, 2 * b @ b; W = 2 * (e @ b) ** 2 / (b @ b) if A > 1e-20 else 0.; return E, A, 1 - E - A, W
    say("  no seed, steps 0 and 100: " + "; ".join(", ".join(f"{x:.6f}" for x in parts(B[t])) for t in (0, 100)))
    pr = {}
    for t0 in (30, 40, 50):
        E, A, Z, W = parts(S[t0]); E -= W; x = tuple(np.sqrt([Z, A, E])); pr[t0] = {}
        for t in range(t0, LAST + 1):
            x = tuple(np.array(x) / np.linalg.norm(x)); pr[t0][t] = (x[2] ** 2, x[1] ** 2, x[0] ** 2); x = f3(*x)
    for t in [0, 1, 2, 5, 10, 15, 20, 30, 40, 50, 55, 58, 60, 61, 62, 63, 64, 65, 66, 67, 68, 70, 100]:
        E, A, Z, W = parts(S[t]); say(f"  step {t:3d}: unit {E:.5f} (on the plate of J {W:.6f}, on the other plate {E - W:.6f})  J {A:.5f}  symmetric {Z:.5f}   three-number rule " + " | ".join(f"from {t0}: {pr[t0][t][0]:.5f} {pr[t0][t][1]:.5f}" for t0 in pr if t >= t0))
    (OUT / "summary.txt").write_text("\n".join(TXT) + "\n"); (OUT / "table.tsv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
