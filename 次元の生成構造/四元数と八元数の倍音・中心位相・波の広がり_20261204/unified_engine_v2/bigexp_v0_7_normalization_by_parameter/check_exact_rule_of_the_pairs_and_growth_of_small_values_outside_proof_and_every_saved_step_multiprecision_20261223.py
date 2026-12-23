#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ・2 つの 1 歩の厳密な式と、粒の外の小さい値の倍率。証明、保存した全部の歩との照合、乱れありの走行からの直接の読出し。2026-12-23
（同じ日の readout_growth_per_step_of_small_values_outside_…py は倍精度の計算だった。そのやり直し。新しい走行はしない）
記号: 板 p の 4×4 の塊を L_a R(z) と書く。L_a は四元数の単位 a の左掛け、R(z) は複素数 z = x + y i の右掛け。
  行きの板: 単位 1, i と z_m（m は粒の番号）。帰りの板: 単位 j, k と w_m。塊の場所は 1 歩ごとに入れ替わる。
1 証明（整数と、文字 x, y の多項式の恒等式）
   (a) Σ_{v=j,k} L_v L_a L_v = −2 L_1, +2 L_i, 0, 0（a = 1, i, j, k）。 Σ_{u=1,i} L_u L_a L_u = 0, 0, +2 L_j, +2 L_k。
   (b) L と R は交換する。 R(w) R_c R(w) = R(w²) R_c（c = 1, i）、 = |w|² R_c（c = j, k）。
   (c) L_i L_v = −L_v L_i（v = j, k）。
   ここから、Tri の板ごとの形 Σ_p M_p M_j M_p により
     粒      : z_m' = ∓2 z_m Σ_n w_n²、 w_m' = 2 w_m Σ_n z_n²（∓ は単位 1 で −、i で +）。よって z どうし、w どうしの比（強さの比と位相の差）は変わらない。
     外 A（行きの塊と同じ場所、行きの板でない板）: 右の単位が 1, i の成分は 2 Σw² 倍（粒と同じ）、 j, k の成分は 2 Σ|w|² 倍。粒に対する比は 1 歩に Σ|w_n|² / |Σ w_n²| 倍。帰りの塊の場所では Σ|z_n|² / |Σ z_n²| 倍。
     外 C（粒の位置を 1 つだけ共有する場所）: 1 歩で必ず Y·M_j の形（i か k の添字の基底を混ぜることと同じ）になる。粒と同じ割合で進むので、比は変わらない。
   同じ強さの粒 2 つで位相の差が Δ なら、倍率は 1/|cos Δ|。
2 定義どおりの和による確認（整数）: 0 歩目の状態（分数を整数倍したもの）で、N = 12 の全部の席の 1 次の写像を作り、階数と、A の向きの倍率を確かめる。
3 乱れなしの走行と式の照合: 保存した全部の歩。比と全体の大きさを分ける。式は走行の桁＋1,024 ビット。
4 乱れ 2^-14 の走行から直接: 育つと式が言う成分（行きの塊と同じ場所、行きでない板、左 1, i、右 j, k）の大きさ ÷ 行きの板の大きさ。1 歩の倍率を式の値と比べる。0..100 歩。値は走行の上位 600 ビットを読む。
出力: runs/check_exact_rule_pairs_20261223/summary.txt、growth_read_from_the_runs.tsv
"""
import hashlib, importlib, pathlib
from fractions import Fraction as Q
import mpmath as mp
import numpy as np
import sympy as sp
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/check_exact_rule_pairs_20261223"; C, A6, A2 = H / "runs/one_pair_3_controls_6000_steps_20261223", H / "runs/one_pair_6_runs_20261222", H / "runs/one_pair_none_6000_steps_20261222"
R6 = importlib.import_module("run_6_one_pair_with_quaternion_units_none_and_triangle_disturbance_outside_0_2p14_2p10_4096_bit_20261222"); TXT, RG = [], range(4); UNIT = [[int(a == b) for b in RG] for a in RG]; NM = "1ijk"
P1, P2 = (Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13)); ONE = (Q(1), Q(0))


def say(s):
    TXT.append(s); print(s, flush=True)


L = [np.array([R6.qmul(UNIT[a], UNIT[c]) for c in RG], dtype=object).T for a in RG]; R = [np.array([R6.qmul(UNIT[c], UNIT[a]) for c in RG], dtype=object).T for a in RG]; mul = lambda *M: M[0] if len(M) == 1 else M[0].dot(mul(*M[1:])); cm = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]); Rz = lambda z: z[0] * R[0] + z[1] * R[1]


def proof():
    same = lambda A, B: all(sp.expand(a - b) == 0 for a, b in zip(np.ravel(A), np.ravel(B))); z0 = 0 * L[0]
    ok = all(same(sum(mul(L[v], L[a], L[v]) for v in (2, 3)), w) for a, w in enumerate((-2 * L[0], 2 * L[1], z0, z0))) and all(same(sum(mul(L[u], L[a], L[u]) for u in (0, 1)), w) for a, w in enumerate((z0, z0, 2 * L[2], 2 * L[3]))); say(f"1 (a) sums over the units: {ok}"); assert ok
    x, y = sp.symbols("x y"); w = (x, y); n2 = x * x + y * y; ok = all(same(mul(L[a], R[b]), mul(R[b], L[a])) for a in RG for b in RG) and all(same(mul(Rz(w), R[c], Rz(w)), mul(Rz(cm(w, w)), R[c]) if c < 2 else n2 * R[c]) for c in RG); say(f"  (b) left and right commute; R(w) R_c R(w) = R(w^2) R_c for c = 1, i and |w|^2 R_c for c = j, k (polynomials in x, y): {ok}"); assert ok
    ok = all(same(mul(L[1], L[v]), -1 * mul(L[v], L[1])) for v in (2, 3)); say(f"  (c) i anticommutes with j and k: {ok}"); assert ok


def integer_map(name, m, back, scale):
    """0 歩目の状態 × scale（整数）で、全部の席の 1 次の写像"""
    N = 12; T = np.zeros((N,) * 3, dtype=np.int64)
    for q in range(m):
        for p in RG:
            M = mul(L[p], Rz(ONE if p < 2 else back[q])) * scale; T[(slice(0, 4), 4 * q + p, slice(4, 8)) if p < 2 else (slice(4, 8), 4 * q + p, slice(0, 4))] = np.array([[int(v) for v in r] for r in M]); assert all(Q(v).denominator == 1 for v in M.ravel())
    e = np.eye(N, dtype=np.int64); J = (np.einsum("ia,cjr,rbk->ijkabc", e, T, T) + np.einsum("jb,ipa,cpk->ijkabc", e, T, T) + np.einsum("kc,ibq,qja->ijkabc", e, T, T)).reshape(N ** 3, N ** 3); g = np.indices((N,) * 3); j, a, c = g[1].ravel(), g[0].ravel() // 4, g[2].ravel() // 4
    F, B = (j < 4 * m) & (j % 4 < 2), (j < 4 * m) & (j % 4 > 1); core0 = (F & (a == 0) & (c == 1)) | (B & (a == 1) & (c == 0)); core1 = (F & (a == 1) & (c == 0)) | (B & (a == 0) & (c == 1)); use = j < 4 * m + 1; mix = np.abs(J[np.ix_(core1, use & ~core0)]).max() + np.abs(J[np.ix_(use & ~core1, core0)]).max()
    A = J[np.ix_(use & ~core1, use & ~core0)]; pr, M, r = 2147483629, None, 0; M = A % pr
    for col in range(M.shape[1]):   # 階数（素数を法とする消去。真の階数以下）
        z = np.flatnonzero(M[r:, col])
        if len(z) == 0:
            continue
        M[[r, r + z[0]]] = M[[r + z[0], r]]; M[r] = M[r] * pow(int(M[r, col]), -1, pr) % pr; k = np.flatnonzero(M[:, col]); k = k[k != r]; M[k] = (M[k] - M[k, col][:, None] * M[r]) % pr; r += 1
        if r == M.shape[0]:
            break
    n = 0; s2 = 2 * m * scale * scale
    for p in [p for p in range(4 * m + 1) if p % 4 > 1 or p == 4 * m]:
        for u in (0, 1):
            for r_ in (2, 3):
                X = np.zeros((N,) * 3, dtype=np.int64); Y = X.copy(); K = np.array(mul(L[u], R[r_]), dtype=np.int64); X[0:4, p, 4:8] = K; Y[4:8, p, 0:4] = (-1 if u == 0 else 1) * s2 * K; assert (J @ X.ravel() == Y.ravel()).all(); n += 1
    say(f"2 {name}: map of all 1728 seats by the definition, integers. Pair and outside do not mix: {mix == 0}. Outside: {(use & ~core0).sum()} seats, rank {r} (theory: places like A {16 * (2 * m + 1)} + places like C 128 = {16 * (2 * m + 1) + 128}). The {n} directions (left 1, i; right j, k) are multiplied by exactly 2 sum|w|^2 = {s2}/{scale}^2"); assert mix == 0 and r == 16 * (2 * m + 1) + 128
    S = [sum(v) for v in zip(*(cm(w, w) for w in back[:m]))]; f2 = Q(m) ** 2 / (S[0] ** 2 + S[1] ** 2); say(f"  factor against the pair per step: squared {f2}, that is {mp.nstr(mp.sqrt(mp.mpf(f2.numerator) / f2.denominator), 15)}"); return mp.sqrt(mp.mpf(f2.numerator) / f2.denominator)


def lines(p, bits=None):
    E, T = 0, {}
    for l in open(p, encoding="ascii"):
        a = l.split()
        if a[0] == "E_DEC":
            E = int(a[1])
        elif len(a) == 5 and a[0] != "#":
            s, h = a[3].lstrip("-").split("@"); s = s.split(".")[1][: None if bits is None else bits // 4]; T[int(a[0]), int(a[1]), int(a[2])] = ((-1 if a[3][0] == "-" else 1) * int(s, 16), 4 * int(h) - 4 * len(s) + int(a[4]))
    return E, T


def verified(d):
    s = dict(l.split("\t") for l in (d / "states_sha256.tsv").read_text().splitlines()[1:]); ps = sorted((d / "states").glob("*.tri2")); assert len(ps) == len(s) and all(hashlib.sha256(p.read_bytes()).hexdigest() == s[p.name] for p in ps), d; return {int(p.stem[-6:]): p for p in ps}


def against(name, d, m, back):
    S = verified(d); prec = lines_prec(S[0]); mp.mp.prec = prec + 1024; f = lambda q: mp.mpf(q.numerator) / q.denominator; z = {(q, u): [mp.mpf(1), mp.mpf(0)] for q in range(m) for u in (0, 1)}; w = {(q, v): [f(back[q][0]), f(back[q][1])] for q in range(m) for v in (2, 3)}; dr, ds, seats = mp.mpf(0), mp.mpf(0), set(); last = max(S); lg = lambda v: "0 (exact)" if v == 0 else f"2^{float(mp.log(v, 2)):.0f}"
    for t in range(last + 1):
        if t in S:
            X = {}
            for (q, a), c in [*z.items(), *w.items()]:
                M = mul(L[a], R[0]); o = (0, 4) if (a < 2) == (t % 2 == 0) else (4, 0); K = c[0] * M + c[1] * mul(L[a], R[1])
                for r in RG:
                    for k in RG:
                        X[o[0] + r, 4 * q + a, o[1] + k] = K[r, k]
            E, T = lines(S[t]); assert all(q in X for q in T), "a value outside the pair"; seats.add(len(T)); Y = {q: mp.ldexp(mp.mpf(v), h + E) for q, (v, h) in T.items()}; a, b = (mp.sqrt(sum(v * v for v in D.values())) for D in (X, Y)); ds = max(ds, abs(b / a - 1)); dr = max(dr, max(abs(X[q] / a - Y.get(q, 0) / b) for q in X))
        W = [sum(v) for v in zip(*(cm(c, c) for (q, v_), c in w.items() if v_ == 2))]; Z = [sum(v) for v in zip(*(cm(c, c) for (q, u), c in z.items() if u == 0))]; z, w = {k: [2 * (-1 if k[1] == 0 else 1) * v for v in cm(c, W)] for k, c in z.items()}, {k: [2 * v for v in cm(c, Z)] for k, c in w.items()}
    say(f"3 {name}: {len(S)} saved steps, 0..{last}, {prec} bits, sha256 of every state file agrees; no value outside the pair. Largest difference between the rule and the run: ratios {lg(dr)}, size {lg(ds)} (rounding error of the phase and of the size is tripled every step: 3^{last} = 2^{last * 1.5849625:.0f})"); assert max(dr, ds) < mp.mpf(3) ** last * mp.mpf(2) ** (60 - prec)


def lines_prec(p):
    return next(int(l.split()[1]) for l in open(p, encoding="ascii") if l.startswith("PREC_BITS"))


def read(name, d, m, th, rows):
    S = verified(d); mp.mp.prec = 640; back = [p for p in range(4 * m + 1) if p % 4 > 1 or p == 4 * m]; a = []
    for t in range(101):
        _, T = lines(S[t], 600); o = (0, 4) if t % 2 == 0 else (4, 0); K = lambda p: [[mp.ldexp(mp.mpf(T[q][0]), T[q][1]) if (q := (o[0] + r, p, o[1] + k)) in T else mp.mpf(0) for k in RG] for r in RG]
        f = sum(v * v for q in range(m) for u in (0, 1) for r in K(4 * q + u) for v in r); g = mp.mpf(0)
        for p in back:
            X = K(p)
            for u in (0, 1):
                for r_ in (2, 3):
                    D = mul(L[u], R[r_]); g += sum(int(D[r, k]) * X[r][k] for r in RG for k in RG) ** 2 / 4
        a.append(mp.sqrt(g / f))
    k = [a[t + 1] / a[t] for t in range(100)]; far = max(abs(v / th - 1) for v in k); rows += [f"{name}\t{t}\t{mp.nstr(a[t], 15)}\t{mp.nstr(k[t], 15) if t < 100 else '-'}\t{mp.nstr(th, 15)}" for t in range(101)]
    say(f"4 {name}: component that the rule says grows, against the pair: step 0 {mp.nstr(a[0], 6)}, step 100 {mp.nstr(a[100], 6)} (x{mp.nstr(a[100] / a[0], 8)}; rule x{mp.nstr(th ** 100, 8)}). Factor per step {mp.nstr(min(k), 10)}..{mp.nstr(max(k), 10)}, rule {mp.nstr(th, 10)}, largest relative difference {mp.nstr(far, 3)} (steps 0..50: {mp.nstr(max(abs(v / th - 1) for v in k[:50]), 3)})")


def main():
    OUT.mkdir(parents=True, exist_ok=True); proof(); rows = ["run\ttau\tcomponent_against_the_pair\tfactor_in_this_step\tfactor_by_the_rule"]; mp.mp.prec = 640
    t1, t2, t0 = integer_map("one pair", 1, [P1], 5), integer_map("two pairs, phases 3/5,4/5 and 5/13,12/13", 2, [P1, P2], 65), integer_map("two pairs, same phase", 2, [P1, P1], 5); assert abs(t2 - mp.mpf(65) / 63) < mp.mpf(2) ** -600 and t1 == t0 == 1; say("  65/63 = 1/cos of the phase difference, exactly")
    against("one pair, no disturbance", A6 / "none__none", 1, [P1]); against("two pairs, no disturbance", C / "none__two_pairs_no_disturbance", 2, [P1, P2])
    read("one pair, 2^-14", A2 / "none__2p14", 1, t1, rows); read("two pairs, difference 14.25 deg, 2^-14", C / "none__two_pairs", 2, t2, rows); read("two pairs, same phase, 2^-14", C / "none__two_pairs_same_phase", 2, t0, rows)
    (OUT / "summary.txt").write_text("\n".join(TXT) + "\n"); (OUT / "growth_read_from_the_runs.tsv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
