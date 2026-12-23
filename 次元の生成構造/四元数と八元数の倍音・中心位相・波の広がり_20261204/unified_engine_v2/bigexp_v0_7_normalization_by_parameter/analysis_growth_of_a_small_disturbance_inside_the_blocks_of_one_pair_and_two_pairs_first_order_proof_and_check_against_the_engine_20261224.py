#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒の塊の「中」に入れた小さい乱れは、1 歩で何倍に育つか（1 次）。粒 1 つ、同じ軸の 2 つ、同じ位相の 2 つ、直角の軸の 2 つ。エンジンの走行はしない。2026-12-24
粒の状態: 行きの板 A_{m,u} = ± L_u R(z_m)（u = 1, i）、帰りの板 B_{m,v} = L_v R(w_m)（v = j, k）。どれも 4×4 の塊。塊の中だけの 1 歩は
   A_j' = Σ_p B_p A_j B_p、 B_j' = Σ_p A_p B_j A_p
 で閉じる（塊の外とは 1 次で混ざらない）。乱れ (δA, δB) の 1 歩はこの式の微分 J。
崩れでない向き V（除いて数える）:
   形の中の変化: z_m, w_m を好きな四元数に替える
   基底の取り替え: A → G A H⁻¹、B → H B G⁻¹（添字 i, k の基底。Tri の 1 歩と交換する）
   板の組替え: 行きの板どうし、帰りの板どうしの回転（添字 j の基底。同上）
 V は 1 歩で V に移るので、残り（V に直交する成分）の 1 歩 K = N'ᵀ J N が決まる。残りを「崩れ」と呼ぶ。大きさは、行きの塊・帰りの塊それぞれの粒の大きさに対する比で測る。
1 粒 1 つ、どの位相でも: K は直交行列（崩れの長さは 1 歩で全く変わらない）。位相を t の有理式で書いた厳密な恒等式 Jᵀ P(ζ³) J = P(ζ)、P は V に直交する射影。
2 J と、定義どおりの和の微分が一致すること、塊の外へ出ないことを、整数で確かめる（粒 1 つ、同じ軸の 2 つ、直角の軸の 2 つ）。
3 1,000 歩の K の積。状態は 4,096 ビットの式で進め、各歩の K と積は倍精度（状態の誤差は積み重ならない。積の誤差は 1 歩ごとに 1e-15 ほどの割合）。
4 今日の走行（軸が直角、2^-52）に丸めで生じた、四元数の形からのずれ δ を保存した状態から読み、100 歩目の δ に J を掛けていったものと、保存した後の歩の δ を比べる。崩れの成分と、崩れでない成分にも分ける。
1 次の計算なので、乱れが粒と同じくらいに育った後のことは言えない。
出力: runs/analysis_growth_inside_blocks_20261224/summary.txt、growth_<場合>.tsv、check_against_the_engine.tsv
"""
import importlib
from collections import Counter
from fractions import Fraction as Q
import mpmath as mp
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM
P = importlib.import_module("analysis_pairs_with_any_axes_exact_rule_as_mirror_images_of_4_vectors_proof_and_long_iteration_multiprecision_20261223"); RD = importlib.import_module("readout_two_pairs_with_perpendicular_axes_rest_and_restart_against_the_exact_rule_every_step_20261224"); C, RUN = RD.C, RD.R
OUT = P.H / "runs/analysis_growth_inside_blocks_20261224"; qm, dot, sc, quat, RG, UN = P.qm, P.dot, P.sc, P.quat, range(4), P.UN; TXT = []; STEPS, BITS = 1000, 4096
L = [np.array([qm(UN[a], UN[c]) for c in RG]).T for a in RG]; R = [np.array([qm(UN[c], UN[a]) for c in RG]).T for a in RG]; I4 = np.eye(4, dtype=int); Rz = lambda z: sum(np.asarray(R[b], dtype=object if isinstance(z[b], sp.polys.fields.FracElement) else None) * z[b] for b in RG)
ONE, P1, P2, P2J = [Q(1), Q(0), Q(0), Q(0)], [Q(3, 5), Q(4, 5), Q(0), Q(0)], [Q(5, 13), Q(12, 13), Q(0), Q(0)], [Q(5, 13), Q(0), Q(12, 13), Q(0)]
CASES = {"one_pair": ([ONE], [P1]), "two_same_axis": ([ONE] * 2, [P1, P2]), "two_same_phase": ([ONE] * 2, [P1, P1]), "two_perpendicular_no_difference": ([ONE] * 2, [P1, P2J]), "two_perpendicular_2p52": (RUN.Z, RUN.W)}


def say(s):
    TXT.append(s); print(s, flush=True)


def blocks(z, w, s0):
    return [(s0 if u == 0 else 1) * L[u].dot(Rz(a)) for a in z for u in (0, 1)], [L[v].dot(Rz(a)) for a in w for v in (2, 3)]


def tangent(A, B, s0):
    """V を張る列。形の中の変化 16M、基底の取り替え 32、板の組替え 2 × n(n-1)/2"""
    n, O, V = len(A), np.zeros((4, 4), dtype=int), []; vec = lambda dA, dB: np.concatenate([np.ravel(x) for x in dA + dB])
    for m in range(n // 2):
        for b in RG:
            V += [vec([(s0 if u == 0 else 1) * L[u].dot(R[b]) if k == m else O for k in range(n // 2) for u in (0, 1)], [O] * n), vec([O] * n, [L[v].dot(R[b]) if k == m else O for k in range(n // 2) for v in (2, 3)])]
    for a in RG:
        for b in RG:
            X = O.copy(); X[a, b] = 1; V += [vec([X.dot(a_) for a_ in A], [-b_.dot(X) for b_ in B]), vec([-a_.dot(X) for a_ in A], [X.dot(b_) for b_ in B])]
    for i in range(n):
        for j in range(i):
            for side, M in ((0, A), (1, B)):
                d = [O] * n; d[i] = M[j]; d[j] = -M[i]; V.append(vec(d, [O] * n) if side == 0 else vec([O] * n, d))
    return np.array(V).T


def jac(A, B):
    n = len(A); d = 16 * n; J = np.zeros((2 * d, 2 * d), dtype=A[0].dtype); sB, sA = sum(np.kron(b, b.T) for b in B), sum(np.kron(a, a.T) for a in A)
    for i in range(n):
        J[16 * i:16 * i + 16, 16 * i:16 * i + 16] = sB; J[d + 16 * i:d + 16 * i + 16, d + 16 * i:d + 16 * i + 16] = sA
        for p in range(n):
            J[16 * i:16 * i + 16, d + 16 * p:d + 16 * p + 16] = np.kron(I4, A[i].dot(B[p]).T) + np.kron(B[p].dot(A[i]), I4); J[d + 16 * i:d + 16 * i + 16, 16 * p:16 * p + 16] = np.kron(I4, B[i].dot(A[p]).T) + np.kron(A[p].dot(B[i]), I4)
    return J


def proof():
    """基底を選ぶと行きの塊は ±L_u、帰りの塊は L_v R(ζ)、ζ = z w。1 歩で ζ → ζ³（長さ 1）。ζ = (1-t²)/(1+t²) + 2t/(1+t²) i"""
    F = sp.QQ.frac_field(sp.Symbol("t")); t = F.gens[0]; one = F.one; x, y = (one - t ** 2) / (one + t ** 2), 2 * t / (one + t ** 2); o = F.zero; cm = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]); dm = lambda M: DM([[F.convert(int(v)) if isinstance(v, (int, np.integer)) else F.convert(v) for v in r] for r in M], M.shape, F); z1 = [one, o, o, o]; obj = lambda a: [np.array(m, dtype=object) for m in a]
    z2 = cm((x, y), (x, y)); z3 = cm(z2, (x, y)); A, B = map(obj, blocks([z1], [[x, y, o, o]], 1)); J = jac(A, B)
    A1 = [sum(b.dot(a).dot(b) for b in B) for a in A]; B1 = [sum(a.dot(b).dot(a) for a in A) for b in B]          # 1 歩後。行きは 2 ζ² 倍、帰りは 2 倍
    Hi = Rz([z2[0], -z2[1], o, o]); H = Rz([z2[0], z2[1], o, o]); A2, B2 = [a.dot(Hi) for a in A1], [H.dot(b) for b in B1]   # 基底の取り替え（回転）で行きを ±2 L_u に戻す
    TA, TB = map(obj, blocks([z1], [[z3[0], z3[1], o, o]], -1)); ok = all((F.convert(p) - 2 * F.convert(q)) == 0 for S, T in ((A2, TA), (B2, TB)) for m, k in zip(S, T) for p, q in zip(m.ravel(), k.ravel())); say(f"1 one step takes the pair with phase z to twice the pair with phase z^3 (after a rotation of the basis), identity in t: {ok}"); assert ok
    G = np.zeros((64, 64), dtype=object); G[:] = o
    for i in range(2):
        G[16 * i:16 * i + 16, 16 * i:16 * i + 16] = np.kron(I4, Hi.T); G[32 + 16 * i:48 + 16 * i, 32 + 16 * i:48 + 16 * i] = np.kron(H, I4)
    def proj(A, B, s0):
        N = dm(tangent(A, B, s0).T).nullspace().transpose(); g = N.transpose() * N; return N * g.inv() * N.transpose(), N.shape[1]
    (Pa, k0), (Pb, k1) = proj(A, B, 1), proj(TA, TB, -1); K = dm(G) * dm(J); D = K.transpose() * Pb * K - Pa * F.convert(4); zero = all(D[i, j].element == 0 for i in range(64) for j in range(64)); say(f"  one pair, any phase: {k0} and {k1} directions of 64 are left outside V; J^T P(z^3) J = 4 P(z) (4 = square of the factor 2 of the pair), identity in t: {zero}. So the length of the broken part, against the pair, is exactly unchanged in every step"); assert zero and k0 == k1 == 32


def definition():
    N = 12; e = np.eye(N, dtype=np.int64)
    for name, k in (("one_pair", 5), ("two_same_axis", 65), ("two_perpendicular_no_difference", 65)):
        z, w = [[[int(c * k) for c in a] for a in S] for S in CASES[name]]; A, B = blocks(z, w, 1); n = len(A); fw, bw = [j for j in range(2 * n) if j % 4 < 2], [j for j in range(2 * n) if j % 4 > 1]; T = np.zeros((N,) * 3, dtype=np.int64)
        for j, a in zip(fw, A):
            T[0:4, j, 4:8] = a
        for j, b in zip(bw, B):
            T[4:8, j, 0:4] = b
        F = (np.einsum("ia,cjr,rbk->ijkabc", e, T, T) + np.einsum("jb,ipa,cpk->ijkabc", e, T, T) + np.einsum("kc,ibq,qja->ijkabc", e, T, T)).reshape(N ** 3, N ** 3); at = lambda i, j, k: (i * N + j) * N + k
        src = [at(r, j, 4 + c) for j in fw for r in RG for c in RG] + [at(4 + r, j, c) for j in bw for r in RG for c in RG]; dst = [at(4 + r, j, c) for j in fw for r in RG for c in RG] + [at(r, j, 4 + c) for j in bw for r in RG for c in RG]
        # 1 歩で場所が入れ替わる: A_j' は (4..7, j, 0..3)
        same = np.array_equal(F[np.ix_(dst, src)], jac(A, B)); rest = np.delete(F[:, src], dst, axis=0); say(f"2 {name}: derivative of the sum by the definition (12x12x12, integers) = J: {same}; anything going out of the blocks: {bool(rest.any())}"); assert same and not rest.any()


def orbit(z, w, bits):
    """式で進めた状態を、行き・帰りそれぞれ大きさ 1 粒あたり 1 にそろえて返す（割り算は比で測るためだけ。状態そのものは割らない）"""
    mp.mp.prec = bits; f = lambda q: mp.mpf(q.numerator) / q.denominator; z, w = [[f(c) for c in a] for a in z], [[f(c) for c in a] for a in w]; M = len(z); s0 = 1; n = lambda v: mp.sqrt(sum(c * c for a in v for c in a) / M)
    while True:
        a, b = n(z), n(w); z1, w1 = quat(z, w); z1, w1 = [sc(2, q) for q in z1], [sc(2, q) for q in w1]; g = (float(n(z1) / (b * b * a)), float(n(w1) / (a * a * b))); yield [[float(c / a) for c in q] for q in z], [[float(c / b) for c in q] for q in w], s0, g, (a, b); z, w, s0 = z1, w1, -s0


def step(zf, wf, s0, g):
    A, B = blocks(np.array(zf), np.array(wf), s0); u, s, _ = np.linalg.svd(tangent(A, B, s0).astype(float)); r = int((s > 1e-9 * s[0]).sum()); J = jac(A, B); d = J.shape[0] // 2; J[:d] /= g[0]; J[d:] /= g[1]; return u[:, :r], u[:, r:], J


STARTS = (0, 50, 100, 171, 220, 270, 350, 500, 700)


def growth(name):
    last, size, rows, leak, sv, dims = None, 0.0, ["tau\tlog2_largest_total_growth\tfactor_in_this_step_largest\tdirections_left"], 0.0, Counter(), []; k = 1.0; X = None; Y = {}; leaks = []
    for t, (z, w, s0, g, _) in enumerate(orbit(*CASES[name], BITS)):
        V, N, J = step(z, w, s0, g)
        if last is not None:
            V0, N0, J0 = last; K = N.T @ J0 @ N0; leaks.append(float(np.abs(N.T @ J0 @ V0).max())); X = K if X is None else K @ X; c = np.linalg.norm(X, 2); size += float(np.log2(c)); X /= c; s = np.linalg.svd(K, compute_uv=False); k = float(s[0]); sv[tuple(sorted(Counter(np.round(s, 6)).items(), reverse=True)[:4])] += 1
        for s_ in STARTS:                                # 歩 s_ で新しく入れた乱れの、いちばん育つ向きの育ち
            if t == s_:
                Y[s_] = [np.eye(N.shape[1]), 0.0, [0.0]]
            elif t > s_:
                y = Y[s_]; y[0] = K @ y[0]; c = np.linalg.norm(y[0], 2); y[0] /= c; y[1] += float(np.log2(c)); y[2].append(y[1])
        rows.append(f"{t}\t{size:.12g}\t{k:.12g}\t{N.shape[1]}"); dims.append(N.shape[1]); last = V, N, J
        if t == STEPS:
            break
    (OUT / f"growth_{name}.tsv").write_text("\n".join(rows) + "\n"); q = [float(r.split("\t")[1]) for r in rows[1:]]; tot = 128 if len(CASES[name][0]) == 2 else 64
    say(f"3 {name}: directions left outside V {dict(Counter(dims))} of {tot}; V goes into V up to {max(leaks[:20] + leaks[200:]):.1e} (steps 0..20 and 200..{STEPS}; largest in 21..199 {max(leaks[21:200]):.1e}); largest total growth (log2) at steps 1, 10, 36, 100, 200, 400, {STEPS}: " + " ".join(f"{q[t]:.3f}" for t in (1, 10, 36, 100, 200, 400, STEPS)) + f"; per step from 100 to {STEPS}: x{2 ** ((q[-1] - q[100]) / (STEPS - 100)):.6f}")
    if name in ("one_pair", "two_same_axis", "two_same_phase"):
        for s, c in sv.most_common(2):
            say(f"      one-step factors (largest four, with number of directions), {c} of {STEPS} steps: " + ", ".join(f"{float(a):.6f} ({b})" for a, b in s))
    say("      a new disturbance put in at step s, largest growth (log2) after 10, 50, 100 steps and at the end: " + "; ".join(f"s={k_}: " + " ".join(f"{y[2][m]:.2f}" for m in (10, 50, 100, -1)) for k_, y in Y.items())); return q


def engine(T0=100):
    """保存した状態 − その状態の四元数の形（板 1 枚目から読む）= δ（丸めが生んだもの）。形の中の位相のずれは 1 歩に 3 倍で育ち、400 歩で崩れの成分の 2^52 倍になるので、多倍長のまま先に引く。崩れの成分は、これを引いても変わらない。δ は 2^-12000 ほどなので、大きさを外して倍精度にする"""
    S = C.verified(RD.D); prec = C.lines_prec(S[0]); rows = ["tau\tlog2_delta\tlog2_broken_part\tlog2_broken_part_by_J_from_step_100\trelative_difference_of_the_broken_part"]; O = orbit(RUN.Z, RUN.W, prec + 1024); pred = None; far = {}; B0 = None
    for t in range(STEPS + 1):
        z, w, s0, g, (a, b) = next(O); mp.mp.prec = prec + 1024
        if t >= T0:
            E, T = C.lines(S[t]); V, N, J = step(z, w, s0, g); Y = {q: mp.ldexp(mp.mpf(v), h + E) for q, (v, h) in T.items()}; U = RD.take(Y, s0, t); F = RD.put([U[0], U[4]], [U[2], U[6]], s0, t); x = []
            for ps, nrm in (((0, 1), a), ((2, 3), b)):
                for m in range(2):
                    for p in ps:
                        o = (0, 4) if (p < 2) == (t % 2 == 0) else (4, 0); x += [(Y.get(q, 0) - F[q]) / nrm for q in ((o[0] + r, 4 * m + p, o[1] + c) for r in RG for c in RG)]
            big = max(abs(v) for v in x); y = np.array([float(v / big) for v in x]); lb = float(mp.log(big, 2)); br = N @ (N.T @ y); lbr = lb + np.log2(np.linalg.norm(br))
            if pred is None:
                pred = [N.T @ y, lb, N, J]; dif = 0.0; lp = lbr
            else:
                q = N.T @ pred[3] @ pred[2] @ pred[0]; c = np.linalg.norm(q); pred = [q / c, pred[1] + float(np.log2(c)), N, J]; lp = pred[1]; u = N.T @ y; k = 2.0 ** (lp - lb); dif = float(np.linalg.norm(u - k * pred[0]) / np.linalg.norm(u))
            rows.append(f"{t}\t{lb + np.log2(np.linalg.norm(y)):.6f}\t{lbr:.6f}\t{lp:.6f}\t{dif:.3e}"); far[t] = dif
    (OUT / "check_against_the_engine.tsv").write_text("\n".join(rows) + "\n"); pick = lambda t: rows[1 + t - T0].split("\t"); say(f"4 run with perpendicular axes, 2^-52: part outside the quaternion form, made by rounding, from step {T0}. Largest relative difference between the broken part in the saved states and J applied step by step: {max(far.values()):.2e}")
    for t in (100, 200, 300, 400, 450, 500, 750, 1000):
        r = pick(t); say(f"   step {t:4d}: all of this part 2^{float(r[1]):.1f}, broken part 2^{float(r[2]):.1f}, by J 2^{float(r[3]):.1f}, relative difference {r[4]}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); definition(); proof()
    for c in CASES:
        growth(c)
    engine(); (OUT / "summary.txt").write_text("\n".join(TXT) + "\n")
