#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""段階 0（その 2）：ギチギチの段に回転を入れた状態のまわりで、小さい乱れは t 歩で最大何倍に育つか（1 次）。エンジンの走行はしない。2026-12-25
計画: 実験計画_ギチギチの段に回転を入れた状態_角23over124_…_20261225.md（6 節の予想 3・4、7 節の段階 0）
経過: 最初の版は QR の繰り返しで育ち方の指数を出したが、出発の向きを単位行列に取ったため、対称性で厳密に 0 になる成分が丸めから育つまでの歩数が
     平均に混ざり、240 歩では値がゆがんだ（RA N = 4 で 1.5745, 1.3520, 0.2238 と出た。多倍長の固有値は 1.5850 が 2 本、ほかは 0 か消える）。
     その出力とプログラムは first_order/first_version_qr_iteration_not_used_as_evidence/ に残し、証拠には使わない。この版が正。
やり方:
  状態は式で進めたもの（毎歩、式から作り直すので、状態の誤差は積み重ならない）。大きさ 1 にそろえた状態 T_t のまわりの 1 歩の微分
     K_t δ = [τ(δ, T, T) + τ(T, δ, T) + τ(T, T, δ)] / |Tri(T)|      （τ は Tri の 3 つの席に別々の配列を入れたもの）
  は、状態の大きさに対する乱れの比が 1 歩でどう変わるかを表す。
  どの状態にも、式の中で動くだけの向きがある：全体の大きさ（T_t の向き）と、回転の段の角（∂T_t/∂θ の向き）。この 2 つは 1 歩に 3 倍になる
  （大きさは 3 次の式だから、角は θ → 3θ だから）。この 2 つの向きに乱れが入っても、状態は同じ式の別の大きさ・別の角の状態になるだけ。
  知りたいのは、それ以外の乱れ。そこで、歩ごとに 2 つの向きの張る面 S_t を取り、Π_t = S_t に直交する成分への射影として
     G_t = Π_t K_{t-1} … K_0 Π_0  =  (Π_t K_{t-1} Π_{t-1}) … (Π_1 K_0 Π_0)        （K_t が S_t を S_{t+1} に移すので等しい。移すことは毎歩確かめる）
  を作り、その特異値を毎歩求める。最大の特異値 σ1(t) は「式の向きを除いた乱れが、t 歩で最大何倍になるか」。上から 6 本と、1e-9 より大きい本数を保存する。
  A 倍精度：R0・RA・RB・RC、N = 4, 8、毎歩。
  B 確認（多倍長 600 ビット）：N = 4 の RA。K は 3 次の式の恒等式 Df(T)e = [f(T + e) − f(T − e)] / 2 − f(e) で、定義どおりの和 P.tri から作る。
     同じ G_t を多倍長で作り、30 歩ごとに特異値を A と比べる。あわせて、30 歩の巡回 1 回分の K の積（射影なし）の固有値の大きさも求める。
出力: runs/packed_rotating_levels_20261225/first_order/growth_<状態>_n<N>.tsv、check_*.tsv、summary_*.txt
使い方: python3 <このファイル> a n=4,8 [steps=240]   /   python3 <このファイル> b [steps=240]
"""
import importlib, sys
import mpmath as mp
import numpy as np
P = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); OUT = P.OUT / "first_order"; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def exact_state(name, N, tau, prec):
    """式の状態と、角の向き ∂T/∂θ（回転の段を (−sin, cos) に取り替えたもの。回転の段が無ければ None）。大きさはそろえていない"""
    S = P.spec(name, N.bit_length() - 1); F = P.factors(S, tau, prec); T = P.product(F); D = None
    for i, k in enumerate(S):
        if k not in ("A1", "ONE"):
            c, s = P.cs(k, tau, prec); G = list(F); G[i] = P.rot(-s, c); D = P.product(G)
    return T, D


def basis(name, N, tau):
    """倍精度：大きさ 1 の状態 T と、面 S_t の正規直交な基底（列）"""
    T, D = exact_state(name, N, tau, 1024); T = np.array(T.tolist(), dtype=float); T /= np.linalg.norm(T); cols = [T.ravel()]
    if D is not None:
        cols.append(np.array(D.tolist(), dtype=float).ravel())
    return T, np.linalg.qr(np.array(cols).T)[0]


def tri_f(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)


def K_of(T):
    N = T.shape[0]; n = N ** 3; I = np.eye(N); W1 = np.einsum("cjr,rbk->cjbk", T, T); W2 = np.einsum("ipa,cpk->iack", T, T); W3 = np.einsum("ibq,qja->ibja", T, T)
    J = np.einsum("ia,cjbk->ijkabc", I, W1) + np.einsum("jb,iack->ijkabc", I, W2) + np.einsum("kc,ibja->ijkabc", I, W3); return J.reshape(n, n) / np.linalg.norm(tri_f(T))


def growth(name, N, steps):
    n = N ** 3; T, B = basis(name, N, 0); G = np.eye(n) - B @ B.T; rows = []; leak = 0.0; in_plane = []
    for t in range(steps):
        K = K_of(T); T, B1 = basis(name, N, t + 1); Pi1 = np.eye(n) - B1 @ B1.T; KB = K @ B
        leak = max(leak, np.abs(Pi1 @ KB).max()); in_plane.append(np.linalg.svd(B1.T @ KB, compute_uv=False)); G = Pi1 @ K @ G; B = B1
        s = np.linalg.svd(G, compute_uv=False); rows.append((t + 1, *s[:6], int((s > 1e-9).sum())))
    (OUT / f"growth_{name}_n{N}_{steps}_steps.tsv").write_text("step\tsigma1\tsigma2\tsigma3\tsigma4\tsigma5\tsigma6\tnumber_above_1e-9\n" + "\n".join("\t".join(f"{v:.12g}" for v in r) for r in rows) + "\n")
    s1 = np.array([r[1] for r in rows]); ip = np.array(in_plane); pick = [t for t in (1, 2, 4, 8, 15, 30, 60, 120, 240) if t <= steps]
    say(f"A {name} N = {N}: directions of the formula: {B.shape[1]}; K maps them into those of the next step: largest component outside {leak:.2g}; their factor per step: from {ip.min():.12f} to {ip.max():.12f}")
    say(f"   largest factor of every other disturbance after t steps (sigma1): " + ", ".join(f"t={t}: {s1[t - 1]:.6f}" for t in pick) + f"; largest over all steps {s1.max():.6f} at t={int(s1.argmax()) + 1}; number of directions not vanished at the last step: {rows[-1][-1]} of {n}")
    return rows


def mnorm(v):
    return mp.sqrt(mp.fsum(x * x for x in v))


def check_n4_ra(steps):
    """N = 4 の RA を多倍長で。面 S_t の射影つきの積 G_t の特異値（30 歩ごと）と、巡回 1 回分の射影なしの積の固有値"""
    prec = 600; N = 4; n = 64; mp.mp.prec = prec

    def frame(tau):
        T, D = exact_state("RA", N, tau, prec); mp.mp.prec = prec; t = mp.matrix([x for x in T.flat]); t = t / mnorm(t); d = mp.matrix([x for x in D.flat]); d = d - t * (t.T * d)[0]; d = d / mnorm(d)
        return np.array(list(t), dtype=object).reshape(N, N, N), mp.eye(n) - t * t.T - d * d.T

    T, Pi = frame(0); G = Pi.copy(); M = mp.eye(n); rows = []; eig = None; A = {int(l.split("\t")[0]): [float(x) for x in l.split("\t")[1:7]] for l in (OUT / f"growth_RA_n4_{steps}_steps.tsv").read_text().splitlines()[1:]}; worst = 0.0
    for t in range(steps):
        g = mnorm(list(P.tri(T).flat)); K = mp.zeros(n)
        for c in range(n):
            e = np.empty(n, dtype=object); e.fill(mp.mpf(0)); e[c] = mp.mpf(1); e = e.reshape(N, N, N); col = (P.tri(T + e) - P.tri(T - e)) / 2 - P.tri(e)
            for r, v in enumerate(col.flat):
                K[r, c] = v / g
        T, Pi = frame(t + 1); G = Pi * K * G; M = K * M
        if t + 1 == 30:
            ev = mp.eig(M, left=False, right=False); eig = sorted((float(mp.log(abs(x), 2) / 30) if abs(x) > mp.mpf(2) ** -500 else float("-inf") for x in ev), reverse=True)
        if (t + 1) % 30 == 0:
            s = sorted((float(x) for x in mp.svd_r(G, compute_uv=False)), reverse=True); d = max(abs(a - b) for a, b in zip(s[:6], A[t + 1])); worst = max(worst, d); rows.append((t + 1, *s[:6], sum(x > 1e-9 for x in s), d))
            say(f"B RA N = 4, {prec} bit, t = {t + 1}: sigma1..3 = {s[0]:.12f}, {s[1]:.12f}, {s[2]:.12f}; largest difference from A in sigma1..6: {d:.3g}")
    (OUT / f"check_n4_RA_multiprecision_growth_{steps}_steps.tsv").write_text("step\tsigma1\tsigma2\tsigma3\tsigma4\tsigma5\tsigma6\tnumber_above_1e-9\tlargest_difference_from_double\n" + "\n".join("\t".join(f"{v:.15g}" for v in r) for r in rows) + "\n")
    (OUT / "check_n4_RA_one_cycle_of_30_steps_multiprecision.tsv").write_text("rank\tbits_per_step\n" + "\n".join(f"{i}\t{x:.12g}" for i, x in enumerate(eig)) + "\n"); e = np.array(eig)
    say(f"B RA N = 4, one cycle of 30 steps without projection, sizes of the eigenvalues in bits per step: {int((e > 0.01).sum())} above 0.01 ({', '.join(f'{x:.6f}' for x in e[e > 0.01])}); {int((np.abs(e) <= 0.01).sum())} within 0.01 of 0 (largest distance from 0: {np.abs(e[np.abs(e) <= 0.01]).max():.3g}); {int(np.isneginf(e).sum())} vanish; others: {int(((e < -0.01) & ~np.isneginf(e)).sum())}")
    say(f"B largest difference between multiprecision and double in sigma1..6 over the checked steps: {worst:.3g}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); mode = sys.argv[1]; steps = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("steps=")), 240)
    if mode == "a":
        ns = [int(x) for a in sys.argv[2:] if a.startswith("n=") for x in a[2:].split(",")]; say(f"steps = {steps}; sizes N = {ns}")
        for N in ns:
            for name in ("R0", "RA", "RB", "RC"):
                growth(name, N, steps)
        (OUT / f"summary_a_n{'_'.join(map(str, ns))}_{steps}_steps.txt").write_text("\n".join(TXT) + "\n")
    else:
        check_n4_ra(steps); (OUT / f"summary_b_check_n4_RA_{steps}_steps.txt").write_text("\n".join(TXT) + "\n")
