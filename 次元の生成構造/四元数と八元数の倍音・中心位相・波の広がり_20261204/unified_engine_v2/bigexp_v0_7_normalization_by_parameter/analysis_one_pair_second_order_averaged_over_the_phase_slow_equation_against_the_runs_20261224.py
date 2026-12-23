#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つの小さい乱れの、ゆっくりした動きの式（2 次、位相で平均）。1 次で変わらない向きを全部数え、2 次の効きを位相で平均し、保存した走行と比べる。エンジンの走行はしない。2026-12-24
置き方: 板 5 枚（0..3 が粒、4 は空）× 12 × 12 = 720 席。粒は A_u = L_u（u = 1, i）、B_v = L_v R(θ)（v = j, k）。1 歩の後に、基底の回転 R(2θ)、位置 0 と 1 の入れ替え、板 0 の符号を施すと、2 倍の粒（位相 3θ）になる。θ = 4φ と書く（基底の回り方が θ の 4 分の 1 の単位を含むため）。
1 1 次: J(φ) E(φ) = 2 E(3φ) Λ となる向き E(φ)（φ の倍音 -9..9 の和）を全部求める。J を重ねた階数と、求めた数が一致すれば、ほかに残る向きは無い。
2 2 次: 乱れを E(φ) c と書くと、c は 1 次では変わらず（符号 Λ = ±1 を除く）、2 次で少しずつ変わる。位相は毎歩 3 倍になって円全体に散らばるので、φ で平均した係数の表 Q を使う:  dc/dn = Q(c, c)。
   位相のずれと全体の大きさの向き（Λ = 3）は、粒の位相・大きさの決め直しなので除く。添字の基底の取り替えと板の組替え（134 個）も除く。1 歩と交換するので、残りの動きに影響しない。
   （除かずに平均を取ると、θ = 0°, 90°, … で、付け替えの向き 2 つが重なって読み方が発散し、平均が収まらない。はじめはそうして、点の数の確認で止まった。）
   平均は、等間隔の点で取る。点の数を 2 通りにして、係数が一致することを確かめる。
3 走行と同じ初期値から dc/dn を解き（4 次のルンゲ・クッタ、刻み 2 通り）、12/22 と 12/24 の走行 4 本と比べる。
   比べる量は「合わない残り」: 720 席の全体を、粒の形（位相と大きさは自由）、基底の取り替え、板の組替えで合わせられるだけ合わせた残りの大きさ ÷ 粒の大きさ。塊の中と外の両方を含む。
   式は c → s c、n → n / s で変わらない。だから、かかる歩数は乱れの強さに反比例する。
数値は倍精度。
出力: runs/analysis_one_pair_second_order_20261224/summary.txt、slow_equation_against_runs.tsv、coefficients.npz（Git には入れない。このプログラムで作り直せる）
"""
import importlib, multiprocessing as mpx, pathlib
from collections import Counter
import numpy as np
import scipy.sparse as ss
import scipy.sparse.csgraph as cg
G = importlib.import_module("analysis_growth_of_a_small_disturbance_inside_the_blocks_of_one_pair_and_two_pairs_first_order_proof_and_check_against_the_engine_20261224"); L, R = G.L, G.R; R6 = importlib.import_module("readout_6_one_pair_form_phase_strength_outside_20261222")
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/analysis_one_pair_second_order_20261224"; NP, N, K, D, TXT = 5, 12, 9, 720, []; KS = np.arange(-K, K + 1); PERM = [4, 5, 6, 7, 0, 1, 2, 3, 8, 9, 10, 11]; rot = lambda t: np.cos(t) * np.eye(4) + np.sin(t) * R[1]


def say(s):
    TXT.append(s); print(s, flush=True)


def pair(f):
    M = np.zeros((NP, N, N)); M[0, 0:4, 4:8], M[1, 0:4, 4:8], M[2, 4:8, 0:4], M[3, 4:8, 0:4] = L[0], L[1], L[2] @ rot(4 * f), L[3] @ rot(4 * f); return M


def post(X, f):
    q = np.eye(N); q[0:4, 0:4] = rot(8 * f); Y = q @ X @ q.T; Y = Y[..., PERM, :][..., :, PERM].copy(); Y[..., 0, :, :] *= -1; return Y


tri = lambda a, b, c: np.einsum("...pia,...jab,...pbk->...jik", a, b, c, optimize=True)


def second(e, x, p):
    """tri の 6 つの並びの和: 乱れ x（1 つ）と e（まとめて）、粒 p。e に掛かる部分を先に作る（値は tri の和と同じ、速い）"""
    g = np.einsum("jab,pbk->jpak", p, x) + np.einsum("jab,pbk->jpak", x, p); f = np.einsum("pia,jab->jpib", p, x) + np.einsum("pia,jab->jpib", x, p); c = np.einsum("pia,pbk->ikab", p, x) + np.einsum("pia,pbk->ikab", x, p)
    return np.einsum("dpia,jpak->djik", e, g, optimize=True) + np.einsum("jpib,dpbk->djik", f, e, optimize=True) + np.einsum("ikab,djab->djik", c, e, optimize=True)


def J(f):
    P, e = pair(f), np.eye(D).reshape(D, NP, N, N); return post(tri(e, P[None], P[None]) + tri(P[None], e, P[None]) + tri(P[None], P[None], e), f).reshape(D, D).T / 2


def null(M):
    _, s, v = np.linalg.svd(M, full_matrices=True); return v[int((s > 1e-9).sum()):].conj().T


def first_order():
    S = 48; F = np.fft.fft(np.array([J(2 * np.pi * a / S) for a in range(S)]), axis=0) / S; har = {l if l <= S // 2 else l - S: F[l] for l in range(S) if np.abs(F[l]).max() > 1e-12}; A = sum(np.abs(v) for v in har.values()) > 1e-12; n, lab = cg.connected_components(ss.csr_matrix(A | A.T), directed=False); sec = []; m = len(KS)
    for s in range(n):
        I = np.flatnonzero(lab == s); d = len(I); row = {}
        for h in range(-K + min(har), K + max(har) + 1):
            B = np.zeros((d, d * m), complex)
            for a, k in enumerate(KS):
                if h - k in har:
                    B[:, a * d:(a + 1) * d] = har[h - k][np.ix_(I, I)]
            row[h] = B
        V = null(np.vstack([B for h, B in row.items() if h % 3 or abs(h // 3) > K])); up = np.vstack([row.get(3 * k, np.zeros((d, d * m))) for k in KS])
        while V.shape[1]:                                # J E が E(3φ) の形に戻り続ける部分だけ残す
            Y = up @ V; r = Y - V @ (V.conj().T @ Y)
            if np.abs(r).max() < 1e-9:
                break
            V = V @ null(r)
        if V.shape[1]:
            M = V.conj().T @ up @ V
            for lam in (1, -1, 3):
                sec += [(lam, I, c.reshape(m, d)) for c in (V @ null(M - lam * np.eye(len(M)))).T]
    return sec


def section(sec, f):
    M = np.zeros((D, len(sec)), complex); e = np.exp(1j * f * KS)
    for j, (_, I, c) in enumerate(sec):
        M[I, j] = c.T @ e
    return M


def tangents(f):
    """合わせてよい向き: 基底の取り替え 144、板の組替え 10、位相、大きさ"""
    return moves(pair(f)) + [phase_dir(f), pair(f).ravel()]


def moves(P):
    g = []
    for a in range(N):
        for b in range(N):
            x = np.zeros((N, N)); x[a, b] = 1; g.append((x @ P - P @ x).ravel())
    for i in range(NP):
        for j in range(i):
            d = np.zeros_like(P); d[i], d[j] = P[j], -P[i]; g.append(d.ravel())
    return g


def phase_dir(f):
    d = np.zeros((NP, N, N)); d[2:4, 4:8, 0:4] = pair(f)[2:4, 4:8, 0:4] @ R[1]; return d.ravel()


def split(sec):
    """座標の取り直し: 列の順に、崩れ q、付け替え g、位相と大きさ。Λ ごとに分ける"""
    lam = np.array([s[0] for s in sec]); q, g, ls = [], [], []
    for l in (1, -1):
        I = np.flatnonzero(lam == l); A = 0
        for f in 2 * np.pi * (np.arange(24) + .37) / 24:
            u, v, _ = np.linalg.svd(np.array(moves(pair(f))).T, full_matrices=False); u = u[:, v > 1e-9 * v[0]]; E = section(sec, f)[:, I]; E = E - u @ (u.T @ E); A = A + E.conj().T @ E
        w, V = np.linalg.eigh(A); k = int((w < 1e-9).sum()); full = np.zeros((len(lam), len(I)), complex); full[I] = V; g.append(full[:, :k]); q.append(full[:, k:]); ls += [l] * (len(I) - k)
    e = np.eye(len(lam))[:, lam == 3]; U = np.hstack(q + g + [e]); return U, np.array(ls), sum(x.shape[1] for x in g)


def one_sample(a):
    """位相 f での 2 次の係数（崩れの向きだけ）。結果の 1 歩後の J を掛けて、残る向きの座標で読む"""
    f, sec, U, ls = a; m = len(ls); P, E = pair(f).astype(complex), section(sec, f) @ U[:, :m]; e = E.T.reshape(-1, NP, N, N); B = np.linalg.lstsq(section(sec, 9 * f) @ U, J(3 * f), rcond=None)[0][:m] / ls[:, None]; out = np.zeros((m,) * 3, complex)
    for i in range(m):
        out[:, i, :] = B @ (post(second(e, e[i], P), f).reshape(m, D).T / 4)
    return out * (ls[:, None, None] == ls[None, :, None] * ls[None, None, :]) * ls[:, None, None]      # 偶数歩と奇数歩で打ち消さない組だけ


def table(sec, U, ls, ns, pool):
    Q = 0
    for q in pool.imap_unordered(one_sample, [(2 * np.pi * (a + .31) / ns, sec, U, ls) for a in range(ns)]):
        Q = Q + q / ns
    return Q


def start(sec, U, ls, e, inside):
    f = np.arctan2(4, 3) / 4; T = np.zeros((NP, N, N)); a = 4 * 2. ** e; j, i, k = np.indices((NP, N, N)); n = 144 * j + 12 * i + k; T = a * np.cos(np.sqrt(2) * n)
    if not inside:
        T = np.where(INS, 0, T)
    return np.linalg.lstsq(section(sec, 3 * f) @ U, J(f) @ T.ravel(), rcond=None)[0][:len(ls)] / ls


INS = np.zeros((NP, N, N), bool); INS[0:2, 0:4, 4:8] = INS[2:4, 4:8, 0:4] = True


def rest_form(sec, U, ls, ns=64):
    """合わない残りの 2 乗 ÷ 粒の 2 乗（16）を、位相と偶数歩・奇数歩で平均した行列 W: c† W c"""
    W = 0
    for a in range(ns):
        f = 2 * np.pi * (a + .17) / ns; u, v, _ = np.linalg.svd(np.array(tangents(f)).T, full_matrices=False); u = u[:, v > 1e-9 * v[0]]; E = section(sec, f) @ U[:, :len(ls)]; E = E - u @ (u.T @ E); W = W + E.conj().T @ E / ns / 16
    return W * (ls[:, None] == ls[None, :])


def rest_of_run(a):
    """保存した状態の、合わない残り。いちばん近い粒を、付け替えを施しながら繰り返し求める"""
    d, t = a; T = R6.st(d, t)[:NP]; c = lambda X, b: np.array([(L[b].dot(R[n]) * X).sum() / 4 for n in range(4)]); s0 = 1 if t % 2 == 0 else -1; f, b = ((slice(0, 4), slice(4, 8)), (slice(4, 8), slice(0, 4)))[:: s0]; z, w = s0 * c(T[0][f], 0), c(T[2][b], 2); g = np.linalg.norm
    for _ in range(30):
        A, B = G.blocks([z], [w], s0); P = np.zeros((NP, N, N)); P[0][f], P[1][f], P[2][b], P[3][b] = *A, *B; dp = np.zeros_like(P); dp[2][b], dp[3][b] = G.blocks([z], [G.qm(w, [0, 1, 0, 0])], s0)[1]; sz = np.zeros_like(P); sz[0][f], sz[1][f] = A; V = np.array(moves(P) + [dp.ravel(), P.ravel(), sz.ravel()]).T; r = (T - P).ravel(); q = np.linalg.lstsq(V, r, rcond=1e-9)[0]; left = g(V @ q) / g(P)
        if left < 1e-12:
            return t, g(r) / g(P)
        if not np.isfinite(left) or left > .5:
            break
        X = q[:144].reshape(N, N); O = np.zeros((NP, NP)); k = 144
        for i in range(NP):
            for j in range(i):
                O[i, j], O[j, i] = q[k], -q[k]; k += 1
        ex = lambda Y: np.linalg.solve(np.eye(len(Y)) - Y / 2, np.eye(len(Y)) + Y / 2); T = ex(-X) @ T @ ex(X); T = np.einsum("ij,jab->iab", ex(-O), T); w = (np.array(w) + q[154] * np.array(G.qm(w, [0, 1, 0, 0]))) * (1 + q[155]); z = np.array(z) * (1 + q[155] + q[156])
    return t, float("nan")


def solve(Q, W, c, T, h, stop=.3):
    A = ss.csr_matrix(np.where(np.abs(Q) > 1e-10, Q, 0).reshape(len(c), -1)); f = lambda x: A @ np.outer(x, x).ravel(); sh = lambda x: float(np.sqrt((x.conj() @ W @ x).real)); r = [(0.0, sh(c))]
    for n in range(int(round(T / h))):
        a = f(c); b = f(c + h / 2 * a); d = f(c + h / 2 * b); g = f(c + h * d); c = c + h / 6 * (a + 2 * b + 2 * d + g); r.append(((n + 1) * h, sh(c)))
        if not r[-1][1] < stop:
            break
    return r


def main():
    OUT.mkdir(parents=True, exist_ok=True); sec = first_order(); lam = np.array([s[0] for s in sec]); err = np.abs(J(.4321) @ section(sec, .4321) - section(sec, 3 * .4321) * lam).max(); X, f = np.eye(D), .1234; rk = []
    for _ in range(5):
        X = J(f) @ X; f *= 3; rk.append(int(np.linalg.matrix_rank(X, tol=1e-9)))
    g = np.array(moves(pair(.7))).T; E = section(sec, .7); gd, both = np.linalg.matrix_rank(g, tol=1e-9), np.linalg.matrix_rank(np.hstack([E, g]), tol=1e-7); U, ls, ng = split(sec)
    say(f"1 first order, 720 seats inside and outside: directions carried from step to step {len(sec)}: factor (against the pair, 2 per step) {dict(Counter(lam.tolist()))}; error of the carrying {err:.1e}; rank of the map after 1..5 steps {rk}. So everything else is gone after one step, and nothing but the phase and the size (factor 3) grows"); say(f"  of these, changes of basis and mixing of plates: {gd} (all inside the {len(sec)}: {both == len(sec)}); phase and size 2; left as real changes of the form: {len(ls)}"); assert set(rk) == {len(sec)} and err < 1e-12 and both == len(sec) and ng == gd
    x = section(sec, .7).T.reshape(-1, NP, N, N)[:9]; q = pair(.7).astype(complex); a = x[4][None]; y = tri(a, x, q[None]) + tri(x, a, q[None]) + tri(a, q[None], x) + tri(x, q[None], a) + tri(q[None], a, x) + tri(q[None], x, a); assert np.abs(y - second(x, x[4], q)).max() < 1e-12
    with mpx.Pool(8) as p:
        Q, Q2 = table(sec, U, ls, 256, p), table(sec, U, ls, 211, p)
    say(f"2 averaged coefficients: largest {np.abs(Q).max():.4f}, not zero {int((np.abs(Q) > 1e-10).sum())} of {Q.size}; 256 and 211 sample points differ by {np.abs(Q - Q2).max():.1e}"); assert np.abs(Q - Q2).max() < 1e-10
    W = rest_form(sec, U, ls); np.savez_compressed(OUT / "coefficients.npz", Q=Q, W=W, ls=ls); runs = {"outside_only": H / "runs/one_pair_none_6000_steps_20261222", "inside_and_outside": H / "runs/one_pair_inside_and_outside_6000_steps_20261224"}; tsv = ["run\ttau\trest_by_the_slow_equation\trest_in_the_run_mean_of_50_steps"]
    for ex, tag in ((-14, "2p14"), (-10, "2p10")):
        for nm, folder in runs.items():
            d = folder / f"none__{tag}"; ts = [t for t in sorted(int(x.stem[-6:]) for x in (d / "states").glob("*.tri2")) if t > 1]
            with mpx.Pool(8) as p:
                m = np.array(p.map(rest_of_run, [(d, t) for t in ts], chunksize=8))
            c = start(sec, U, ls, ex, nm != "outside_only"); h = 20 if ex == -14 else 2.5; a, b = solve(Q, W, c, 6000, h), solve(Q, W, c, 6000, h / 2); B = dict(b); av = lambda t: float(np.mean(m[np.abs(m[:, 0] - t) <= 25, 1])); a5 = [(t, x) for t, x in a if t % 100 == 0]; tsv += [f"{nm}__{tag}\t{t:g}\t{x:.6e}\t{av(t):.6e}" for t, x in a5]
            say(f"3 {nm} {tag}: rest that no pair fits, slow equation / run (mean of 50 steps): " + "  ".join(f"{t:g}: {x:.4g} / {av(t):.4g}" for t, x in a5 if t % (500 if ex == -14 else 300) == 0)); ok = [abs(x / av(t) - 1) for t, x in a5 if np.isfinite(av(t))]; say(f"     largest relative difference to step 1000 {max(ok[:11]):.3f}, to step 3000 {max(ok[:31]):.3f}, to the end {max(ok):.3f}; two step sizes to step 1000 {max(abs(B[t] / x - 1) for t, x in a if t <= 1000 and t in B):.1e}" + (f"; slow equation passes 0.3 at step {a[-1][0]:g} ({b[-1][0]:g} with half the step size)" if a[-1][0] < 6000 else ""))
    for nm in runs:
        c = start(sec, U, ls, -14, nm != "outside_only"); a, b = solve(Q, W, c, 300000, 40), solve(Q, W, c, 300000, 20); say(f"  {nm} 2^-14, slow equation continued to 300000: last step {a[-1][0]:g}, rest {a[-1][1]:.3g} (half the step size: {b[-1][0]:g}, {b[-1][1]:.3g}); peaks before that: " + ", ".join(f"{a[i][0]:g} ({a[i][1]:.2g})" for i in range(1, len(a) - 1) if a[i][1] > a[i - 1][1] and a[i][1] > a[i + 1][1])[:500])
    (OUT / "slow_equation_against_runs.tsv").write_text("\n".join(tsv) + "\n"); (OUT / "summary.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__":
    main()
