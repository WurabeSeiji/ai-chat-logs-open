#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つの乱れの 2 次の式を、位相で平均せずに 1 歩ずつ進め、走行と比べる。エンジンの新しい走行はしない。2026-12-24
問い: 平均した 2 次の式（analysis_one_pair_second_order_averaged_…）と走行のずれ、2^-10 の粒が壊れたことは、平均で落とした 2 次の効きで説明できるか。それとも 3 次以上の効きか。
記号は平均の式と同じ。粒 P(φ)、θ = 4φ、1 次で変わらない向き E(φ)（J(φ) E(φ) = 2 E(3φ) Λ）、崩れの座標 c（104 個）。
1 位相 φ_n を走行から読む:
   保存した状態の間の歩は、保存した状態から倍精度で Tri を進めて埋める。次に保存した状態との差を区間ごとに記録する（倍精度の丸めは 1 歩に 3 倍で育つので、10 歩で 1e-11 ほどのはず）。
   状態は毎歩、同じ座標（粒が pair(φ) の形になる基底と板の取り方）に直す。取り直し（基底は i と k に互いに逆の変換、板は回転。どちらも Tri と交換する）は積み重ねておき、保存した状態を読み込むたびに同じ取り直しを施す。φ は連続に追うので、符号と枝の取り違えは無い。
   φ は、E(φ) の 240 の向きで乱れを読んだときに、位相のずれの座標が 0 になるように決める。
2 式:  c_(n+1) = Λ c_n + Λ^-1 [E(9φ_n) で読んだ、J(3φ_n) q(φ_n; c_n) の崩れの座標]。q は乱れの 2 次の項（粒 1 つ、乱れ 2 つの Tri の和）を 2 で割り、次の座標に直したもの。
   使うのは初期値と φ_n だけ。走行の c は使わない。合わせた数は無い。3 次の項は入れない。
3 比べる量: 合わない残り（前のプログラムの rest_of_run と同じ意味）。歩ごとに比べる（平均しない）。
   2^-12 と 2^-10 では、ほかの走行の φ_n を使った場合も計算し、通る位相の違いだけでどれだけ変わるかを見る。
出力: runs/analysis_one_pair_second_order_every_step_20261224/（summary.txt、second_order_every_step.tsv、phases_of_the_runs.tsv。coefficients.npz は Git に入れない）
引数: 歩数の上限（省略で最後まで。上限を付けたときは書き出さない）
"""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[k] = "1"
import importlib, multiprocessing as mpx, sys, time
import numpy as np
A = importlib.import_module("analysis_one_pair_second_order_averaged_over_the_phase_slow_equation_against_the_runs_20261224")
H, NP, N, D = A.H, A.NP, A.N, A.D; OUT = H / "runs/analysis_one_pair_second_order_every_step_20261224"; NEW, OLD = H / "runs/one_pair_inside_and_outside_2p12_2p11_6000_steps_20261224", H / "runs/one_pair_inside_and_outside_6000_steps_20261224"; RUNS = {-14: OLD / "none__2p14", -12: NEW / "none__2p12", -11: NEW / "none__2p11", -10: OLD / "none__2p10"}; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def basis():
    """E(φ) の係数（240 の向き × φ の倍音）。作るのに 1 分かかるので保存して使い回す（Git には入れない。無ければ作り直す）"""
    f = OUT / "coefficients.npz"
    if not f.exists():
        sec = A.first_order(); U, ls, _ = A.split(sec); T = np.zeros((D, len(sec), len(A.KS)), complex)
        for j, (_, I, c) in enumerate(sec):
            T[I, j] = c.T
        OUT.mkdir(parents=True, exist_ok=True); np.savez_compressed(f, T=np.einsum("djk,jm->dmk", T, U, optimize=True), ls=ls)
    z = np.load(f); return z["T"], z["ls"]


TEN, LS = basis(); M = len(LS); e240 = lambda f: TEN @ np.exp(1j * f * A.KS); e104 = lambda f: TEN[:, :M] @ np.exp(1j * f * A.KS)      # E(φ) を U の座標で
tri = lambda T: np.einsum("pia,jab,pbk->jik", T, T, T, optimize=True)
lin = lambda x, P: A.tri(x, P, P) + A.tri(P, x, P) + A.tri(P, P, x); quad = lambda x, P: A.tri(x, x, P) + A.tri(x, P, x) + A.tri(P, x, x)


def solve(E, y):
    """最小二乗。正規方程式（重なる向きがあるので、小さい固有値は捨てる）"""
    w, V = np.linalg.eigh(E.conj().T @ E); k = w > 1e-10 * w[-1]; V = V[:, k]; return V @ ((V.conj().T @ (E.conj().T @ y)) / w[k])


def cay(X):
    n = np.eye(len(X)); return np.linalg.solve(n - X / 2, n + X / 2)


def track(a):
    """走行を毎歩の状態に戻し、φ_n と、座標のずれを返す"""
    e, top = a; d = RUNS[e]; ts = [t for t in sorted(int(x.stem[-6:]) for x in (d / "states").glob("*.tri2")) if t <= top]; S = set(ts); G, O = np.eye(N), np.eye(NP); f = np.arctan2(4, 3) / 4; gap, phi, sh = [], {}, {}; iu = [(i, j) for i in range(NP) for j in range(i)]; act = lambda T: np.einsum("ij,jab->iab", O, G @ T @ np.linalg.inv(G)); T = 0
    pd = np.linalg.norm(A.phase_dir(.3)); cp = [None, None]
    for t in range(ts[-1] + 1):
        if t in S:
            X = act(A.R6.st(d, t)[:NP])
            if t:
                X = X * ((X * T).sum() / (X * X).sum()); gap.append((t, float(np.linalg.norm(X - T) / np.linalg.norm(T))))
            T = X * (4 if t == 0 else 1)
        for it in range(3):                              # 粒の形に直す: 基底と板の小さい取り直し、φ と大きさ
            P = A.pair(f); r = (T - P).ravel(); V = np.array(A.moves(P) + [A.phase_dir(f), P.ravel()]).T; VV = V.T @ V; q = np.linalg.solve(VV + 1e-3 * np.eye(len(VV)), V.T @ r); g = cay(-q[:144].reshape(N, N)); o = np.zeros((NP, NP))
            for k, (i, j) in enumerate(iu):
                o[i, j], o[j, i] = q[144 + k], -q[144 + k]
            o = cay(-o); T = np.einsum("ij,jab->iab", o, g @ T @ np.linalg.inv(g)) / (1 + q[-1]); G, O = g @ G, o @ O; f += q[-2] / 4
        x = (T - A.pair(f)).ravel()
        if np.linalg.norm(x) / 4 > .5 or not np.isfinite(x).all():
            break                                        # 粒の形を失った
        if t:                                            # 位相と大きさの座標（E の 239, 240 列目）を φ と大きさに移す
            for it in range(2):
                E = e240(f); a_ = solve(E, (T - A.pair(f)).ravel()); y = (E[:, -2:] @ a_[-2:]).real; b, s = np.linalg.lstsq(np.array([A.phase_dir(f), A.pair(f).ravel()]).T, y, rcond=None)[0]; f += b / 4; T = T / (1 + s)
        phi[t] = f; x = (T - A.pair(f)).ravel(); q = np.eye(N); q[0:4, 0:4] = A.rot(8 * f); s = np.ones(NP); s[0] = -1; p = np.eye(N)[A.PERM] @ q; T = tri(T) / 2; T = np.einsum("i,iab->iab", s, p @ T @ p.T); G, O = p @ G, s[:, None] * O; f = 3 * f % (2 * np.pi)
    return e, np.array([phi[t] for t in sorted(phi)]), gap


def rest(c, f):
    u, v, _ = np.linalg.svd(np.array(A.tangents(f)).T, full_matrices=False); u = u[:, v > 1e-6 * v[0]]; x = (e104(f) @ c).real; return float(np.linalg.norm(x - u @ (u.T @ x)) / 4)


def march(a):
    """2 次の式を phi に沿って進める"""
    e, phi, ts = a; ts = set(ts); a4 = 4 * 2. ** e; j, i, k = np.indices((NP, N, N)); x = a4 * np.cos(np.sqrt(2) * (144 * j + 12 * i + k)); out = []; c = None
    for n in range(len(phi) - 1):
        f = phi[n]; P = A.pair(f)
        if n:
            if n in ts:
                out.append((n, rest(c, f)))
            x = (e104(f) @ c).real.reshape(NP, N, N)
            if not np.linalg.norm(x) < 4:
                out.append((n, float("inf"))); break
        y = A.post(quad(x, P), f) / 2; y = A.post(lin(y, A.pair(3 * f)), 3 * f) / 2; y = solve(e240(9 * f), y.ravel())[:M] / LS
        c = (solve(e240(3 * f), A.J(f) @ x.ravel())[:M] if n == 0 else c * LS) + y
    return e, np.array(out).reshape(-1, 2)


def main(top):
    t0 = time.time(); X = np.eye(D)[5].reshape(NP, N, N); f = .3
    assert abs((A.post(lin(X, A.pair(f)), f).ravel() / 2 - A.J(f)[:, 5])).max() < 1e-12 and abs(A.post(tri(A.pair(f)), f) / 2 - A.pair(3 * f)).max() < 1e-12
    with mpx.Pool(6) as p:
        tr = {e: (phi, gap) for e, phi, gap in p.imap_unordered(track, [(e, top) for e in RUNS])}
        for e in RUNS:
            phi, gap = tr[e]; g = np.array([x[1] for x in gap]); k = int(g.argmax()); say(f"1 2^{e}: phases of steps 0..{len(phi) - 1}; between the filled-in steps and the saved states: median {np.median(g):.1e}, largest {g.max():.1e} at step {gap[k][0]}; phase against 3 x the phase before: largest difference {np.abs((np.diff(4 * phi) - 8 * phi[:-1] + np.pi) % (2 * np.pi) - np.pi).max():.1e}")
        say(f"   {time.time() - t0:.0f} s"); R = {}
        for e in RUNS:
            r = np.genfromtxt(NEW / "readout.tsv", skip_header=1); r = r[r[:, 0] == e]; R[e] = dict(zip(r[:, 1].astype(int), r[:, 10]))
        pairs = [(e, e) for e in RUNS] + [(e, o) for e in (-12, -10) for o in RUNS if o != e]; res = []
        for (e, o), x in zip(pairs, p.imap(march, [(e, tr[o][0], [t for t in R[e] if t > 1]) for e, o in pairs])):
            res.append(x); print("done", e, o, f"{time.time() - t0:.0f} s", flush=True)
    rows = ["strength_log2\tphases_of_run\ttau\trest_second_order_every_step\trest_in_the_run"]; s = {}
    for (e, m), o in zip(res, [o for _, o in pairs]):
        s[e, o] = m; rows += [f"{e}\t{o}\t{int(t)}\t{v:.8g}\t{R[e].get(int(t), float('nan')):.8g}" for t, v in m]
    say(f"   {time.time() - t0:.0f} s")
    for e, o in pairs:
        m = s[e, o]; run = np.array([R[e].get(int(t), np.nan) for t in m[:, 0]]); d = np.abs(m[:, 1] / run - 1); say(f"2 2^{e} with the phases of 2^{o}: to step {int(m[-1, 0])}, last {m[-1, 1]:.4g}; largest difference from the run at single steps, step x strength to 0.1 / 0.3 / 0.5 / 1 / 1.4 / 2 / 2.9 / 5.4: " + "  ".join(f"{np.nanmax(d[m[:, 0] * 2. ** e <= x]):.3f}" for x in (.1, .3, .5, 1, 1.4, 2, 2.9, 5.4)) + f"; largest rest {m[:, 1].max():.4g} at {int(m[m[:, 1].argmax(), 0])}")
    say(f"   {time.time() - t0:.0f} s")
    if top >= 6000:
        OUT.mkdir(parents=True, exist_ok=True); (OUT / "second_order_every_step.tsv").write_text("\n".join(rows) + "\n"); (OUT / "phases_of_the_runs.tsv").write_text("strength_log2\ttau\tphi\n" + "\n".join(f"{e}\t{t}\t{v:.15g}" for e in RUNS for t, v in enumerate(tr[e][0])) + "\n"); (OUT / "summary.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 6000)
