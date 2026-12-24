#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""2^-10 の粒で、平均しない 2 次の式が 5,207 歩までに発散したことが、計算の都合（向きが重なる位相での読み方、丸め）で出たものでないかを調べる。2026-12-24
変えるもの: (a) 最小二乗で捨てる固有値の境 1e-10 を 1e-8、1e-12 に、(b) 初期の c を 1e-9 だけ大きくする。元の条件も同じ形で計算し直す。φ_n は保存した phases_of_the_runs.tsv を使う。
見るもの: 発散する歩、その前の合わない残りの上がり方（1 / 残り が 1 歩に一定ずつ減れば、大きさの 2 乗に比例する増え方）、上がっている間の 1 歩ごとの最大の変化（1 歩で急に跳んでいれば、読み方の発散を疑う）。
出力: runs/analysis_one_pair_second_order_every_step_20261224/check_of_the_loss_2p10.txt、check_of_the_loss_2p10.tsv
"""
import importlib, multiprocessing as mpx
import numpy as np
B = importlib.import_module("analysis_one_pair_second_order_every_step_with_the_phases_of_the_runs_not_averaged_20261224"); A = B.A
CASES = {"cut_1e-10": (1e-10, 1), "cut_1e-8": (1e-8, 1), "cut_1e-12": (1e-12, 1), "start_1e-9_larger": (1e-10, 1 + 1e-9)}


def go(nm):
    cut, k = CASES[nm]

    def solve(E, y):
        w, V = np.linalg.eigh(E.conj().T @ E); q = w > cut * w[-1]; V = V[:, q]; return V @ ((V.conj().T @ (E.conj().T @ y)) / w[q])
    d = np.genfromtxt(B.OUT / "phases_of_the_runs.tsv", skip_header=1); phi = d[d[:, 0] == -10, 2]; e = -10; j, i, l = np.indices((B.NP, B.N, B.N)); x = 4 * 2. ** e * np.cos(np.sqrt(2) * (144 * j + 12 * i + l)); size, c = [], None
    for n in range(len(phi) - 1):
        f = phi[n]; P = A.pair(f)
        if n:
            size.append((n, float(np.sqrt((abs(c) ** 2).sum())))); x = (B.e104(f) @ c).real.reshape(B.NP, B.N, B.N)
            if not np.linalg.norm(x) < 4:
                break
        y = A.post(B.quad(x, P), f) / 2; y = A.post(B.lin(y, A.pair(3 * f)), 3 * f) / 2; y = solve(B.e240(9 * f), y.ravel())[:B.M] / B.LS; c = (k * solve(B.e240(3 * f), A.J(f) @ x.ravel())[:B.M] if n == 0 else c * B.LS) + y
    return nm, np.array(size)


if __name__ == "__main__":
    txt, rows = [], ["case\ttau\tsize_of_c"]
    with mpx.Pool(4) as p:
        for nm, s in p.imap(go, CASES):
            rows += [f"{nm}\t{int(t)}\t{v:.10g}" for t, v in s]; t, v = s.T; end = t[-1]; k = np.flatnonzero(v > .2 * v[-1]); up = v[1:] / v[:-1]; w = t[1:] > end - 200; w1 = w & (t[1:] < end - 3); txt.append(f"{nm}: last step {int(end)}, size of c there {v[-1]:.3g} (start {v[0]:.3g}); size at some steps before: " + "  ".join(f"-{b}: {v[-1 - b]:.4g}" for b in (200, 100, 50, 30, 20, 10, 5, 3, 2, 1) if b < len(v)) + f"; largest ratio in one step, last 200 without the last 3: {up[w1].max():.3f}, whole run before that: {up[~w].max():.3f}"); print(txt[-1], flush=True)
    (B.OUT / "check_of_the_loss_2p10.txt").write_text("\n".join(txt) + "\n"); (B.OUT / "check_of_the_loss_2p10.tsv").write_text("\n".join(rows) + "\n")
