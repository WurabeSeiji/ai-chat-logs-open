#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""上り坂の途中の値だけから、平均した 2 次の式で山の高さと時期を求め、走行と比べる。新しい走行はしない。2026-12-24
出発点: 走行の前後 25 歩の平均 m_n（10 歩の平均でも行い、平均の幅で変わらないかを見る）。上り坂を歩数で等分した 0, 1/4, 1/2, 3/4 の所と、最後の坂（2p10 の 5,286 歩から）は決めた歩（下の LAST）。
z の読み方: 出発点から育ち続ける向き u* に着くとき（exact_14 の ray）、2 Q(u*, d) = 2 g d となる d（1 つのときだけ）を使い、r を a u* + b d に射影して z = a + i b。z' = g z^2 なら、1/z は 1 歩に -g ずつ動き、虚部は変わらず、山の高さは 1/|Im(1/z)|、時期は Re(1/z)/g 歩後。
出力: slow/height_of_peaks.txt
"""
import importlib, multiprocessing as mp
import numpy as np
from scipy.integrate import solve_ivp
E14 = importlib.import_module("exact_14_peaks_that_come_back_and_the_last_one_direction_and_growth_20261224"); Q, q2 = E14.Q, E14.q2; T = []; LAST = (5286, 5350, 5400, 5440, 5480, 5500, 5520, 5540, 5560, 5570, 5580, 5590, 5600)


def say(s): T.append(s); print(s, flush=True)


def ahead(r, far=3000, top=10.):
    """平均した式の、次の山（高さ, 何歩後）。山が来る前に大きさ top を超えたら発散"""
    big = lambda t, y: np.linalg.norm(y) - top; big.terminal = True; peak = lambda t, y: y @ q2(y, y) / np.linalg.norm(y) ** 3; peak.terminal = True; peak.direction = -1
    s = solve_ivp(lambda t, y: q2(y, y), (0, far), r, method="DOP853", rtol=1e-11, atol=1e-15, events=(big, peak))
    if len(s.t_events[1]): return f"peak {np.linalg.norm(s.y_events[1][0]):.4g} after {s.t_events[1][0]:.0f}", s.t_events[1][0]
    return (f"diverges after {s.t_events[0][0]:.1f}" if len(s.t_events[0]) else "no peak found"), None


def plane(r):
    u, k, res, _ = E14.ray(r)
    if not (res < 1e-12 and k > 1e-6): return None
    _, w, V = np.linalg.svd(2 * np.einsum("abm,a->mb", Q, u) - 2 * k * np.eye(len(u))); B = V[w < 1e-8].T          # 直交する基底で取る（u* 自身を含む）
    if B.shape[1] != 2: return k, None, None, B.shape[1]
    assert np.linalg.norm(u - B @ (B.T @ u)) < 1e-9; d = B @ np.array([-(u @ B[:, 1]), u @ B[:, 0]]); return k, complex(r @ u, r @ d), 1 - ((r @ u) ** 2 + (r @ d) ** 2) / (r @ r), 2


def one(a):
    W, nm, n = a; E14.W = W; m = E14.smooth(E14.Z[nm])[n]; t, h = ahead(m); return np.linalg.norm(m), t, h, plane(m)


def main():
    J = []
    for W in (25, 10):
        for nm in E14.RUNS:
            E14.W = 25; s = np.linalg.norm(E14.smooth(E14.Z[nm]), axis=1); ex = [n for n in range(26, len(s) - 1) if (s[n] > s[n - 1] and s[n] >= s[n + 1]) or (s[n] < s[n - 1] and s[n] <= s[n + 1])]; p = [0] + ex + [len(s) - 26]
            for a, b in zip(p, p[1:]):
                if s[b] <= 1.15 * s[a]: continue
                last = nm == "2p10" and b == p[-1]; J.append((W, nm, a, b, last, s[b], LAST if last else [a + (b - a) * i // 4 for i in range(4)]))
    with mp.Pool(8) as P: R = iter(P.map(one, [(j[0], j[1], n) for j in J for n in j[6]], chunksize=1))
    err = {}
    for W, nm, a, b, last, sb, ns in J:
        say(f"mean of {2 * W + 1} steps, {nm} rise {a} -> {b}: " + ("the last one, not coming back" if last else f"peak in the run (mean of 51 steps) {sb:.4g} at {b}"))
        for i, n in enumerate(ns):
            s0, t, h, o = next(R); say(f"  from {n} (size {s0:.4g}): {t}" + (f" = step {n + h:.0f}" if h else "") + ("" if o is None else f" | growing direction g {o[0]:.4f}" + (f", z = {o[1]:.4g}, share outside the plane {o[2]:.3f}: height 1/|Im 1/z| = {1 / abs((1 / o[1]).imag):.4g}, after {(1 / o[1]).real / o[0]:.0f}" if o[1] is not None else f" ({o[3]} directions of the same rate)")))
            if not last and h: err.setdefault((W, i), []).append((float(t.split()[1]) / sb - 1, n + h - b))
    for (W, i), v in sorted(err.items()): v = np.array(v); say(f"mean of {2 * W + 1} steps, from {i}/4 of the rise, {len(v)} peaks that came back: height, largest error {100 * abs(v[:, 0]).max():.1f}%, median {100 * np.median(abs(v[:, 0])):.1f}%; time, largest error {abs(v[:, 1]).max():.0f} steps")
    (E14.SLOW / "height_of_peaks.txt").write_text("\n".join(T) + "\n")


if __name__ == "__main__": main()
