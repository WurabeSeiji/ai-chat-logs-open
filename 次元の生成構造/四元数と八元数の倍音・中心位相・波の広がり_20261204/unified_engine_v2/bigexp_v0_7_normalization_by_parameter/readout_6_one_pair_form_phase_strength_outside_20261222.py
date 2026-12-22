#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：粒 1 つの 6 本。状態は変えない。2026-12-22
  outside : 粒の塊（板 0..3 の (0→1) と (1→0)）の外の、二乗和の割合
  shape   : 塊 1 つずつの 4×4 が「回転の定数倍」から外れる最大（二乗和が全体の 1e-2 より大きい塊だけ。粒の塊は 0.25 ずつ）
  plate   : 4 枚の板の強さの割合の最小と最大（等しければ 0.25）
  Omega   : 行きと帰りの塊の積の回転角（度、0..180。午後の omega と同じ式）
  step2   : 2 歩前の状態との角（度、全体の大きさと符号は除く）
確認: 乱れなし none は、行き・帰りの位相の和が毎歩 3 倍になるので、|cosΩ| を 3 倍角の式 c → 4c³ − 3c（9,000 ビット、0 歩目の 3/5 から）と全部の保存歩で比べる。
出力: runs/one_pair_6_runs_20261222/readout.tsv、readout_summary.txt
"""
import importlib, multiprocessing as mpx
import mpmath as mp
import numpy as np
RO = importlib.import_module("readout_five_ways_what_is_left_and_is_it_at_rest_20261222"); RUN = importlib.import_module("run_6_one_pair_with_quaternion_units_none_and_triangle_disturbance_outside_0_2p14_2p10_4096_bit_20261222")
OUT = RUN.OUT; E2 = np.array([RUN.qmul(RUN.U[2], RUN.U[c]) for c in range(4)], float).T


def st(d, t):
    N, I, s, L, _, big = RO.load(d / "states" / f"state_tau_{t:06d}.tri2"); T = RO.arr(N, I, s, L) if len(I) else np.zeros((12,) * 3); n = np.linalg.norm(T); return (T / n if n else T).transpose(1, 0, 2)


def one(a):
    d, t, prev = a; M = st(d, t)
    if not M.any():
        return t, 1., 0., 0., 0., float("nan"), float("nan"), float("nan")
    b = np.stack([M[:4, 0:4, 4:8], M[:4, 4:8, 0:4]]); n = (b ** 2).sum(axis=(2, 3)); w = max([np.abs(b[q] @ b[q].T / n[q] - np.eye(4) / 4).max() for q in zip(*np.nonzero(n > 1e-2))] or [float("nan")]); pl = n.sum(axis=0) / max(n.sum(), 1e-300)
    A, B = M[0, 0:4, 4:8] @ M[2, 4:8, 0:4], M[2, 0:4, 4:8] @ M[0, 4:8, 0:4]; A = (A if np.linalg.norm(A) > np.linalg.norm(B) else B) @ E2.T; na = np.linalg.norm(A); c = np.trace(A) / (2 * na) if na > 1e-12 else float("nan")
    s2 = float("nan")
    if prev:
        P = st(d, t - 2); s2 = 2 * np.degrees(np.arcsin(min(1, min(np.linalg.norm(M - P), np.linalg.norm(M + P)) / 2)))
    return t, 1 - n.sum(), w, pl.min(), pl.max(), float(np.degrees(np.arccos(np.clip(c, -1, 1)))), s2, c


def main():
    rows, out = ["run\ttau\toutside\tshape\tplate_min\tplate_max\tOmega_deg\tstep2_deg"], []
    with mpx.Pool(7) as p:
        for nm in RUN.DIST:
            for m in ("none", "triangle"):
                d = OUT / f"{m}__{nm}"
                if not (d / "done.json").exists():
                    out.append(f"{d.name}: not finished"); continue
                ts = sorted(int(x.stem[-6:]) for x in (d / "states").glob("*.tri2")); S = set(ts); R = p.map(one, [(d, t, t - 2 in S) for t in ts], chunksize=8)
                rows += [d.name + "\t" + "\t".join(f"{x:.9g}" for x in r[:7]) for r in R]; D = {r[0]: r for r in R}; out.append(f"\n{d.name}: {len(ts)} saved steps to {ts[-1]}")
                for t in (0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 1500, ts[-1]):
                    if t in D:
                        r = D[t]; out.append(f"   {t:5d}: outside {r[1]:.2e}, shape {r[2]:.2e}, plates {r[3]:.4f}..{r[4]:.4f}, Omega {r[5]:.3f}, step2 {r[6]:.3g}")
                z = [r for r in R if r[0] > ts[-1] - 100]; out.append(f"   last 100 steps: outside at most {max(r[1] for r in z):.2e}, Omega {min(r[5] for r in z):.3f}..{max(r[5] for r in z):.3f}, step2 {np.nanmin([r[6] for r in z]):.3g}..{np.nanmax([r[6] for r in z]):.3g}")
                if m == "none" and nm == "none":
                    with mp.workprec(9000):
                        c, w = mp.mpf(3) / 5, 0.
                        for t in range(ts[-1] + 1):
                            if t in D:
                                w = max(w, abs(abs(float(c)) - abs(D[t][7])))
                            c = 4 * c ** 3 - 3 * c
                    out.append(f"   check: |cos Omega| against c -> 4c^3 - 3c at {len(ts)} saved steps, largest difference {w:.1e}")
    print("\n".join(out)); (OUT / "readout.tsv").write_text("\n".join(rows) + "\n"); (OUT / "readout_summary.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
