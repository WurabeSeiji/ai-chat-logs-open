#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""平均した 2 次の式 r' = Q(r, r) は、行列の 2 乗の式 X' = X^2 と同じ構造か。作用 M(r) = 2 Q(r, .) の固有値を調べる。新しい走行はしない。2026-12-24
X' = X^2 なら X(t) = (X(0)^-1 - t)^-1 で、X の固有値 λ は 1/λ(t) = 1/λ(0) - t と動く。M の固有値は λ の和や差から成るはず。
1 走行の歩いくつかの r で、M(r) の固有値と重なりを書く。  2 そこから取った λ で、全部の固有値が λ の和・差で書けるかを見る。
出力: slow/spectrum.txt
"""
import importlib
import numpy as np
E14 = importlib.import_module("exact_14_peaks_that_come_back_and_the_last_one_direction_and_growth_20261224"); Q, Z = E14.Q, E14.Z; T = []


def say(s): T.append(s); print(s)


def groups(v, tol):
    out = []
    for z in sorted(v, key=lambda z: (-round(z.real, 7), z.imag)):
        for o in out:
            if abs(o[0] - z) < tol: o[1] += 1; break
        else: out.append([z, 1])
    return out


M = lambda r: 2 * np.einsum("abm,a->mb", Q, r)
if __name__ == "__main__":
    say(f"trace of M(r) as a linear form of r: {abs(np.einsum('abb->a', Q)).max():.1e}")
    for nm, n in (("2p10", 0), ("2p10", 5560), ("2p11", 3440)):
        r = Z[nm][n]; s = np.linalg.norm(r); e = np.linalg.eigvals(M(r / s)); g = groups(e, 1e-5); say(f"{nm} step {n}: {len(g)} different eigenvalues of M(r)/|r|: " + "  ".join(f"{z.real:.4f}{z.imag:+.4f}i x{c}" for z, c in g if z.imag > -1e-6))
    # 2 平均した式を解き（8 次のルンゲ・クッタ、許す誤差 1e-13）、固有値の逆数の動きを見る
    from scipy.integrate import solve_ivp
    r0 = Z["2p10"][0]; ts = np.linspace(0, 400, 201); y = solve_ivp(lambda t, r: E14.q2(r, r), (0, 400), r0, method="DOP853", rtol=1e-13, atol=1e-17, t_eval=ts).y.T; ev = None; tr = []
    for r in y:
        e = np.linalg.eigvals(M(r)); e = e[(abs(e) > 1e-7) & (e.imag > 0)]; assert len(e) == 19, len(e)
        if ev is not None: k = [int(np.argmin(abs(e - (2 * ev - old if len(tr) > 1 else ev)[a]))) for a in range(19)]; old = ev; e = e[k]; dup = len(set(k)) < 19
        else: old = e; dup = False
        assert not dup; ev = e; tr.append(e)
    tr = np.array(tr); say("2 the averaged equation solved from the start of 2p10 for 400 steps: 1/mu of the 19 eigenvalues of M(r), motion per step (first half, second half); a straight line means both are equal")
    for a in np.argsort(-tr[0].real): z = 1 / tr[:, a]; h = len(ts) // 2; v1, v2 = (z[h] - z[0]) / (ts[h] - ts[0]), (z[-1] - z[h]) / (ts[-1] - ts[h]); say(f"  mu(0)/|r| {tr[0, a] / np.linalg.norm(r0):.4f}: {v1:.6f}, {v2:.6f}; mu(end)/|r(0)| {tr[-1, a] / np.linalg.norm(r0):.4f}")
    (E14.SLOW / "spectrum.txt").write_text("\n".join(T) + "\n")
