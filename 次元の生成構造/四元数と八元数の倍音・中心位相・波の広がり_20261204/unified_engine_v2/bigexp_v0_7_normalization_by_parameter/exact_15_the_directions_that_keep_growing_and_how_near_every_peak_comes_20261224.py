#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""育ち続ける向き（Q(u, u) = g u, g > 0）の形を調べる。新しい走行はしない。2026-12-24
1 粒を動かさない付け替え（P(φ) をどの位相でも変えない生成子: exact_lib の 4 組と、席 8..11 の基底 16）が r に働く行列 T_k。位相によらないことと、T_k Q(r, r) = 2 Q(T_k r, r) を確かめる。向きどうしの近さは、この付け替えで移り合うものを同じとみなして測る。
2 走行 2p10 の最後の歩から求めた向き u* の形: 席の種類ごとの割合、向きの動きの倍率、2 つの向き u*, d の積（z = a + i b が z' = g z^2 に従うか）。
入力: slow/prepared.npz（exact_13）      出力: slow/growing_directions.txt, slow/growing_directions.npz
"""
import importlib, pathlib
import numpy as np
E13 = importlib.import_module("exact_13_real_coordinates_and_averaged_second_order_coefficients_20261224"); E14 = importlib.import_module("exact_14_peaks_that_come_back_and_the_last_one_direction_and_growth_20261224"); X, L = E13.X, E13.L; NP, N, D = X.NP, X.N, X.D; Q, U, LAB, Z = E14.Q, E14.U, E14.LAB, E14.Z; Ui = np.linalg.pinv(np.vstack([U.real, U.imag])); TXT = []; q2, g = E14.q2, E14.g
read = lambda f, x: Ui @ np.concatenate([(E13.F(f) @ x).real, (E13.F(f) @ x).imag]); vec = lambda f: (E13.E(f) @ U).real


def say(s): TXT.append(s); print(s, flush=True)


def symmetries():
    gens = []
    for v in X.null_of_generators(X.generators()):
        A, B = np.zeros((N, N)), np.zeros((NP, NP))
        for n, c in v.items():
            if n < len(X.PAR): A[X.PAR[n]] = c
            elif n < len(X.PAR) + len(X.IU): i, j = X.IU[n - len(X.PAR)]; B[i, j], B[j, i] = c, -c
            else: raise AssertionError("phase or size in a combination that never moves the pair")
        gens.append((A, B))
    for a in range(8, 12):
        for b in range(8, 12): A = np.zeros((N, N)); A[a, b] = 1; gens.append((A, np.zeros((NP, NP))))
    T = []; w1 = w2 = 0.
    for A, B in gens:
        t = []
        for f in (.3, 1.1): x = vec(f).T.reshape(-1, NP, N, N); y = A @ x - x @ A + np.einsum("ij,ajkl->aikl", B, x); t.append(np.array([read(f, v.ravel()) for v in y]).T)
        w1 = max(w1, abs(t[0] - t[1]).max()); T.append(t[0])
    T = np.array(T); u_, s_, v_ = np.linalg.svd(T.reshape(len(T), -1), full_matrices=False); k = s_ > 1e-9 * s_[0]; T = v_[k].reshape(-1, 104, 104)
    return T, w1


def main():
    T, w1 = symmetries(); r = np.cos(np.sqrt(3) * np.arange(1, 105)); r /= np.linalg.norm(r); w = [np.abs(t @ q2(r, r) - 2 * q2(t @ r, r)).max() for t in T]; say(f"1 changes of basis that never move the pair: {len(T)} act on the changes of form; the same matrix at two phases: {w1:.1e}; T Q(r,r) = 2 Q(T r, r): largest error of each {np.round(w, 12)}")
    m = E14.smooth(Z["2p10"]); n = len(m) - 1 - E14.W; u, k, res, rate = E14.ray(m[n]); say(f"2 from step {n} of 2p10: g {k:.10f}, residual {res:.1e}; rates {np.round(np.sort(rate.real)[::-1][:12], 5)} ... {np.round(np.sort(rate.real)[:4], 4)}; orbit of the changes of basis has dimension {np.linalg.matrix_rank(T @ u, tol=1e-8)}")
    P = np.eye(104) - np.outer(u, u); J = P @ (2 * np.einsum("abm,a->mb", Q, u) - k * np.eye(104)) @ P; ev, V = np.linalg.eig(J); d = V[:, np.argmax(ev.real)].real; d /= np.linalg.norm(d); say(f"  the one growing rate / g = {ev.real.max() / k:.10f}")
    names = ["0-3,0-3", "0-3,4-7", "4-7,0-3", "4-7,4-7", "8-11,8-11"]; blk = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 2)]
    def shape(v, t):
        for f in (.3, 1.1): x = E13.off_gauge(f, vec(f) @ v).reshape(NP, 3, 4, 3, 4); say(f"  {t} at phase {f}: share by blocks of seats " + ", ".join(f"{nm} {(x[:, a, :, b] ** 2).sum() / (x ** 2).sum():.3f}" for nm, (a, b) in zip(names, blk)) + "; by plates " + " ".join(f"{(x[j] ** 2).sum() / (x ** 2).sum():.3f}" for j in range(NP)))
    shape(u, "u*")
    shape(d, "d"); y = q2(d, d); say(f"  products: 2 Q(u*, d) - 2 g d: {np.linalg.norm(2 * q2(u, d) - 2 * k * d):.1e}; Q(d, d) + g u*: {np.linalg.norm(y + k * u):.1e}; Q(d, d) along u* and d: {y @ u:.8f}, {y @ d:.8f}. If both are zero, z = a + i b with r = a u* + b d obeys z' = g z^2 exactly")
    lm = np.sort(np.linalg.eigvals(2 * np.einsum("abm,a->mb", Q, u) / k).real); v, c = np.unique(np.round(lm, 6), return_counts=True); say("  2 Q(u*, .) / g: eigenvalues " + ", ".join(f"{p:g} ({q} times)" for p, q in zip(v, c))); say(f"  turns of the changes of basis: |T_k d| {np.round(np.linalg.norm(T @ d, axis=1), 6)}, |T_k u*| {np.round(np.linalg.norm(T @ u, axis=1), 6)}")
    np.savez_compressed(E14.SLOW / "growing_directions.npz", T=T, u=u, d=d, g=k); (E14.SLOW / "growing_directions.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__": main()
