#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""山が戻るか崩れるかは何で決まるか。形の変化を大きさ s = |r| と向き u = r/s に分けて調べる。新しい走行はしない。2026-12-24
平均した 2 次の式 r' = Q(r, r) では:  (1/s)' = -g(u),  g(u) = u・Q(u, u)      u' = s [Q(u, u) - g(u) u]
  育つ速さ g は向きだけで決まる。向きが回る速さは大きさに比例する。時間を dσ = s dn で測ると、向きの動きは大きさによらない。ln s の増え = ∫ g dσ。
  育ち続ける向き（u' = 0, g > 0）: Q(u, u) = g u。ここに乗れば、1/s は一定の速さで減り、有限の歩数で 0 になる。
1 走行から読む: r_n を前後 W 歩で平均し（1 歩ごとの位相による揺れをならす）、-(1/s)' と g(u) を比べる。
2 山と谷: 平均した s の極大・極小。谷から山までの、ln s の増え、かかった σ、g の最大、種類ごとの割合。
3 育ち続ける向き: 山ごとに g が最大の歩の u から出発し、|u| = 1 と Q(u, u) = g u をニュートン法（最小二乗。同じ粒の付け替えで移り合う向きが続いているので、解は孤立しない）で解く。そこからの離れ方、向きの動きの倍率（固有値）を書く。
入力: slow/prepared.npz（exact_13）      出力: slow/peaks.txt, slow/direction_<乱れ>.tsv
"""
import pathlib
import numpy as np
H = pathlib.Path(__file__).resolve().parent; SLOW = H / "runs/exact_one_pair_20261224/slow"; RUNS = ["2p12", "2p11", "2p10"]; W = 25; TXT = []; Z = np.load(SLOW / "prepared.npz"); Q, U, LAB = Z["Q"], Z["U"], Z["lab"]


def say(s): TXT.append(s); print(s, flush=True)


q2 = lambda a, b: np.einsum("abm,a,b->m", Q, a, b, optimize=True); g = lambda u: float(u @ q2(u, u))


def smooth(r):
    c = np.cumsum(np.vstack([np.zeros(r.shape[1]), r]), 0); n = len(r); a = np.maximum(np.arange(n) - W, 0); b = np.minimum(np.arange(n) + W + 1, n); return (c[b] - c[a]) / (b - a)[:, None]


def ray(u):
    """Q(u,u) = g u の解へ（u から）"""
    u = u / np.linalg.norm(u)
    for it in range(200):
        k = g(u); f = q2(u, u) - k * u; A = 2 * np.einsum("abm,a->mb", Q, u) - k * np.eye(len(u)); M = np.block([[A, -u[:, None]], [u[None], np.zeros((1, 1))]]); d = np.linalg.lstsq(M, -np.r_[f, 0], rcond=1e-9)[0][:-1]; h = min(1, .3 / np.linalg.norm(d)) if np.linalg.norm(d) > 0 else 1; u = u + h * d; u /= np.linalg.norm(u)
        if np.linalg.norm(q2(u, u) - g(u) * u) < 1e-13: break
    k = g(u); J = 2 * np.einsum("abm,a->mb", Q, u); P = np.eye(len(u)) - np.outer(u, u); w = np.linalg.eigvals(P @ (J - k * np.eye(len(u))) @ P); return u, k, np.linalg.norm(q2(u, u) - k * u), w[np.argsort(-w.real)]


def main():
    say(f"means of {2 * W + 1} steps")
    for nm in RUNS:
        r = Z[nm]; m = smooth(r); s = np.linalg.norm(m, axis=1); u = m / s[:, None]; G = np.einsum("na,nb,nm,abm->n", u, u, u, Q, optimize=True); inv = 1 / s; h = 25; run = np.full(len(s), np.nan); run[h:-h] = -(inv[2 * h:] - inv[:-2 * h]) / (2 * h); p4 = (u[:, LAB[:, 0] == 1] ** 2).sum(1); neg = (u[:, LAB[:, 2] == -1] ** 2).sum(1); sig = np.r_[0, np.cumsum(s)[:-1]]
        (SLOW / f"direction_{nm}.tsv").write_text("tau\tsize_mean_of_51\tgrowth_from_the_direction\tgrowth_in_the_run\tshare_on_plate_4\tshare_factor_minus_1\tsigma\n" + "\n".join(f"{n}\t{s[n]:.8g}\t{G[n]:.8g}\t{run[n]:.8g}\t{p4[n]:.6g}\t{neg[n]:.6g}\t{sig[n]:.8g}" for n in range(len(s))) + "\n")
        k = np.isfinite(run) & (np.arange(len(s)) > 60) & (np.arange(len(s)) < len(s) - 60); say(f"{nm}: growth in the run against growth from the direction alone: correlation {np.corrcoef(run[k], G[k])[0, 1]:.5f}, rms difference {np.sqrt(np.mean((run[k] - G[k]) ** 2)):.4f}, rms growth {np.sqrt(np.mean(run[k] ** 2)):.4f}")
        ext = [n for n in range(1, len(s) - 1) if n > W and ((s[n] > s[n - 1]) and (s[n] >= s[n + 1]) or (s[n] < s[n - 1]) and (s[n] <= s[n + 1]))]; pts = [0] + ext + [len(s) - 1 - W]
        for a, b in zip(pts, pts[1:]):
            if s[b] <= s[a] * 1.15: continue
            n = a + int(np.argmax(G[a:b + 1])); v, kk, res, w = ray(u[n]); say(f"  rise {a} -> {b}: size {s[a]:.4g} -> {s[b]:.4g} (ln {np.log(s[b] / s[a]):.2f}, sigma {sig[b] - sig[a]:.2f}); largest g {G[n]:.3f} at {n}; plate 4 share {p4[n]:.3f}, factor -1 share {neg[n]:.3f} | ray: g {kk:.4f}, residual {res:.0e}, distance {np.linalg.norm(v - u[n]):.3f}, plate 4 share {(v[LAB[:, 0] == 1] ** 2).sum():.3f}; rates {np.round(w[:4], 3)}; growing {(w.real > 1e-6).sum()}, zero {(abs(w.real) <= 1e-6).sum()}")
    (SLOW / "peaks.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__": main()
