#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：種なしのギチギチ 8×8×8 は 1 つの局在であること、配列全体を 1 周期とする波は種なしでは 0 で、マス 1 つを 17/16 倍にすると全部の波数が現れること。2026-12-20

状態: T[i,j,k] = 配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1) の (i mod 2, j mod 2, k mod 2) のマス（2×2×2 を 64 個詰めた 8×8×8）。
左: 512 マスの向きつきの対（自分自身との対も含む 262144 通り）を a + i b（奇数の位相）と (a+b) + i(b−a)（偶数の位相）で読み、
    位相 45°×k（k = 0〜7）ごとの対の数 w_k を重みにした線形和 S(x) = Σ_k w_k cos(k x)。x は描くための変数（系の中の量ではない）。印は 8 格子点 x = 45°×j。
中・右: 3 本の添字それぞれを長さ 8 の 1 周期として離散フーリエ変換した係数 F(ki, kj, kk) について、
    添字 d の波数 k ごとに、ほかの 2 本の波数について |F|² を足した量 P_d(k)。中 = 種なし、右 = マス (0,0,0) だけを 17/16 倍にした状態（走行はしない）。
    フーリエ変換と 2 乗和は読出しの中だけで使う。割り算（正規化）はしない。P < 1e-12 は 0 として下の帯に白抜きで描く。
乱数は使わない。値は全部このプログラムが作る。
出力: results/<このファイル名>.png / .svg（横長）、_portrait_for_phone.png / .svg（縦長）、.txt（値・実行記録）
使い方: python3 このファイル
"""
import hashlib, math, pathlib, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
N = 8
COL = {"i": "#0072B2", "j": "#D55E00", "k": "#009E73"}
INK, INK2, EDGE = "#191919", "#666666", "#c8c8c8"
ZERO_Y = 1e-4


def packed():
    A = np.array(ARRAY1).reshape(2, 2, 2)
    return np.array([[[A[i % 2, j % 2, k % 2] for k in range(N)] for j in range(N)] for i in range(N)], dtype=float)


def pair_weights(T):
    v = T.ravel(); plus, minus = int((v > 0).sum()), int((v < 0).sum())
    w = {1: plus * plus, 3: minus * plus, 5: minus * minus, 7: plus * minus}
    w.update({m - 1: c for m, c in list(w.items())})
    return dict(sorted(w.items()))


def power(T):
    F2 = np.abs(np.fft.fftn(T)) ** 2
    return {"i": F2.sum(axis=(1, 2)), "j": F2.sum(axis=(0, 2)), "k": F2.sum(axis=(0, 1))}, int((F2 > 1e-12).sum())


def left(ax, w, fs):
    xs = [i * 0.25 - 180 for i in range(1441)]
    S = lambda x: sum(c * math.cos(math.radians(k * x)) for k, c in w.items())
    ax.plot(xs, [S(x) for x in xs], color=INK, lw=2.2, zorder=2)
    for j in range(-4, 5):
        ax.plot([45 * j], [S(45 * j)], "o", ms=8, color=INK, mec="white", mew=1.8, zorder=3)
    ax.axhline(0, color=EDGE, lw=0.8, zorder=0)
    ax.annotate(f"{S(0):,.0f}", (0, S(0)), xytext=(14, -4), textcoords="offset points", fontsize=fs - 1, color=INK)
    ax.set_xlim(-180, 180); ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_xlabel("drawing variable x (degrees); dots: the 8 lattice points 45°×j", fontsize=fs - 2, color=INK2)
    ax.set_ylabel("sum of cos waves (unit: number of ordered pairs)", fontsize=fs - 2, color=INK2)
    ax.set_title("all 262,144 pairs of the 512 cells:\n8 harmonics (0 to 7), equal weight 65,536\n→ one peak, 0 at the other 7 lattice points", fontsize=fs, color=INK, loc="left")


def spectrum(ax, P, nz, title, fs, ylabel):
    for d, off in (("i", -0.2), ("j", 0.0), ("k", 0.2)):
        for k in range(N):
            v = P[d][k]
            if v > 1e-12:
                ax.plot([k + off, k + off], [ZERO_Y * 3, v], color=COL[d], lw=2.0, zorder=2)
                ax.plot([k + off], [v], "o", ms=8, color=COL[d], mec="white", mew=1.5, zorder=3)
            else:
                ax.plot([k + off], [ZERO_Y], "o", ms=7, mfc="white", mec=COL[d], mew=1.5, zorder=3)
    ax.axhspan(ZERO_Y / 3, ZERO_Y * 3, color="#f2f2f2", zorder=0)
    ax.text(7.45, ZERO_Y, "0", fontsize=fs - 1, color=INK2, va="center", ha="left")
    ax.set_yscale("log"); ax.set_ylim(ZERO_Y / 3, 3e6); ax.set_xlim(-0.6, 7.6); ax.set_xticks(range(N))
    ax.set_xlabel("wavenumber along one index\n(1 = one wave over the whole array, 4 = one wave per 2×2×2 block)", fontsize=fs - 2, color=INK2)
    if ylabel: ax.set_ylabel("sum of |Fourier coefficient|² over the other two indices", fontsize=fs - 2, color=INK2)
    ax.set_title(title + f"\nnonzero components: {nz} of 512", fontsize=fs, color=INK, loc="left")
    for d, x in (("i", 0.52), ("j", 0.68), ("k", 0.84)):
        ax.plot([x], [0.94], "o", ms=8, color=COL[d], mec="white", mew=1.5, transform=ax.transAxes, clip_on=False)
        ax.text(x + 0.02, 0.94, "index " + d, transform=ax.transAxes, fontsize=fs - 1.5, color=INK, va="center")


def style(ax, fs):
    ax.tick_params(labelsize=fs - 2, colors=INK2, length=3)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(EDGE)


def draw(w, P0, nz0, P1, nz1, portrait, suffix):
    fs = 11.5
    fig, axes = plt.subplots(*((3, 1) if portrait else (1, 3)), figsize=(7.8, 17.5) if portrait else (19.5, 6.8), dpi=200)
    left(axes[0], w, fs)
    spectrum(axes[1], P0, nz0, "no seed: only wavenumbers 0 and 4;\nthe wave with the whole array as its period is absent", fs, True)
    spectrum(axes[2], P1, nz1, "cell (0,0,0) times 17/16 (no run):\nevery wavenumber 0 to 7 appears", fs, portrait)
    for ax in axes: style(ax, fs)
    fig.suptitle("Packed 8×8×8 (64 copies of the period-2 2×2×2 array): one localization, and the long waves that the seed switches on",
                 fontsize=fs + 1.5, color=INK, x=0.06 if portrait else 0.03, ha="left", y=0.995 if portrait else 0.985, wrap=True)
    fig.subplots_adjust(left=0.14 if portrait else 0.055, right=0.95 if portrait else 0.985, top=0.925 if portrait else 0.78, bottom=0.06 if portrait else 0.14, hspace=0.55, wspace=0.24)
    fig.savefig(str(OUT) + suffix + ".png"); fig.savefig(str(OUT) + suffix + ".svg")
    plt.close(fig)


def main():
    t0 = time.time()
    T0 = packed(); T1 = T0.copy(); T1[0, 0, 0] *= 17 / 16
    w = pair_weights(T0); (P0, nz0), (P1, nz1) = power(T0), power(T1)
    txt = ["weights of the 8 harmonics from all ordered pairs (each cell with itself included): " + str(w), "",
           "P_d(k) = sum over the other two wavenumbers of |F|^2, k = 0..7"]
    for label, P, nz in (("no seed", P0, nz0), ("cell (0,0,0) times 17/16", P1, nz1)):
        txt.append(f"   {label}: nonzero components {nz} of 512")
        txt += [f"      index {d}: " + "  ".join(f"{v:.6g}" if v > 1e-12 else "0" for v in P[d]) for d in "ijk"]
    draw(w, P0, nz0, P1, nz1, False, ""); draw(w, P0, nz0, P1, nz1, True, "_portrait_for_phone")
    txt += ["", "program: " + pathlib.Path(__file__).name, "sha256 of the program: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
            "run: " + time.strftime("%Y-%m-%d %H:%M:%S") + f"   {time.time() - t0:.1f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt[:10]))


if __name__ == "__main__":
    main()
