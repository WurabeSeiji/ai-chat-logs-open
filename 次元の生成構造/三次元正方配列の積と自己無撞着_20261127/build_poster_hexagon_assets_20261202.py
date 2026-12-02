#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文（引き込みが要求する対称性）の A0 ポスター用の図と QR コード（乱数なし）。
数値はすべて results/ の出力ファイルから読む（手で写さない）。

生成ファイル（results/）：
  - fig_poster_hexagon_seed_valley_{ja,en}.png      … 5 つの鞍のシードの谷（滞在ステップ数と log10(1/eps)）
  - fig_poster_hexagon_copy_symmetry_{ja,en}.png    … 複製の対称性ごとに残る乗数 33/16 の向きの本数（実験 10b(e)）
  - fig_poster_hexagon_kappa_windows_{ja,en}.png    … フィボナッチの谷の kappa の窓（実験 7(e)）
  - qr_zenodo_24734461.png
使い方: python3 build_poster_hexagon_assets_20261202.py
"""
from pathlib import Path
import math
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qrcode

plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["mathtext.fontset"] = "dejavusans"

RES = Path(__file__).resolve().parent / "results"
INK, INK2, GRID = "#102A43", "#486581", "#D9E2EC"
C = ["#1d6fd1", "#0F766E", "#c95314", "#6a4ce2", "#b8336a"]


def L(lang, en, ja):
    return ja if lang == "ja" else en


def read(name):
    return (RES / name).read_text(encoding="utf-8")


def seed_data():
    e8 = read("hexagon_exp8_seed_depth_saddles_v0.txt")
    e9 = read("hexagon_exp9_54d_saddle_depth_v0.txt")
    phi = [(float(a), int(b)) for a, b in re.findall(r"eps = (1e-\d+)\s*: leaves the 0\.1-ball around phi at n = (\d+)", e8)]
    su3 = [(float(a), int(b)) for a, b in re.findall(r"theta = (1e-\d+)\s*deg: lambda leaves -1/16 by 0\.01 at n = (\d+)", e8)]
    blk = e8[e8.index("(a) O8 + zero-cell seed"):]
    o8 = [(float(a), int(b)) for a, b in re.findall(r"eps = (1e-\d+)\s*: n_d = (\d+)", blk)][:8]
    u1 = [(float(a), int(b)) for a, b in re.findall(r"kappa = 1\.0: delta = (1e-\d+)\s*: n_d = (\d+)", e9)]
    u3 = [(float(a), int(b)) for a, b in re.findall(r"kappa = 0\.3: delta = (1e-\d+)\s*: n_d = (\d+)", e9)]
    assert len(phi) == 9 and len(su3) == 7 and len(o8) == 8 and len(u1) == 7 and len(u3) == 7
    return [
        ("phi (G2 3-form), 60 digits", "φ（G₂ 3 形式）、60 桁", phi, 2.0),
        ("su(3) crystal, 40 digits", "su(3) の結晶、40 桁", su3, 2.0),
        ("octonion table O8, 60 digits", "八元数の積表 O₈、60 桁", o8, 5 / 3),
        ("54-dim U*, pure map, double", "54 次元 U*、純粋な写像、倍精度", u1, 2.625),
        ("54-dim U*, kappa = 0.3, double", "54 次元 U*、κ = 0.3、倍精度", u3, 1.0 - 0.3 + 0.3 * 2.179655047),
    ]


def fig_seed(lang):
    fig, ax = plt.subplots(figsize=(11, 3.5 if lang == "en" else 4.6), dpi=160)
    for i, (en, ja, pts, rho) in enumerate(seed_data()):
        x = [math.log10(1 / e) for e, _ in pts]
        y = [n for _, n in pts]
        ax.plot(x, y, "o", ms=6.5, color=C[i], label=L(lang, en, ja), zorder=3)
        # 予想：傾き 1/log10(rho)、切片は最小二乗
        s = 1 / math.log10(rho)
        b = sum(yy - s * xx for xx, yy in zip(x, y)) / len(x)
        xs = [min(x), max(x)]
        ax.plot(xs, [b + s * t for t in xs], "-", lw=1.4, color=C[i], alpha=0.55, zorder=2)
    ax.set_xlim(0, 41)
    ax.set_ylim(0, 185)
    ax.set_xlabel(L(lang, "log10(1/seed)   (seed: epsilon, theta in degrees, or delta)",
                    "log10(1/シード)　（シード：ε、度で測った θ、または δ）"), fontsize=12, color=INK)
    ax.set_ylabel(L(lang, "steps n near the structure", "対称な構造の近くにとどまるステップ数 n"), fontsize=12, color=INK)
    ax.set_title(L(lang, "The seed valleys have no bottom in the tested ranges (lines: predicted slope 1/log10 rho)",
                   "シードの谷は試した範囲で底がない（直線：予想した傾き 1/log₁₀ρ）"), fontsize=13, color=INK, loc="left")
    ax.grid(color=GRID, lw=0.8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(fontsize=10.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(RES / f"fig_poster_hexagon_seed_valley_{lang}.png")
    plt.close(fig)


def copy_data():
    t = read("hexagon_exp10b_copy_group_u3_v0.txt")
    rows = []
    for line in t.splitlines():
        m = re.match(r"\s+su\(5\)(?: x (.+?)| only)\s+invariant dim\s+(\d+); tangent multipliers \[(.*)\]", line)
        if m:
            name = (m.group(1) or "none").strip()
            mus = [float(v) for v in m.group(3).split(",")]
            n33 = sum(1 for v in mus if abs(v - 2.0625) < 1e-4)
            rows.append((name, int(m.group(2)), n33))
    assert len(rows) == 11, rows
    return rows


LABELS = {
    "none": ("su(5) only", "su(5) のみ"),
    "U(1) (overall phase of the copies)": ("overall phase U(1)", "全体の位相 U(1)"),
    "S3 (permutations)": ("S3 (permutations)", "S₃（置換）"),
    "Z3 (cyclic permutations)": ("Z3 (cyclic)", "Z₃（巡回置換）"),
    "Z2xZ2 (sign flips of two copies)": ("Z2 x Z2", "Z₂×Z₂"),
    "Z2^3 (sign flip of each copy)": ("Z2^3", "Z₂³"),
    "A4 = (Z2xZ2) x| Z3 (order 12)": ("A4 (tetrahedral, order 12)", "A₄（正四面体群、位数 12）"),
    "S4 = Z2^3 x| S3 / signed permutations (order 48)": ("signed permutations (48)", "符号つき置換（位数 48）"),
    "SO(3) (real rotations of the copies)": ("SO(3)", "SO(3)"),
    "SU(3)": ("SU(3)", "SU(3)"),
    "U(3)": ("U(3)", "U(3)"),
}
ORDER = ["none", "U(1) (overall phase of the copies)", "S3 (permutations)", "Z3 (cyclic permutations)",
         "Z2xZ2 (sign flips of two copies)", "Z2^3 (sign flip of each copy)", "A4 = (Z2xZ2) x| Z3 (order 12)",
         "S4 = Z2^3 x| S3 / signed permutations (order 48)", "SO(3) (real rotations of the copies)", "SU(3)", "U(3)"]


def fig_copy(lang):
    rows = {r[0]: r for r in copy_data()}
    fig, ax = plt.subplots(figsize=(11, 4.3 if lang == "en" else 4.9), dpi=160)
    ys = list(range(len(ORDER)))[::-1]
    for y, key in zip(ys, ORDER):
        _, dim, n33 = rows[key]
        irr = n33 == 0
        col = "#0F766E" if irr else "#c95314"
        ax.barh(y, n33 if n33 else 0.12, color=col, height=0.62)
        txt = L(lang, f"{n33}  (locally attracting for 0<kappa<16/29)" if irr else f"{n33} unstable",
                f"{n33}　（0<κ<16/29 で局所的に引き込む）" if irr else f"{n33} 本が不安定のまま")
        ax.text((n33 if n33 else 0.12) + 0.15, y, txt, va="center", fontsize=11, color=INK)
        ax.text(-0.15, y, L(lang, *LABELS[key]), va="center", ha="right", fontsize=11.5, color=INK)
    ax.set_xlim(0, 13.5)
    ax.set_ylim(-0.7, len(ORDER) - 0.3)
    ax.set_yticks([])
    ax.set_xlabel(L(lang, "directions with multiplier 33/16 > 1 left inside the invariant subspace",
                    "不変部分空間の中に残る、乗数 33/16 > 1 の向きの本数"), fontsize=12, color=INK)
    ax.set_title(L(lang, "Copy symmetry required with su(5):\nonly irreducible actions on the three copies remove all eight",
                   "su(5) とともに 3 つの複製に要求する対称性：\n既約に作用するときだけ 8 本すべてが消える"),
                 fontsize=13, color=INK, loc="left", x=-0.42)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=0.8)
    fig.subplots_adjust(left=0.30, right=0.98, top=0.86, bottom=0.12)
    fig.savefig(RES / f"fig_poster_hexagon_copy_symmetry_{lang}.png")
    plt.close(fig)


def kappa_data():
    t = read("hexagon_exp7_two_block_ratio_map_exact_v0.txt")
    rows = [(int(m), int(N), int(k), float(v)) for m, N, k, v in
            re.findall(r"m =\s*(\d+): \(N,k\) = \((\d+),(\d+)\).*?kappa-window kappa < \S+ = ([0-9.]+)", t)]
    lim = float(re.search(r"kappa-window -> .*? = ([0-9.]+)", t).group(1))
    assert len(rows) == 10
    return rows, lim


def fig_kappa(lang):
    rows, lim = kappa_data()
    fig, ax = plt.subplots(figsize=(11, 8.6 if lang == "en" else 5.4), dpi=160)
    ax.axhline(lim, color=INK2, lw=1.2, ls="--")
    ax.text(10.3, lim - 0.006, L(lang, "(3√5 − 1)/11 = %.6f" % lim, "(3√5 − 1)/11 = %.6f" % lim),
            ha="right", va="top", fontsize=11, color=INK2)
    xs = [r[0] for r in rows]
    ys = [r[3] for r in rows]
    ax.plot(xs, ys, "-o", color="#1d6fd1", ms=7)
    for m, N, k, v in rows[:5]:
        ax.text(m + 0.12, v + 0.006, f"({N},{k})", fontsize=10.5, color=INK)
    ax.set_xticks(xs)
    ax.set_ylim(0.50, 0.78)
    ax.set_xlabel(L(lang, "Fibonacci valley m:  (N, k) = (F(2m+1), F(2m))", "フィボナッチの谷 m：(N, k) = (F₂ₘ₊₁, F₂ₘ)"), fontsize=12, color=INK)
    ax.set_ylabel(L(lang, "valley open for kappa below", "谷が開く κ の上限"), fontsize=12, color=INK)
    ax.set_title(L(lang, "The damping kappa opens the infinitely many m/n valleys one by one (exact)",
                   "減衰 κ が無数の m/n 型の谷を一つずつ開く（厳密）"), fontsize=13, color=INK, loc="left")
    ax.grid(color=GRID, lw=0.8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(RES / f"fig_poster_hexagon_kappa_windows_{lang}.png")
    plt.close(fig)


def make_qr(url, filename):
    qr = qrcode.QRCode(version=None, error_correction=qrcode.constants.ERROR_CORRECT_M, box_size=10, border=2)
    qr.add_data(url)
    qr.make(fit=True)
    qr.make_image(fill_color="#12263A", back_color="white").save(RES / filename)


def main():
    for lang in ("ja", "en"):
        fig_seed(lang)
        fig_copy(lang)
        fig_kappa(lang)
    make_qr("https://doi.org/10.5281/zenodo.24734461", "qr_zenodo_24734461.png")
    print("ok")


if __name__ == "__main__":
    main()
