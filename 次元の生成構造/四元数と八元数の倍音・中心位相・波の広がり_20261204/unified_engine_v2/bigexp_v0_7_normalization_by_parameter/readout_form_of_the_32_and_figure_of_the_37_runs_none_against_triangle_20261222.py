#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出しと作図：発見前の過去の走行 37 本、正規化なし（過去の記録）と三角形ごと。2026-12-22
1. N = 64 で 32,32,32 になった走行の中身。i = 8 i1 + i2 と書く。i^j^k の 0 でない値 x が 8 未満なら、x のある側（i2）が 2 個ずつまとまっている。x が 8 の倍数なら i1 側。
   符号 = a_i b_j c_k × 残った側の八元数の表の符号（0 歩目の状態から読む）と書けるかを、GF(2) の連立方程式で厳密に解く。大きさ = 3 本のベクトルの積かも見る。
2. 図：最後の状態の、特異値の数（i, j, k の最大）と、最大から 64 ビット以内のマスの数。塗りつぶし = 形が止まっている（周期 2 を含む）、白抜き = まだ変わっている。
   止まっている、の決め方：三角形ごとは最後の状態と 2 歩前の角が 1e-6 度未満。正規化なしは最後の数歩の保存が無いので、半分以下の歩の同じ偶奇の状態との角が 1e-6 度未満（大きさは除く）。
readout_none_against_triangle.tsv を読む。出力: runs/past_37_runs_triangle_20261222/readout_form_of_the_32.txt、figures/figure_37_past_runs_none_against_triangle_20261222.png（英語 _en）
"""
import csv, importlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R = importlib.import_module("readout_37_past_runs_none_against_triangle_what_form_is_left_20261222"); OUT = R.RUN.OUT; F = R.RUN.HERE / "figures"
Q = list(csv.DictReader(open(OUT / "readout_none_against_triangle.tsv", encoding="utf-8"), delimiter="\t"))


def solvable(I, bits, N):
    piv = {}; top = 3 * N
    for (i, j, k), b in zip(I.tolist(), bits):
        v = (1 << i) | (1 << (N + j)) | (1 << (2 * N + k)) | (int(b) << top); m = (1 << top) - 1
        while v & m:
            h = (v & m).bit_length() - 1
            if h not in piv:
                piv[h] = v; break
            v ^= piv[h]
        else:
            if v:
                return False
    return True


def form32():
    out = []
    for r in Q:
        if r["triangle_parts"] != "32,32,32":
            continue
        d = OUT / r["run"]; T, I, L = R.st(d, int(r["triangle_tau"])); T0 = R.st(d, 0)[0]; x = sorted({int(i ^ j ^ k) for i, j, k in I}); A = np.zeros((len(I), 192))
        for c in range(3):
            A[np.arange(len(I)), 64 * c + I[:, c]] = 1
        c = np.linalg.lstsq(A, L, rcond=None)[0]; neg = np.array([T[tuple(v)] < 0 for v in I]); res = {}
        for nm, g in (("table of i1 (i = 8 i1 + i2)", lambda v: v // 8 * 8), ("table of i2", lambda v: v % 8), ("both tables", lambda v: v), ("no table (all plus)", None)):
            if nm == "both tables":
                b = np.array([T0[i, j, i ^ j] < 0 for i, j, k in I])
            else:
                b = np.array([T0[g(i), g(j), g(i) ^ g(j)] < 0 for i, j, k in I]) if g else np.zeros(len(I), bool)
            res[nm] = solvable(I, neg ^ b, 64)
        out.append(f"{r['run']}: xor values {x}; largest rest of log2|T| = a_i + b_j + c_k: {abs(A @ c - L).max():.1e}; signs = a_i b_j c_k times ... {res}")
    print("\n".join(out)); (OUT / "readout_form_of_the_32.txt").write_text("\n".join(out) + "\n", encoding="utf-8")


GR = [("八元数の表、種なし", "Octonion table, no seed", lambda n: n in ("n8_100000__I0_prec256", "n8_100000__I0_prec512", "n8_40000__tau0_table__no_seed")),
      ("八元数の表、1 マスだけに種", "Octonion table, seed in one cell", lambda n: n.startswith(("n8_100000__I1", "n8_same_form", "n8_g2_break__cell"))),
      ("八元数の表、多くのマスに薄い種", "Octonion table, thin seed in 448 or 512 cells", lambda n: n.startswith("n8_seed3")), ("八元数の表をわずかに変形", "Octonion table, slightly deformed", lambda n: n.startswith("n8_g2_break__gen")),
      ("N=64 表の積、種なし", "N=64 product of tables, no seed", lambda n: n.startswith("n64_no_seed")), ("N=64 表の積、1 マスだけに種・同じ形の種", "N=64 product, seed in one cell / same form", lambda n: n.startswith(("n64_same_form", "n64_one_seed"))),
      ("N=64 種の置き方 5 通り（300 歩だけ）", "N=64, five ways to place seeds (300 steps only)", lambda n: n.startswith("n64_symmetry")), ("N=64 別の初期値、2 万歩", "N=64, other initial states, 20,000 steps", lambda n: n.startswith("n64_20000"))]


def draw(en):
    plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; INK, SUB = "#191919", "#666666"; C = {"none": "#257de0", "triangle": "#f47230"}
    fig, ax = plt.subplots(1, 2, figsize=(13, 13.5), sharey=True); y, tick, lab, seen = 0, [], [], 0
    for ja, eng, f in GR:
        rows = [r for r in Q if f(r["run"])]; seen += len(rows); ax[0].text(0, y, (eng if en else ja) + (f" ({len(rows)})" if en else f"（{len(rows)} 本）"), transform=ax[0].get_yaxis_transform(), fontsize=11, fontweight="bold", color=INK, va="center"); y += 1
        for r in rows:
            g = lambda v: v != "-" and float(v) < 1e-6; still = {"none": g(r["none_half"]), "triangle": g(r["triangle_step2"])}
            for a, fn in ((ax[0], lambda m: max(map(int, r[m + "_parts"].split(",")))), (ax[1], lambda m: int(r[m + "_cells64"]))):
                p = {m: fn(m) for m in C}; a.plot(list(p.values()), [y - .16, y + .16], color="#cccccc", lw=1.2, zorder=1)
                for m, dy in (("none", -.16), ("triangle", .16)):
                    a.plot(p[m], y + dy, "o", ms=8, mfc=C[m] if still[m] else "white", mec=C[m], mew=1.8, zorder=3)
            tick.append(y); lab.append(r["run"].split("__", 1)[1].replace("natural_case2_", "").replace("explicit_seed_", "").replace("cell_124_", "cell ").replace("_prec", " p").replace("_p", " p") + f"  τ={int(r['none_tau']):,}"); y += 1
        y += .5
    assert seen == 37
    ax[0].set_ylim(y, -1); ax[0].set_yticks(tick); ax[0].set_yticklabels(lab, fontsize=8.5, color=SUB)
    for a, t in zip(ax, (("Rank of the last state", "Cells within 64 bits of the largest") if en else ("最後の状態の特異値の数（1 = 1 方向だけの形）", "最大から 64 ビット以内にあるマスの数"))):
        a.set_xscale("log", base=2); a.set_title(t, loc="left", fontsize=12, fontweight="bold", color=INK); a.grid(axis="x", color="#e8e8e8", lw=.7); a.set_axisbelow(True); a.xaxis.set_major_formatter(lambda v, _: f"{int(v):,}" if v >= 1 else ""); a.tick_params(axis="x", labelsize=9, colors=SUB); a.tick_params(axis="y", length=0)
        for k, v in a.spines.items():
            v.set_visible(k == "bottom"); v.set_color("#bbbbbb")
    h = [plt.Line2D([], [], marker="o", ls="", ms=8, mfc=c, mec=k, mew=1.8) for c, k in ((C["none"], C["none"]), (C["triangle"], C["triangle"]), (SUB, SUB), ("white", SUB))]
    fig.legend(h, ["none (past runs)", "each triangle", "form at rest or period 2", "still changing"] if en else ["正規化なし（過去の記録）", "三角形ごと", "形が止まった（周期 2 を含む）", "まだ変わっている"], loc="upper center", ncol=4, frameon=False, fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, .97)); p = F / f"figure_37_past_runs_none_against_triangle_20261222{'_en' if en else ''}.png"; fig.savefig(p, dpi=130, facecolor="white"); plt.close(fig); print(p.name)


form32(); draw(False); draw(True)
