#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
種の入れ方をそろえた系列（N = 8, 64, 512 × 種なし / 種 1 / 種 2）の読出し。2026-12-14

  種なし = 表だけ。
  種 1   = 種を (0,1,0) の 1 か所に 1/10000。
  種 2   = 8×8×8 の区画ごとに種 (0,1,0) を 1/640000（N = 8 では 1 個、N = 64 では 64 個、N = 512 では 4,096 個）。
7 本の走行（どれも 512 ビット、τ = 5000）:
  n8_noseed, n8_seed1, n8_seed2, n64_noseed, n64_seed2 … 12/14、エンジン v0_3
  n64_seed1 … 12/12、エンジン v0_1        n512_seed2 … 12/12〜14、エンジン v0_3

読むもの（走行はしない。乱数・正規化なし）:
  (1) 毎歩の c(τ) = L(τ) − 3 L(τ−1)、L = log2 Σx²。軌跡の記録から c = 2 (k_tri(τ) + norm_log2(τ) − 3 norm_log2(τ−1))。
      倍精度の記録なので 12〜13 桁。
  (2) c が一定の区間（平らな区間）を自動で拾う。「隣の歩との差が TOL 未満」が MIN_LEN 歩以上続くところ。
      各区間の c を   c = −k·a + r   と書く。a = 12 − 2 log2 6（O8 の表のままの因子 1 個の寄与）。
      k は 0, 1, 2, 3 のうち r が −2 にいちばん近くなるもの（8 個の 2×2×2 の寄与は g = −2 − 2 log2 cosh δ ≦ −2）と、
      r が 0 にいちばん近くなるもの（表だけのとき）の両方を出す。
  (3) 保存した 89 歩の状態で、最大のマスから 1, 8, 32, 2048 ビット以内にあるマスの数（N = 8, 64。N = 512 は
      12/14 の区画構造の読出しがあるので、ここでは Unity 用の索引から 2048 ビット以内の数だけ引く）。
  (4) τ = 5000 の状態で、最大から 8 ビット以内のマスの並び（添字の集合、何ビット下か、符号）。
      添字は名札で、場所や距離と読む意図はない。
  (5) 積の形の走行の c が、因子を単独で走らせた c の和になっているか（毎歩）。
  図: c を τ に対して、N ごとのパネル（上段 τ = 0〜5000、下段 τ = 0〜450）。

出力（results/）:
  readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.txt / .json
  …_c_per_step.tsv（7 本の毎歩の c）  …_cells_per_saved_step.tsv（保存歩ごとのマスの数）  ….svg / .png
使い方: python3 readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.py
"""
import json
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from readout_inner_8x8x8_factor_tri_decomposition_20261214 import read_low_cells

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
ENG = os.path.join(HERE, "unified_engine_v2")
V03 = os.path.join(ENG, "bigexp_v0_3_sparse_fullsave", "runs")
SEEDED = os.path.join(V03, "n8_n64_same_form_series_tau5000_20261214")
NOSEED = os.path.join(V03, "n8_n64_no_seed_tau5000_20261214")
N64OLD = os.path.join(ENG, "bigexp_v0_1", "runs", "n64_bg_generation_states_to_tau5000_20261212", "I1_prec512")
N512 = os.path.join(V03, "n512_uniform_thin_seed_tau5000_20261212")
UNITY_N512_INDEX = os.path.join(HERE, "..", "..", "Unity", "Assets", "StreamingAssets", "tri_states", "n512", "index.json")
OUT = os.path.join(RES, "readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214")

RUNS = [  # 名前, N, 種, 走行フォルダ（複数なら段の順）
    ("n8_noseed", 8, "no seed", [os.path.join(NOSEED, "n8_no_seed")]),
    ("n8_seed1", 8, "seed 1", [os.path.join(SEEDED, "n8_form_of_n64_eps_1over10000")]),
    ("n8_seed2", 8, "seed 2", [os.path.join(SEEDED, "n8_form_of_n512_eps_1over640000")]),
    ("n64_noseed", 64, "no seed", [os.path.join(NOSEED, "n64_no_seed")]),
    ("n64_seed1", 64, "seed 1", [N64OLD]),
    ("n64_seed2", 64, "seed 2", [os.path.join(SEEDED, "n64_form_of_n512_eps_1over640000")]),
    ("n512_seed2", 512, "seed 2", [os.path.join(N512, "stage1_tau0_to_400"), os.path.join(N512, "stage2_tau400_to_5000")]),
]
A = 12 - 2 * math.log2(6)
TOL = 1e-9          # 平らな区間：隣の歩との c の差がこれ未満
MIN_LEN = 20        # 平らな区間の最小の長さ（歩）
WITHIN = [1, 8, 32, 2048]
BLUE, ORANGE, GREY = "#257de0", "#f47230", "#8a8f98"
STYLE = {"seed 2": dict(color=BLUE, lw=2.0, ls="-"), "seed 1": dict(color=ORANGE, lw=2.0, ls="-"),
         "no seed": dict(color=GREY, lw=1.4, ls=(0, (5, 3)))}
INK, INK2, GRID = "#1f1f1f", "#5f5f5f", "#e6e6e6"
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def load_c(dirs):
    rows = {}
    for d in dirs:
        with open(os.path.join(d, "trajectory.tsv"), encoding="utf-8") as f:
            head = f.readline().rstrip("\n").split("\t")
            ik, inorm, inz = head.index("k_tri"), head.index("norm_log2"), head.index("nz")
            for line in f:
                q = line.rstrip("\n").split("\t")
                if len(q) < len(head):
                    continue
                rows.setdefault(int(q[0]), (int(q[ik]), float(q[inorm]), int(q[inz])))
    taus = sorted(rows)
    assert taus == list(range(taus[-1] + 1)), "歩が抜けている"
    c = {t: 2 * (rows[t][0] + rows[t][1] - 3 * rows[t - 1][1]) for t in taus[1:]}
    return c, {t: rows[t][2] for t in taus}


def plateaus(c):
    """c が一定の区間 [(τ の始まり, 終わり, 中央値)]。"""
    out, taus = [], sorted(c)
    start = taus[0]
    for a, b in zip(taus, taus[1:] + [None]):
        if b is None or abs(c[b] - c[a]) >= TOL:
            if a - start + 1 >= MIN_LEN:
                vals = sorted(c[t] for t in range(start, a + 1))
                out.append((start, a, vals[len(vals) // 2]))
            start = b
    return out


def decompose(cv):
    """c = −k·a + r。r が 0 に近い k と、r が −2 に近い k（r ≦ −2 側）を返す。"""
    k0 = min(range(4), key=lambda k: abs(cv + k * A))
    k2 = min(range(4), key=lambda k: abs(cv + k * A + 2))
    return (k0, cv + k0 * A), (k2, cv + k2 * A)


def state_files(dirs):
    where = {}
    for d in dirs:
        sd = os.path.join(d, "states")
        for fn in os.listdir(sd):
            m = re.fullmatch(r"state_tau_(\d+)\.tri2", fn)
            if m:
                where.setdefault(int(m.group(1)), os.path.join(sd, fn))
    return where


def bits_below_max(path, n):
    """各マスの (最大から何ビット下か, 符号, (i,j,k))。値 = m·2^e。"""
    cells = read_low_cells(path, n)
    # 指数は 3^τ 桁の整数になるので、実数にする前に整数どうしで差を取る（桁あふれと桁落ちを避ける）。
    # 値 = m·2^e。E = |m| のビット数 + e（整数）、frac = log2|m| − ビット数（−1 < frac ≦ 0）。
    parts = {key: (abs(m).bit_length() + e, math.log2(abs(m)) - abs(m).bit_length()) for key, (m, e) in cells.items()}
    Etop, ftop = max(parts.values())
    out = []
    for key, (E, fr) in parts.items():
        gap = Etop - E
        d = float("inf") if gap > 10 ** 9 else gap + (ftop - fr)
        out.append((d, 1 if cells[key][0] > 0 else -1, key))
    return out


def main():
    res = {"a": A, "tol": TOL, "min_len": MIN_LEN, "runs": {}}
    P(f"a = 12 − 2 log2 6 = {A:.12f}   （O8 の表のままの因子 1 個の寄与）")
    P(f"平らな区間：隣の歩との c の差が {TOL:g} 未満が {MIN_LEN} 歩以上続くところ")
    P()
    cs = {}
    for name, n, seed, dirs in RUNS:
        c, nz = load_c(dirs)
        cs[name] = c
        pl = plateaus(c)
        item = {"N": n, "seed": seed, "plateaus": [], "nz_tau0": nz[0], "nz_tau5000": nz[5000]}
        P(f"== {name}（N = {n}、{seed}）  非零のマス τ=0: {nz[0]}、τ=5000: {nz[5000]} ==")
        P("  (2) 平らな区間")
        P("      τ の範囲          c                    c = −k·a + r（r が 0 に近い k）      c = −k·a + r（r が −2 に近い k）")
        for a_, b_, cv in pl:
            (k0, r0), (k2, r2) = decompose(cv)
            item["plateaus"].append({"tau_from": a_, "tau_to": b_, "c": cv, "k_r_near_0": k0, "r_near_0": r0,
                                     "k_r_near_minus2": k2, "r_near_minus2": r2})
            P(f"      {a_:4d}–{b_:<4d}   {cv:18.12f}     k = {k0}, r = {r0:+.3e}              k = {k2}, r = {r2:.12f}")
        # 区間のあいだ（ジャンプと揺れ）
        gaps = []
        for (a0, b0, c0), (a1, b1, c1) in zip(pl, pl[1:]):
            inside = [c[t] for t in range(b0 + 1, a1)]
            gaps.append({"tau_from": b0 + 1, "tau_to": a1 - 1, "steps": a1 - b0 - 1, "delta_c": c1 - c0,
                         "c_min_inside": min(inside) if inside else None,
                         "tau_of_c_min": (min(range(b0 + 1, a1), key=lambda t: c[t]) if inside else None),
                         "c_max_inside": max(inside) if inside else None})
            P(f"      区間のあいだ τ = {b0 + 1}–{a1 - 1}（{a1 - b0 - 1} 歩）: Δc = {c1 - c0:+.12f}"
              + (f"、あいだの c は {min(inside):.6f}（τ = {gaps[-1]['tau_of_c_min']}）〜 {max(inside):.6f}" if inside else ""))
        item["between_plateaus"] = gaps
        if pl and pl[0][0] > 1:
            tmin = min(range(1, pl[0][0]), key=lambda t: c[t])
            item["before_first_plateau"] = {"tau_from": 1, "tau_to": pl[0][0] - 1, "c_min": c[tmin], "tau_of_c_min": tmin,
                                            "c_max": max(c[t] for t in range(1, pl[0][0])), "c_tau1": c[1]}
            P(f"      最初の平らな区間の前（τ = 1–{pl[0][0] - 1}）: c は {c[tmin]:.9f}（τ = {tmin}、最初の谷）〜 "
              f"{max(c[t] for t in range(1, pl[0][0])):.9f}。τ = 1 の c = {c[1]:.12f}")
        tail = pl[-1][1] if pl else 0
        if tail < 5000:
            rest = [c[t] for t in range(tail + 1, 5001)]
            item["after_last_plateau"] = {"tau_from": tail + 1, "c_min": min(rest), "c_max": max(rest)}
            P(f"      最後の平らな区間のあと（τ = {tail + 1}–5000）: c は {min(rest):.9f} 〜 {max(rest):.9f}")
        res["runs"][name] = item
        P()

    # 毎歩の c
    with open(OUT + "_c_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("tau\t" + "\t".join(r[0] for r in RUNS) + "\n")
        for t in range(1, 5001):
            f.write(str(t) + "\t" + "\t".join(f"{cs[r[0]][t]:.12f}" for r in RUNS) + "\n")

    # (3) 保存歩ごとのマスの数
    P("(3) 保存した歩で、最大のマスから d ビット以内にあるマスの数")
    rowsout = []
    final = {}
    for name, n, seed, dirs in RUNS:
        if n == 512:
            ix = json.load(open(UNITY_N512_INDEX, encoding="utf-8"))
            for fr in ix["frames"]:
                rowsout.append((name, fr["tau"], fr["count_total"], None, None, None, fr["count"]))
            continue
        sf = state_files(dirs)
        for t in sorted(sf):
            b = bits_below_max(sf[t], n)
            cnt = [sum(1 for d, _, _ in b if d <= w) for w in WITHIN]
            rowsout.append((name, t, len(b), *cnt))
            if t == 5000:
                final[name] = sorted((d, s, key) for d, s, key in b if d <= 8)
    with open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8") as f:
        f.write("run\ttau\tcells_nonzero\t" + "\t".join(f"within_{w}_bits" for w in WITHIN) + "\n")
        for r in rowsout:
            f.write("\t".join("" if v is None else str(v) for v in r) + "\n")
    show = [0, 1, 2, 10, 20, 30, 33, 35, 40, 60, 100, 200, 300, 350, 375, 400, 450, 500, 1000, 1500, 1750, 2000, 3000, 5000]
    for name, n, seed, dirs in RUNS:
        mine = {r[1]: r for r in rowsout if r[0] == name}
        P(f"  {name}:  τ / 非零 / 1 ビット以内 / 8 / 32 / 2048")
        for t in show:
            if t in mine:
                r = mine[t]
                P("    " + f"{t:5d}  {r[2]:7d}  " + "  ".join("      -" if v is None else f"{v:7d}" for v in r[3:]))
        res["runs"][name]["cells_by_saved_step"] = {str(r[1]): {"nonzero": r[2], **{f"within_{w}": v for w, v in zip(WITHIN, r[3:])}}
                                                    for r in rowsout if r[0] == name}
    P()

    # (4) τ = 5000 で残っているマス
    P("(4) τ = 5000 で、最大から 8 ビット以内のマス（添字は名札。場所や距離と読まない）")
    for name, cells in final.items():
        iset = sorted({k[0] for _, _, k in cells}); jset = sorted({k[1] for _, _, k in cells}); kset = sorted({k[2] for _, _, k in cells})
        levels = sorted({round(d, 3) for d, _, _ in cells})
        P(f"  {name}: {len(cells)} 個   何ビット下か（3 桁に丸めた種類）: {levels}")
        if len(cells) <= 16:
            P(f"    i の集合 {iset}  j の集合 {jset}  k の集合 {kset}")
            for d, s, key in cells:
                P(f"      {key}  {'+' if s > 0 else '-'}  {d:.6f} ビット下")
        else:
            P(f"    i の種類 {len(iset)}、j の種類 {len(jset)}、k の種類 {len(kset)}")
            low = sorted({(k[0] % 8, k[1] % 8, k[2] % 8) for _, _, k in cells})
            high = sorted({(k[0] // 8, k[1] // 8, k[2] // 8) for _, _, k in cells})
            P(f"    添字を 8 で割った余りの組 {len(low)} 種類: {low if len(low) <= 16 else str(low[:8]) + ' …'}")
            P(f"    添字を 8 で割った商の組 {len(high)} 種類")
        res["runs"][name]["tau5000_within_8_bits"] = [{"ijk": list(key), "sign": s, "bits_below_max": d} for d, s, key in cells]
    P()

    # (5) 因子ごとの足し算。状態が積の形 X ⊗ Y なら Tri(X ⊗ Y) = Tri(X) ⊗ Tri(Y) なので c は因子ごとの和になる。
    #     N = 512 種 2 = (O8⊗O8) ⊗ (O8 + εE)、N = 64 種 2 = O8 ⊗ (O8 + εE)。因子を単独で走らせた c の和と毎歩比べる。
    #     丸めは走行ごとに違うので、丸めで決まる転移の歩は少しずれうる。区間ごとに差の最大を出す。
    P("(5) 因子を単独で走らせた c の和との差（毎歩の差の絶対値の、区間ごとの最大）")
    checks = [("n512_seed2", ("n64_noseed", "n8_seed2"), "N=512 種 2  と  N=64 種なし ＋ N=8 種 2"),
              ("n64_seed2", ("n8_noseed", "n8_seed2"), "N=64 種 2   と  N=8 種なし ＋ N=8 種 2"),
              ("n64_seed1", ("n8_noseed", "n8_seed1"), "N=64 種 1   と  N=8 種なし ＋ N=8 種 1（N=64 種 1 は積の形ではない。参考）")]
    ranges = [(1, 20), (21, 30), (31, 40), (41, 340), (341, 365), (366, 1700), (1701, 1800), (1801, 5000)]
    res["factor_sum_check"] = {}
    for whole, (f1, f2), label in checks:
        P(f"  {label}")
        res["factor_sum_check"][whole] = {"factors": [f1, f2], "ranges": []}
        for a_, b_ in ranges:
            dmax, tmax = max((abs(cs[whole][t] - cs[f1][t] - cs[f2][t]), t) for t in range(a_, b_ + 1))
            res["factor_sum_check"][whole]["ranges"].append({"tau_from": a_, "tau_to": b_, "max_abs_diff": dmax, "tau_of_max": tmax})
            P(f"    τ = {a_:4d}–{b_:<4d}  最大 {dmax:.3e}（τ = {tmax}）")
    P()

    # ---- 図 ----
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.2), dpi=200)
    fig.patch.set_facecolor("white")
    for col, n in enumerate((8, 64, 512)):
        for row, (x0, x1) in enumerate(((0, 5000), (0, 450))):
            ax = axes[row][col]
            for name, nn, seed, _ in RUNS:
                if nn != n:
                    continue
                ts = [t for t in range(max(1, x0), x1 + 1)]
                ax.plot(ts, [cs[name][t] for t in ts], label=seed, zorder=3 if seed != "no seed" else 2, **STYLE[seed])
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            for s in ("left", "bottom"):
                ax.spines[s].set_color("#b5b5b5")
            ax.tick_params(colors=INK2, labelsize=9.5)
            ax.grid(True, color=GRID, lw=0.8, zorder=0)
            ax.set_axisbelow(True)
            ax.set_xlim(x0, x1)
            ax.set_ylim(-25, 0.8)
            ax.set_xlabel("step τ", fontsize=10.5, color=INK)
            if col == 0:
                ax.set_ylabel("c per step" + ("" if row == 0 else "   (τ = 0–450)"), fontsize=10.5, color=INK)
            if row == 0:
                ax.set_title(f"N = {n}", loc="left", fontsize=12.5, color=INK)
                ax.legend(loc="lower right", frameon=False, fontsize=9.5)
    fig.suptitle("Per-step increment c for the seed placements:  Σx²(τ) = 2^c · (Σx²(τ−1))³",
                 x=0.012, ha="left", fontsize=14, color=INK)
    fig.text(0.012, 0.012,
             "no seed = table only;  seed 1 = one seed at (0,1,0) of 1/10000;  seed 2 = one seed of 1/640000 in every 8×8×8 piece."
             "  512 bit, measured at every step from the run records.",
             ha="left", va="bottom", fontsize=8.5, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(OUT + ".svg", facecolor="white")
    fig.savefig(OUT + ".png", facecolor="white")
    plt.close(fig)

    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
