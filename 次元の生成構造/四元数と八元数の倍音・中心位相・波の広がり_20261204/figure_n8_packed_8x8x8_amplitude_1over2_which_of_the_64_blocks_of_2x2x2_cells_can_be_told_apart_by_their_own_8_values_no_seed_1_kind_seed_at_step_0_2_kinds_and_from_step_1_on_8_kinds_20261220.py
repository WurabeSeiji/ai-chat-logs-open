#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：ギチギチ 8×8×8（振幅 1/2）の 64 個の塊（2×2×2）が、塊自身の 8 個の値で何種類に区別できるか。種なし 1 種類、種を入れた歩（τ = 0）2 種類、τ = 1 以降 8 種類。2026-12-20

読み方は 12/20 の読出し（readout_…_how_many_of_the_64_blocks_…_20261220.py）と同じ関数 content()・same() を読み込んで使う：
  塊 (A, B, C)（A, B, C = 0〜3）の中身 = 8 マスの r_c（物差しのマス (7,7,7) との比、1024 ビット）。8 個が全部、相対差 1e-30 以内で一致する塊を同じ種類と数える。
描く状態（保存済みの走行を読むだけ。走行はしない）: 種なしの基準 τ = 2000、同じ種 τ = 0、同じ種 τ = 2000、違う種 τ = 2000。
  種類の名前（a, b, …）は、その種類の塊に共通する条件（塊の番号 A, B, C のどれが 0 か）をデータから求めて付ける。色と文字の両方で示す。
  図は塊の番号 A ごとの 4 枚（縦 B、横 C）。塊の番号は添字の名札で、場所や距離ではない。
割り算（物差しのマスとの比）は読出しの中だけ。乱数は使わない。
出力: results/<このファイル名>.png / .svg、_portrait_for_phone.png / .svg、.txt、.tsv（塊ごとの種類）
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("blocks", next(HERE.glob("readout_n8_packed_8x8x8_amplitude_1over2_runs_how_many_of_the_64_blocks*_20261220.py")))
R = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(R)
STATES = [("no seed (reference run), step τ = 2000", "reference_no_change", 2000),
          ("equal seed, step τ = 0 (the step the seed is put in)", "equal_eps_1over16_on_i_j_k", 0),
          ("equal seed, step τ = 2000 (same from τ = 1 on)", "equal_eps_1over16_on_i_j_k", 2000),
          ("different seed, step τ = 2000 (same from τ = 1 on)", "different_eps_i_1over16__j_1over32__k_1over64", 2000)]
COLORS = [C.BLUE, C.RED, C.GREEN, C.ORANGE, C.SKY, C.PINK, "#F0E442", "#b0b0b0"]
LIGHT = {"#F0E442", "#b0b0b0", C.SKY, C.ORANGE}


def kinds_of(name, tau):
    r, _, _ = R.Q.load(R.ROOT / name / "states" / f"state_tau_{tau:06d}.tri2")
    kinds = []
    for b in R.BLOCKS:
        cb = R.content(r, b)
        for k in kinds:
            if R.same(k[0], cb):
                k[1].append(b); break
        else:
            kinds.append([cb, [b]])
    out = []
    for _, members in kinds:
        zero = [n for d, n in enumerate("ABC") if all(b[d] == 0 for b in members)]
        nonzero = [n for d, n in enumerate("ABC") if all(b[d] != 0 for b in members)]
        full = len(members) == 3 ** len(nonzero) * 4 ** (3 - len(zero) - len(nonzero))   # 条件だけで種類が決まっているか
        cond = ", ".join([f"{n} = 0" for n in zero] + [f"{n} ≠ 0" for n in nonzero])
        desc = (cond or "all blocks") if full else ("all the other blocks" if not cond else cond + " (not all such blocks)")
        out.append((members, desc))
    out.sort(key=lambda t: (len(t[0]), t[1]))
    return out


DATA = [(title, kinds_of(name, tau)) for title, name, tau in STATES]


def draw(portrait):
    fs = 11
    fig = plt.figure(figsize=(8.2, 17.5) if portrait else (17.5, 11.0))
    rows = len(DATA)
    top, bottom = (0.92, 0.02) if portrait else (0.86, 0.03)
    rh = (top - bottom) / rows
    for r, (title, kinds) in enumerate(DATA):
        y0 = top - (r + 1) * rh
        kind_of = {b: n for n, (members, _) in enumerate(kinds) for b in members}
        fig.text(0.04, y0 + rh * 0.90, f"{title}:  {len(kinds)} kind{'s' if len(kinds) > 1 else ''} of blocks", fontsize=fs + 1, color=C.INK, weight="bold")
        w = 0.2 if portrait else 0.085
        h = w * (8.2 / 17.5 if portrait else 17.5 / 11.0)
        for a in range(4):
            ax = fig.add_axes([0.05 + a * (w + 0.015), y0 + rh * 0.80 - h - 0.012, w, h]); C.blank(ax)
            for b in range(4):
                for c in range(4):
                    n = kind_of[(a, b, c)]
                    ax.add_patch(plt.Rectangle((c, 3 - b), 1, 1, fc=COLORS[n], ec="white", lw=2))
                    ax.text(c + 0.5, 3.5 - b, "abcdefgh"[n], ha="center", va="center", fontsize=fs - 1, color=C.INK if COLORS[n] in LIGHT else "white")
            ax.set_xlim(0, 4); ax.set_ylim(0, 4); ax.set_aspect("equal")
            ax.set_title(f"A = {a}", fontsize=fs - 1, color=C.INK2, pad=3)
            if a == 0:
                ax.text(-0.25, 2, "B = 0..3 ↓", rotation=90, ha="center", va="center", fontsize=fs - 3, color=C.INK2)
                ax.text(2, -0.3, "C = 0..3 →", ha="center", va="center", fontsize=fs - 3, color=C.INK2)
        lx = 0.05 + 4 * (w + 0.015) + 0.02
        for n, (members, desc) in enumerate(kinds):
            col, row = (n // 4, n % 4) if not portrait else (n // 4, n % 4)
            x = lx + col * 0.23; y = y0 + rh * 0.78 - 0.012 - row * 0.034
            if portrait:
                x = 0.06 + col * 0.46; y = y0 + rh * 0.80 - h - 0.012 - 0.028 - row * 0.0115
            fig.patches.append(plt.Rectangle((x, y - 0.008), 0.014, 0.022 if not portrait else 0.012, transform=fig.transFigure, fc=COLORS[n], ec="none"))
            fig.text(x + 0.02, y, f"{'abcdefgh'[n]}:  {len(members)} block{'s' if len(members) > 1 else ''},  {desc}", fontsize=fs - 1 if not portrait else fs - 2, color=C.INK, va="center")
    title = ("Packed 8×8×8: the content (own 8 values) of the 64 blocks of 2×2×2 cells.\n"
             "No seed: all 64 blocks are the same, so nothing can make their spacing unequal: the central phases are equally spaced.\n"
             "Seed in three cells of block (0,0,0): only 0 against not 0 along each index (8 kinds); blocks 1, 2, 3 stay the same among themselves")
    if portrait:
        title = ("Packed 8×8×8: the content (own 8 values)\nof the 64 blocks of 2×2×2 cells.\n"
                 "No seed: all 64 blocks are the same, so nothing can make\ntheir spacing unequal: central phases equally spaced.\n"
                 "Seed in three cells of block (0,0,0): only 0 against not 0\nalong each index (8 kinds); blocks 1, 2, 3 stay the same")
    fig.suptitle(title,
                 fontsize=fs + 2, color=C.INK, x=0.04, ha="left", y=0.985)
    return fig


txt, tsv = [], ["state\tA\tB\tC\tkind"]
for (title, kinds) in DATA:
    txt.append(f"{title}: {len(kinds)} kinds, sizes {[len(m) for m, _ in kinds]}")
    for n, (members, desc) in enumerate(kinds):
        txt.append(f"   {'abcdefgh'[n]}: {len(members)} blocks, {desc}")
        tsv += [f"{title}\t{b[0]}\t{b[1]}\t{b[2]}\t{'abcdefgh'[n]}" for b in members]
out = HERE / "results" / pathlib.Path(__file__).stem
pathlib.Path(str(out) + ".tsv").write_text("\n".join(tsv) + "\n", encoding="utf-8")
C.save_both(__file__, draw, txt, [str(out) + ".tsv"])
