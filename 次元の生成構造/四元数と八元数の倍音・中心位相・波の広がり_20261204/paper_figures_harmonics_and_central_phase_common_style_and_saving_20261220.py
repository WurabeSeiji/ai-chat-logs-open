#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""論文（倍音構造と中心位相）の図に共通の、色・軸の体裁・保存の部品。2026-12-20

各図の作図プログラムがこのファイルを読み込む。図は横長（.png / .svg）と縦長（_portrait_for_phone.png / .svg）の 2 通りを同じ描画関数で作る。
描画関数 draw(portrait) は Figure を返す。save_both が保存し、実行記録（プログラムと入力の sha256、日時）を txt の末尾に付ける。
"""
import hashlib, pathlib, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, RED, GREEN, ORANGE, SKY, PINK, GREY = "#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#CC79A7", "#666666"
INK, INK2, EDGE = "#191919", "#666666", "#c8c8c8"


def clean(ax, fs):
    ax.tick_params(labelsize=fs - 2, colors=INK2, length=3)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(EDGE)


def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def save_both(script, draw, txt, sources=()):
    script = pathlib.Path(script).resolve(); out = script.parent / "results" / script.stem; t0 = time.time()
    for portrait in (False, True):
        fig = draw(portrait); suf = "_portrait_for_phone" if portrait else ""
        fig.savefig(str(out) + suf + ".png", dpi=150); fig.savefig(str(out) + suf + ".svg"); plt.close(fig)
    txt = list(txt) + ["", "program sha256: " + sha(script), "common part sha256: " + sha(__file__)]
    txt += [f"source sha256: {sha(s)}  {pathlib.Path(s).name}" for s in sources]
    txt += [time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s"]
    pathlib.Path(str(out) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt)); return out
