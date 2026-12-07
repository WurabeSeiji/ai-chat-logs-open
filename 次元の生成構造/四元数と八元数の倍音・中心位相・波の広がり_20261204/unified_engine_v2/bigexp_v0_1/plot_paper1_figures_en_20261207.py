#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第 1 論文の図 23 枚の英語版（<名前>_en.png）を作る。

作図は plot_paper1_figures_20261207.py（論文の表 15-1 の sha256 のまま、変更しない）をそのまま呼ぶ。
保存の直前に、図に書かれた文字（題・軸・凡例・注記）だけを対訳表 plot_paper1_figures_en_labels_20261207.py で英語にする。
データ・数値・配置は日本語版と同じ。図ごとの .tsv は日本語版と共通なので書き直さない。
対訳表に無い日本語が 1 字でも残れば止まる。

  /usr/bin/python3 -B plot_paper1_figures_en_20261207.py            # 全部
  /usr/bin/python3 -B plot_paper1_figures_en_20261207.py fig6_5     # 名前の先頭で選ぶ
"""
import json
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext

import plot_paper1_figures_20261207 as P
import plot_paper1_figures_en_labels_20261207 as EN


def finish_en(fig, name, header, rows, note=""):
    for t in fig.findobj(mtext.Text):
        if t.get_text():
            t.set_text(EN.translate(t.get_text()))
    os.makedirs(P.FIG_DIR, exist_ok=True)
    out = os.path.join(P.FIG_DIR, name + "_en.png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return out


def main():
    names = sys.argv[1:]
    P.finish = finish_en  # 各図の関数は最後に finish(...) を呼ぶので、保存だけを差し替える
    with open(os.path.join(P.RUN_DIR, "summary.json"), "r", encoding="utf-8") as fh:
        data = json.load(fh)
    for f in P.FIGURES:
        if not names or any(f.__name__.startswith(n) for n in names):
            print("Saved:", f(data))


if __name__ == "__main__":
    main()
