#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""図 7：公開ビューア（Unity、https://www.salesweb2.jp/unity/ の「三角形ループ積の状態」タブ）で見た初期値（2026-12-17）。

入力：results/paper_base_point_initial_value_figures_20261217/unity_viewer_public_site_no_seed_2_n{8,64,512}_tau0_20261217.png
  公開サイトで「種なし 2」を選び、Auto を止め、τ = 0、初期の視点のまま撮った画面（960×606）。
  画面そのものには手を加えない。上段は 3D の部分の切り抜き、下段は N = 512 の画面全体。
出力：同じフォルダの fig7_unity_viewer.png
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "results", "paper_base_point_initial_value_figures_20261217")
plt.rcParams["font.family"] = "Hiragino Sans"
CROP = (290, 150, 680, 395)      # 3D の部分（左, 上, 右, 下）
PANELS = [(8, "8"), (64, "4,096"), (512, "2,097,152")]

fig = plt.figure(figsize=(12.0, 9.6))
gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 2.55], hspace=0.10, wspace=0.03)
for c, (n, cells) in enumerate(PANELS):
    im = Image.open(os.path.join(D, f"unity_viewer_public_site_no_seed_2_n{n}_tau0_20261217.png")).convert("RGB")
    ax = fig.add_subplot(gs[0, c]); ax.imshow(im.crop(CROP)); ax.set_axis_off()
    ax.set_title(f"N = {n}：0 でないマス {cells} 個", fontsize=12)
ax = fig.add_subplot(gs[1, :])
ax.imshow(Image.open(os.path.join(D, "unity_viewer_public_site_no_seed_2_n512_tau0_20261217.png")).convert("RGB").crop((0, 0, 960, 598)))   # 下端の 8 行は、ページのボタンの縁が写るので除く
ax.set_axis_off()
ax.set_title("ビューアの画面全体（N = 512、種なし 2、τ = 0）", fontsize=12)
fig.suptitle("公開ビューアで見た初期値：赤がプラス、緑がマイナス。位置は配列の添字で、場所ではない", fontsize=13, y=0.965)
out = os.path.join(D, "fig7_unity_viewer.png")
fig.savefig(out, dpi=170, bbox_inches="tight", facecolor="white")
print("wrote", os.path.relpath(out, HERE))
