#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""図：公開ビューア（Unity、https://www.salesweb2.jp/unity/ の「三角形ループ積の状態」タブ）で見た、ギチギチ 8×8×8 の基準からのずれ（τ = 0, 1, 2, 10）。2026-12-20

入力: results/figure_unity_viewer_public_site_packed_n8_displacement_from_the_reference_cell_000_times_17over16_screenshots_20261220/ の 4 枚
  公開サイトで N = 8、「基準とのずれ (1)」（全マスに安定な配列を置いた状態で、マス (0,0,0) だけ ×(1 + 1/16)。12/18 の走行）を選び、Auto を止め、初期の視点のまま撮った画面（1200×738）。
  画面そのものには手を加えない。上段は 3D の部分の切り抜き 4 枚、下段は τ = 1 の画面全体。画面の中の表示は日本語のまま（ビューアが日本語のため）。
  球が大きいほどずれが大きい。赤は基準より大きい、緑は小さい。表示しているのは、ずれが最大から 64 ビット以内のマス（画面の「カットオフ −64.0」）。位置は配列の添字で、場所ではない。
出力: results/<このファイル名>.png / _portrait_for_phone.png / .txt（写真なので svg は作らない）
"""
import pathlib, time, hashlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent
D = HERE / "results" / "figure_unity_viewer_public_site_packed_n8_displacement_from_the_reference_cell_000_times_17over16_screenshots_20261220"
OUT = HERE / "results" / pathlib.Path(__file__).stem
CROP = (440, 150, 770, 372)
SHOTS = [(0, 1), (1, 103), (2, 448), (10, 448)]   # τ と、画面に出ている「表示」の数
img = {t: Image.open(D / f"unity_viewer_public_site_n8_displacement_1_tau_{t:03d}.jpg") for t, _ in SHOTS}


def draw(portrait):
    fig = plt.figure(figsize=(7.5, 12.5) if portrait else (13, 9.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 2.1], hspace=0.12, wspace=0.03) if portrait else fig.add_gridspec(2, 4, height_ratios=[1, 2.6], hspace=0.10, wspace=0.03)
    for n, (t, shown) in enumerate(SHOTS):
        ax = fig.add_subplot(gs[n // 2, n % 2] if portrait else gs[0, n]); ax.imshow(img[t].crop(CROP)); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.set_title(f"τ = {t}: {shown} of 512 cells shown", fontsize=11, color="#191919", loc="left")
    ax = fig.add_subplot(gs[2, :] if portrait else gs[1, :]); ax.imshow(img[1].crop((120, 47, 1080, 647))); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.set_title('Whole screen of the viewer (N = 8, third row of buttons "displacement from the reference", button (1), τ = 1)', fontsize=11 if not portrait else 9, color="#191919", loc="left")
    fig.suptitle("Packed 8×8×8, cell (0,0,0) times 17/16, in the public viewer: displacement from the reference run.\nSphere size = size of the displacement; red = larger than the reference, green = smaller. Positions are array indices, not places" if not portrait else
                 "Packed 8×8×8, cell (0,0,0) times 17/16, public viewer:\ndisplacement from the reference run. Red = larger,\ngreen = smaller. Positions are array indices, not places", fontsize=13, color="#191919", x=0.01, ha="left")
    fig.subplots_adjust(top=0.90 if not portrait else 0.91, left=0.01, right=0.99, bottom=0.01); return fig


for portrait in (False, True):
    f = draw(portrait); f.savefig(str(OUT) + ("_portrait_for_phone" if portrait else "") + ".png", dpi=150); plt.close(f)
txt = ["screenshots of the public viewer taken 2026-12-20 (1200x738), unchanged; panels are crops " + str(CROP)] + [f"   tau = {t}: cells shown on the screen {s}  sha256 {hashlib.sha256((D / f'unity_viewer_public_site_n8_displacement_1_tau_{t:03d}.jpg').read_bytes()).hexdigest()}" for t, s in SHOTS]
txt += ["program sha256: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(), time.strftime("run at %Y-%m-%d %H:%M:%S")]
pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8"); print("\n".join(txt))
