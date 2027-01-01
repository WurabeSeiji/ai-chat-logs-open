"""note 記事（2027 年元旦、大晦日の記事の訂正と今年の方針）のバナー画像を描く。

絵柄：暗い背景の右寄りに、ビッグバンの閃光。白い芯、青白い光芒、同心の薄い輪、横に伸びる筋、
飛び散る粒。左側に題を重ねる。大きさは note の見出し画像の 1280x670。

乱数は使わない。光芒の角度の変調は正弦波の和、粒の配置は黄金角の列で決める。
何度走らせても同じ画像になる。

実行：python3 このファイル
出力：note_banner_new_year_2027_big_bang_flash_not_condensate_experiments_back_to_basics_1280x670_ja.png
"""
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

W, H, S = 1280, 670, 2                     # S 倍で描いてから縮める
CX, CY = 905, 318                          # 閃光の中心（縮小後の座標）
OUT = Path(__file__).with_name(
    "note_banner_new_year_2027_big_bang_flash_not_condensate_experiments_back_to_basics_1280x670_ja.png")
GOTHIC_BOLD = "/System/Library/Fonts/ヒラギノ角ゴシック W7.ttc"
GOTHIC_MID = "/System/Library/Fonts/ヒラギノ角ゴシック W5.ttc"

TITLE = ["凝縮体の実験には", "なっていなかった"]
SUB = "大晦日の記事の訂正と、加速度という 100 年来の課題"
DATE = "2027 年 元旦 ― もう一度、基本から"

# ---------------------------------------------------------------- 光の場（浮動小数の RGB）
w, h = W * S, H * S
yy, xx = np.mgrid[0:h, 0:w].astype(np.float64)
dx, dy = (xx - CX * S) / S, (yy - CY * S) / S
r = np.hypot(dx, dy) + 1e-9
th = np.arctan2(dy, dx)

# 背景：ほぼ黒の紺。閃光の側がわずかに明るい
img = np.zeros((h, w, 3))
base = np.exp(-r / 700.0)
img += base[..., None] * np.array([0.010, 0.030, 0.075])
img += np.array([0.006, 0.009, 0.020])

# 大きな青いにじみと、芯
img += (np.exp(-(r / 230.0) ** 1.25))[..., None] * np.array([0.05, 0.20, 0.50])
img += (np.exp(-(r / 95.0) ** 1.4))[..., None] * np.array([0.20, 0.50, 0.85])
img += (np.exp(-(r / 30.0) ** 1.6))[..., None] * np.array([1.6, 1.7, 1.8])

# 光芒：角度方向の変調を、周波数の違う正弦波の和で作る（整数の周波数なので一周で閉じる）
FREQ = [7, 13, 24, 41, 67, 103, 151, 211]
mod = np.zeros_like(th)
for k, f in enumerate(FREQ):
    mod += np.sin(f * th + 2.399963 * (k + 1) ** 2) / (1.0 + 0.35 * k)
mod = np.clip(mod / 2.2, 0, None) ** 2.2
rays = mod * np.exp(-r / 210.0) * (1.0 - np.exp(-r / 18.0))
img += rays[..., None] * np.array([0.30, 0.62, 1.00]) * 0.95
# 細く鋭い光芒（高い周波数だけ）
fine = np.clip(np.sin(317 * th + 1.0) * np.sin(89 * th + 0.4), 0, None) ** 6
img += (fine * np.exp(-r / 330.0) * (1.0 - np.exp(-r / 40.0)))[..., None] * np.array([0.55, 0.80, 1.00]) * 0.55

# 同心の薄い輪（外へ広がる衝撃の面）。半径は等比で並べる
for n in range(7):
    R = 58.0 * 1.47 ** n
    ring = np.exp(-((r - R) / (1.1 + 0.55 * n)) ** 2) * (0.30 / (1.0 + 0.55 * n))
    ring *= 0.55 + 0.45 * np.cos(3 * th + 0.9 * n)          # 輪は一様でなく、ゆるく濃淡がある
    img += ring[..., None] * np.array([0.45, 0.75, 1.00])

# 横に伸びる筋（レンズの光条）と、細い縦の筋
img += (np.exp(-(dy / 2.2) ** 2) * np.exp(-np.abs(dx) / 420.0))[..., None] * np.array([0.55, 0.80, 1.00]) * 0.9
img += (np.exp(-(dy / 9.0) ** 2) * np.exp(-np.abs(dx) / 260.0))[..., None] * np.array([0.10, 0.30, 0.70]) * 0.5
img += (np.exp(-(dx / 1.6) ** 2) * np.exp(-np.abs(dy) / 150.0))[..., None] * np.array([0.50, 0.75, 1.00]) * 0.45

# 外縁のかすかな紫（冷たい色の中の差し色）
img += (np.exp(-((r - 330.0) / 150.0) ** 2) * (0.5 + 0.5 * np.sin(5 * th + 0.7)))[..., None] \
    * np.array([0.16, 0.05, 0.26]) * 0.55

# ---------------------------------------------------------------- 飛び散る粒（黄金角の列）
GOLD = np.pi * (3.0 - np.sqrt(5.0))
N = 2600
k = np.arange(1, N + 1)
ang = k * GOLD
frac = (k * np.sqrt(2.0)) % 1.0                       # 2 つ目の一様な列（黄金角と独立な無理数。同じ黄金比を使うと粒が 1 本の渦に並ぶ）
rad = 26.0 + 1250.0 * frac ** 1.9                     # 中心に近いほど密
px = (CX + rad * np.cos(ang)) * S
py = (CY + rad * np.sin(ang) * 0.92) * S
frac2 = (k * np.sqrt(3.0)) % 1.0                      # 3 つ目の列（明るさと大きさ）
bright = (0.25 + 0.75 * frac2 ** 3) * np.exp(-rad / 620.0) * 1.5 + 0.10 * frac2 ** 8
layer = Image.new("RGB", (w, h), (0, 0, 0))
d = ImageDraw.Draw(layer)
for x, y, b, f2, rr, a in zip(px, py, bright, frac2, rad, ang):
    if not (0 <= x < w and 0 <= y < h):
        continue
    c = tuple(int(min(255, v * b * 255)) for v in (0.70 + 0.30 * f2, 0.86 + 0.14 * f2, 1.0))
    size = (0.6 + 1.7 * f2 ** 5) * S
    if rr < 420 and f2 > 0.55:                         # 近い粒は、外向きの短い線にする
        L = (4.0 + 22.0 * (f2 - 0.55)) * S * (1.0 - rr / 520.0)
        d.line([(x, y), (x + L * np.cos(a), y + L * np.sin(a) * 0.92)], fill=c, width=max(1, int(size * 0.7)))
    else:
        d.ellipse([x - size, y - size, x + size, y + size], fill=c)
glow = layer.filter(ImageFilter.GaussianBlur(3.0 * S))
img += np.asarray(layer, dtype=np.float64) / 255.0
img += np.asarray(glow, dtype=np.float64) / 255.0 * 1.2

# ---------------------------------------------------------------- 仕上げ
# 周辺を落とす。左側は題が読めるように、さらに暗くする
vig = 1.0 - 0.55 * np.clip(np.hypot((xx / w - 0.5) / 0.72, (yy / h - 0.5) / 0.62), 0, 1.3) ** 2.2
left = 0.42 + 0.58 / (1.0 + np.exp(-(xx / S - 520.0) / 75.0))
img *= (np.clip(vig, 0.1, 1.0) * left)[..., None]
img = 1.0 - np.exp(-1.55 * img)                       # 白飛びをなめらかに丸める
img = np.clip(img, 0, 1) ** (1 / 1.08)
pic = Image.fromarray((img * 255 + 0.5).astype(np.uint8))

# ---------------------------------------------------------------- 題
X0 = 64 * S
f1 = ImageFont.truetype(GOTHIC_BOLD, 64 * S)
f3 = ImageFont.truetype(GOTHIC_MID, 24 * S)
f4 = ImageFont.truetype(GOTHIC_MID, 21 * S)
lines = [(DATE, f4, 196, (120, 200, 255)),
         (TITLE[0], f1, 246, (255, 255, 255)),
         (TITLE[1], f1, 328, (255, 255, 255)),
         (SUB, f3, 436, (205, 228, 250))]
shadow = Image.new("L", (w, h), 0)
ds = ImageDraw.Draw(shadow)
for text, f, y, _ in lines:
    ds.text((X0, y * S), text, font=f, fill=255)
shadow = shadow.filter(ImageFilter.GaussianBlur(9 * S))
pic = Image.composite(Image.new("RGB", (w, h), (0, 4, 14)), pic, shadow.point(lambda v: int(v * 0.85)))
d = ImageDraw.Draw(pic)
d.rectangle([X0, 180 * S, X0 + 54 * S, 182 * S], fill=(120, 200, 255))       # 日付の上の短い線
for text, f, y, c in lines:
    d.text((X0, y * S), text, font=f, fill=c)
    assert X0 + d.textlength(text, font=f) < (W - 40) * S, (text, d.textlength(text, font=f) / S)

out = pic.resize((W, H), Image.LANCZOS)
out.save(OUT, optimize=True)
print(OUT.name, out.size, [round(d.textlength(t, font=f) / S) for t, f, _, _ in lines])
