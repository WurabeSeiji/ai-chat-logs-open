#!/usr/bin/env python3
"""note のバナー画像（1280×670）を描く。その 4「電子は本当に 1 個の粒なのか？ 光は、いくつの状態でできているのか？」用。

絵柄: 濃紺の宇宙を背景に、右側に球面（S³ の見立て）を置き、その中で 2 本の光の波束が正面からぶつかる。
      ぶつかった所から金色の光条と、52 節のシミュレータに出るリサジューの渦（真空複屈折）が広がる。
      年末年始なので金色を差し色にする。左側に題を白と水色で重ねる。
星の位置などの乱数は種を固定しているので、何度走らせても同じ画像になる。

使い方:
  python3 この.py        → 同じフォルダに note_banner_part4_..._1280x670_ja.png を書き出す
"""
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

HERE = Path(__file__).resolve().parent
OUT = HERE / "note_banner_part4_is_the_electron_really_one_particle_how_many_states_make_light_1280x670_ja.png"
W, H, S = 1280, 670, 2                     # S 倍で描いてから縮める
w, h = W * S, H * S
rng = np.random.default_rng(20261231)
GOTHIC_BOLD = "/System/Library/Fonts/ヒラギノ角ゴシック W7.ttc"
GOTHIC_MID = "/System/Library/Fonts/ヒラギノ角ゴシック W5.ttc"

TITLE = ["電子は本当に 1 個の粒なのか？", "光は、いくつの状態で", "できているのか？"]
SUB = "― Gemini との問答、その 4（52 の問答）"

BLUE, CYAN, GOLD, WHITE = (70, 140, 255), (120, 220, 255), (255, 205, 110), (255, 255, 255)


def blur(img, r):
    return img.filter(ImageFilter.GaussianBlur(r * S))


def add(base, layer, k=1.0):
    """光として足し合わせる。"""
    a = np.asarray(base, dtype=np.float32) + np.asarray(layer.convert("RGB"), dtype=np.float32) * k
    return Image.fromarray(np.clip(a, 0, 255).astype(np.uint8))


def glow(base, draw_fn, radii=(0, 2, 7, 18), gains=(1.0, 0.9, 0.7, 0.5)):
    """線を描いた層を、ぼかし幅を変えて重ね、光って見えるようにする。"""
    layer = Image.new("RGB", (w, h))
    draw_fn(ImageDraw.Draw(layer))
    for r, g in zip(radii, gains):
        base = add(base, blur(layer, r) if r else layer, g)
    return base


# ---------------------------------------------------------------- 背景（濃紺のグラデーションと星雲）
yy, xx = np.mgrid[0:h, 0:w].astype(np.float32)
u, v = xx / w, yy / h
bg = np.zeros((h, w, 3), np.float32)
bg[..., 0] = 2 + 10 * (1 - v)
bg[..., 1] = 6 + 22 * (1 - v) * (0.6 + 0.4 * u)
bg[..., 2] = 24 + 60 * (1 - v) * (0.5 + 0.5 * u)
img = Image.fromarray(np.clip(bg, 0, 255).astype(np.uint8))

noise = Image.fromarray((rng.random((h // 16, w // 16)) * 255).astype(np.uint8)).resize((w, h), Image.BICUBIC)
n1 = np.asarray(blur(noise, 30), np.float32) / 255
noise2 = Image.fromarray((rng.random((h // 6, w // 6)) * 255).astype(np.uint8)).resize((w, h), Image.BICUBIC)
n2 = np.asarray(blur(noise2, 10), np.float32) / 255
neb = np.clip((n1 - 0.47) * 6, 0, 1) * (0.5 + 0.5 * n2)
band = np.exp(-(((v - 0.25) - 0.25 * (u - 0.3)) / 0.22) ** 2)          # 左上から右へ流れる星雲の帯
nebula = np.zeros((h, w, 3), np.float32)
nebula[..., 0] = 45 * neb * band
nebula[..., 1] = 95 * neb * band
nebula[..., 2] = 230 * neb * band
img = add(img, Image.fromarray(np.clip(nebula, 0, 255).astype(np.uint8)))

# ---------------------------------------------------------------- 星（白・水色と、金色を少し）
def stars(d):
    for _ in range(1500):
        x, y = rng.random() * w, rng.random() * h
        b = rng.random() ** 3
        r = (0.5 + 1.6 * b) * S / 2
        c = GOLD if rng.random() < 0.12 else (WHITE if rng.random() < 0.5 else CYAN)
        k = 0.35 + 0.65 * b
        d.ellipse([x - r, y - r, x + r, y + r], fill=tuple(int(q * k) for q in c))


img = glow(img, stars, radii=(0, 1.5, 5), gains=(1.0, 0.8, 0.5))


def flares(d):
    """十字の光条を持つ明るい星。"""
    for x, y, L, c in [(150, 90, 34, WHITE), (455, 52, 22, CYAN), (640, 585, 20, GOLD), (60, 430, 16, GOLD),
                       (1215, 70, 26, GOLD), (760, 110, 16, WHITE), (330, 610, 14, CYAN)]:
        x, y, L = x * S, y * S, L * S
        d.line([x - L, y, x + L, y], fill=c, width=S)
        d.line([x, y - L, x, y + L], fill=c, width=S)
        d.ellipse([x - 3 * S, y - 3 * S, x + 3 * S, y + 3 * S], fill=WHITE)


img = glow(img, flares, radii=(0, 2, 8), gains=(1.0, 0.9, 0.7))

# ---------------------------------------------------------------- 右側の球面（経線と緯線）
CX, CY, R = 1022 * S, 335 * S, 236 * S


def sphere(d):
    d.ellipse([CX - R, CY - R, CX + R, CY + R], outline=CYAN, width=2 * S)
    for k in range(1, 6):                                   # 緯線（上から少し見下ろした楕円）
        lat = -75 + 25 * k
        ry = R * np.cos(np.radians(lat))
        yc = CY + R * np.sin(np.radians(lat)) * 0.94
        d.ellipse([CX - ry, yc - ry * 0.20, CX + ry, yc + ry * 0.20], outline=BLUE, width=S)
    for k in range(1, 6):                                   # 経線
        rx = R * np.cos(np.radians(12 + 17 * (k - 1)))
        d.ellipse([CX - rx, CY - R, CX + rx, CY + R], outline=BLUE, width=S)


img = glow(img, sphere, radii=(0, 2, 8, 22), gains=(0.55, 0.6, 0.5, 0.45))

halo = np.exp(-(((xx - CX) ** 2 + (yy - CY) ** 2) / (R * 0.95) ** 2))   # 球の中のかすかな青い光
img = add(img, Image.fromarray(np.dstack([halo * 10, halo * 34, halo * 80]).astype(np.uint8)))

# ---------------------------------------------------------------- ぶつかる 2 本の光の波束
def packet(d, x0, sign, color, phase):
    """中心 x0 のガウス型の包みを持つ正弦波。sign は進む向き（絵の上では包みの傾きに使う）。"""
    xs = np.linspace(CX - R * 0.93, CX + R * 0.93, 1400)
    env = np.exp(-(((xs - x0) / (62 * S)) ** 2))
    ys = CY + sign * 0 + 58 * S * env * np.sin((xs - x0) / (9.5 * S) + phase)
    pts = [(float(a), float(b)) for a, b, e in zip(xs, ys, env) if e > 0.02]
    d.line(pts, fill=color, width=2 * S, joint="curve")


img = glow(img, lambda d: packet(d, CX - 128 * S, +1, CYAN, 0.0), radii=(0, 2, 7, 16), gains=(1.0, 0.9, 0.7, 0.5))
img = glow(img, lambda d: packet(d, CX + 128 * S, -1, GOLD, 1.2), radii=(0, 2, 7, 16), gains=(1.0, 0.9, 0.7, 0.5))


def axis(d):
    d.line([CX - R * 0.96, CY, CX + R * 0.96, CY], fill=(60, 110, 200), width=S)


img = glow(img, axis, radii=(0, 3), gains=(0.5, 0.5))

# ---------------------------------------------------------------- 衝突点：金色の光条とリサジューの渦
def burst(d):
    for k in range(40):
        a = 2 * np.pi * k / 40 + 0.07
        L = (60 + 95 * rng.random()) * S
        r0 = 16 * S
        d.line([CX + r0 * np.cos(a), CY + r0 * np.sin(a), CX + L * np.cos(a), CY + L * np.sin(a)],
               fill=GOLD if k % 3 else WHITE, width=S)
    for k in range(70):                                     # 光条の先に散る粒（花火のように）
        a = 2 * np.pi * rng.random()
        L = (90 + 120 * rng.random()) * S
        r = (1.0 + 1.8 * rng.random()) * S
        x, y = CX + L * np.cos(a), CY + L * np.sin(a)
        d.ellipse([x - r, y - r, x + r, y + r], fill=GOLD if rng.random() < 0.7 else CYAN)


img = glow(img, burst, radii=(0, 2, 6, 14), gains=(0.55, 0.6, 0.5, 0.4))


def lissajous(d):
    """位相の遅れが 4:7 で違う 2 つの偏光成分が描く、開いていく楕円の渦。"""
    t = np.linspace(0, 1, 1600)
    amp = 96 * S * t ** 0.8
    th = 2 * np.pi * 4.2 * t
    xs = CX + amp * np.cos(th)
    ys = CY + amp * np.sin(th + 0.9 * t * 7 / 4) * 0.82
    d.line([(float(a), float(b)) for a, b in zip(xs, ys)], fill=WHITE, width=S + 1, joint="curve")


img = glow(img, lissajous, radii=(0, 2, 6), gains=(0.75, 0.7, 0.5))

core = np.exp(-(((xx - CX) ** 2 + (yy - CY) ** 2) / (30 * S) ** 2))
core2 = np.exp(-(((xx - CX) ** 2 + (yy - CY) ** 2) / (110 * S) ** 2))
img = add(img, Image.fromarray(np.clip(np.dstack([core * 255 + core2 * 70, core * 245 + core2 * 52, core * 220 + core2 * 20]), 0, 255).astype(np.uint8)))

# ---------------------------------------------------------------- 下の地平の弧（金色の細い線）
def horizon(d):
    d.arc([-900 * S, 560 * S, 1500 * S, 2300 * S], 180, 360, fill=GOLD, width=2 * S)
    d.arc([-900 * S, 566 * S, 1500 * S, 2306 * S], 180, 360, fill=CYAN, width=S)


img = glow(img, horizon, radii=(0, 3, 12, 30), gains=(0.8, 0.7, 0.5, 0.4))

def bokeh(d):
    """下の弧に沿って舞う金色の光の粒（年末年始の華やかさ）。"""
    for _ in range(90):
        x = rng.random() * 900 * S
        y = (585 - 0.00009 * (x / S - 300) ** 2 * -1 + 70 * (rng.random() - 0.75)) * S
        r = (1.5 + 5.5 * rng.random() ** 2) * S
        k = 0.25 + 0.6 * rng.random()
        d.ellipse([x - r, y - r, x + r, y + r], fill=tuple(int(q * k) for q in GOLD))


img = glow(img, bokeh, radii=(1, 4, 12), gains=(0.7, 0.6, 0.5))

# ---------------------------------------------------------------- 題の後ろを暗くして読みやすくする
arr = np.asarray(img, np.float32)
shade = 1 - 0.62 * np.exp(-(((u - 0.26) / 0.36) ** 2)) * np.exp(-(((v - 0.50) / 0.42) ** 2))
img = Image.fromarray(np.clip(arr * shade[..., None], 0, 255).astype(np.uint8))

# ---------------------------------------------------------------- 題
f1 = ImageFont.truetype(GOTHIC_BOLD, 51 * S)
f2 = ImageFont.truetype(GOTHIC_BOLD, 51 * S)
f3 = ImageFont.truetype(GOTHIC_MID, 30 * S)
X0 = 46 * S
lines = [(TITLE[0], f1, WHITE, 190), (TITLE[1], f2, WHITE, 270), (TITLE[2], f2, WHITE, 340), (SUB, f3, CYAN, 436)]

shadow = Image.new("L", (w, h))
ds = ImageDraw.Draw(shadow)
for text, f, _, y in lines:
    ds.text((X0, y * S), text, font=f, fill=255)
dark = np.asarray(blur(shadow, 9), np.float32) / 255
arr = np.asarray(img, np.float32) * (1 - 0.8 * np.clip(dark * 1.6, 0, 1))[..., None]
img = Image.fromarray(np.clip(arr, 0, 255).astype(np.uint8))

d = ImageDraw.Draw(img)
d.line([X0, 168 * S, X0 + 150 * S, 168 * S], fill=GOLD, width=3 * S)        # 題の上の金色の短い線
for text, f, c, y in lines:
    d.text((X0, y * S), text, font=f, fill=c)
    assert d.textlength(text, font=f) + X0 < 760 * S or f is f3 or text == TITLE[0], (text, d.textlength(text, font=f) / S)

out = img.resize((W, H), Image.LANCZOS)
out.save(OUT, optimize=True)
print(OUT.name, out.size, [round(d.textlength(t, font=f) / S) for t, f, _, _ in lines])
