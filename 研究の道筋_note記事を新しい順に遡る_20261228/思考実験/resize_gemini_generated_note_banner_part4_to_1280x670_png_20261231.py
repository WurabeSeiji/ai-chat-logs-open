#!/usr/bin/env python3
"""Gemini（Nano Banana 3）が作ったバナー画像を、note のバナーの寸法 1280×670 の PNG にする。

縦横比が 1280:670 と違う場合は、中央を基準に余りを切り落としてから縮める。絵と文字には手を加えない。
使い方:  python3 この.py
"""
from pathlib import Path
from PIL import Image

HERE = Path(__file__).resolve().parent
SRC = HERE / "note_banner_part4_generated_by_gemini_nano_banana_3_original_20261231.jpeg"
OUT = HERE / "note_banner_part4_generated_by_gemini_nano_banana_3_1280x670_ja.png"
W, H = 1280, 670
im = Image.open(SRC).convert("RGB")
w, h = im.size
if w * H > h * W:                       # 横が余る
    nw = round(h * W / H); x = (w - nw) // 2; box = (x, 0, x + nw, h)
else:                                   # 縦が余る
    nh = round(w * H / W); y = (h - nh) // 2; box = (0, y, w, y + nh)
im.crop(box).resize((W, H), Image.LANCZOS).save(OUT, optimize=True)
print("元:", (w, h), "切り出し:", box, "→", OUT.name)
