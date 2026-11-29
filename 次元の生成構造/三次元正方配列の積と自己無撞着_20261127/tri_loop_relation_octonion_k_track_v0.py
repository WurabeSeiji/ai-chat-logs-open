# -*- coding: utf-8 -*-
"""案 A 読出しの補助：k を先に足した K の実部（t の候補）を、粒子のサイトの頂点とほかの頂点で毎回比べる（τ は回数の添字のみ）。
粒子のサイトの頂点は、真空と K が違う頂点として毎回データから選ぶ（番号は記帳のみ）。"""
import numpy as np
from tri_loop_relation_octonion_k_readout_v0 import *

H, M8, _ = build_H_and_M8(O8)
D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
Uv = H / np.linalg.norm(H); Up = H + 0.16 * probe(D0, M8); Up /= np.linalg.norm(Up)
print(" 回 | 真空の Re K | 粒子状態：Re K の値（頂点数）| 粒子頂点の Re K / ほかの頂点の Re K | |K_im| 成分の値（粒子頂点）")
rat = []
for t in range(201):
    _, pv, _ = read(Uv); _, pp, _ = read(Up)
    rv = sorted(set(round(v["Ksum"][0], 6) for v in pv.values()))
    rp = {}
    for i, v in pp.items():
        rp.setdefault(round(v["Ksum"][0], 6), []).append(i)
    vals = sorted(rp.items(), key=lambda x: len(x[1]))
    if len(vals) == 2:
        (a, ga), (b, gb) = vals
        r = a / b
        rat.append(r)
        im = sorted(set(round(abs(x), 4) for i in ga for x in pp[i]["Ksum"][1:]))
        if t <= 12 or t % 20 == 0:
            print(f" {t:3d} | {rv} | {a:+.5f}（{len(ga)}）, {b:+.5f}（{len(gb)}）| {r:+.5f} | {im}")
    else:
        if t <= 12 or t % 20 == 0:
            print(f" {t:3d} | {rv} | {[(k, len(g)) for k, g in vals]}")
    Uv, _ = step(Uv); Up, _ = step(Up)
rat = np.array(rat)
print(f"比の統計（200 回）：平均 {rat.mean():+.4f}、標準偏差 {rat.std():.4f}、最小 {rat.min():+.4f}、最大 {rat.max():+.4f}")
