#!/usr/bin/env python3
"""速報 J 修正版の精読用の検算その 2（Claude Code、2026-12-03）。乱数なし。

[A] 勝者は初期値で変わるか：114D 4 変数多項式（本文 §3、h = 0）で G_kappa を反復し、
    初期の 5 と 10 のノルム二乗配分を振って、最後にどちらが残るかを調べる。
[B] 負けた側の減衰率：独立監査の対照データ（破れなし Run 2）から、10 のノルムの 1 段あたりの比を読む。
    Tri は 3 次なので、小さくなった成分は Tri からの駆動を失い、G_kappa の (1-kappa) T の項だけで
    形を保ったまま減衰するはず（1 段あたり 1-kappa）。

出力: results/claude_audit_rapidJ_basin_v0.txt
"""
import csv, math
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "claude_audit_rapidJ_basin_v0.txt"
lines = []
def log(s=""):
    print(s, flush=True); lines.append(s)
w = np.array([120.0, 216.0, 648.0, 2160.0])
def P(v):
    a, y5, y10, h = v
    return np.array([-2.5*a**3 - 1.5*y5**3 - 4.5*y10**3,
                     -2.5*a*y5**2 + 0.1*y5**3 - 12*y10*h**2,
                     -2.5*a*y10**2 - 1.1*y10**3 - (4*y5 + 8*y10)*h**2,
                     -2.4*y10*(y5 + y10)*h])
def nrm(v): return math.sqrt(float(np.sum(w*v*v)))
log("=" * 92)
log("速報 J 修正版の検算その 2：勝者の初期値依存と、負けた側の減衰率")
log("=" * 92)
log("\n[A] 4 変数多項式（h = 0, a < 0, y5 > 0, y10 > 0）での G_kappa 反復。")
log("    初期配分：ゲージ a に 0.16、残り 0.84 を 5 と 10 に分ける。s10 = 10 の取り分（ノルム二乗）。")
log("    300 段後の配分 (a, 5, 10) を示す。")
for kappa in (0.15, 0.20, 0.24, 0.30, 0.4832):
    log(f"\n    kappa = {kappa}")
    for s10 in (0.42, 0.60, 0.70, 0.74, 0.76, 0.78, 0.80, 0.82, 0.835):
        s5 = 0.84 - s10
        v = np.array([-math.sqrt(0.16/120), math.sqrt(s5/216), math.sqrt(s10/648), 0.0])
        for n in range(300):
            p = P(v)
            v = (1-kappa)*v + kappa*p/nrm(p)
            v = v/nrm(v)
        sh = w*v*v
        win = "5 が残る" if sh[1] > 0.5 else ("10 が残る" if sh[2] > 0.5 else "共存・未決")
        log(f"      初期 (5, 10) = ({s5:.3f}, {s10:.3f}) -> 300 段後 (a, 5, 10) = ({sh[0]:.3f}, {sh[1]:.3f}, {sh[2]:.3f})  {win}")
log("\n[B] 破れなし対照（Run 2, kappa = 0.20）での 10 のノルムの 1 段あたりの比")
f = HERE / "results" / "rapidJ_data" / "fig5_114d_control_nobreak.csv"
rows = list(csv.DictReader(open(f, encoding="utf-8")))
log(f"    列: {list(rows[0].keys())}")
key = "nQ" if "nQ" in rows[0] else None
if key:
    prev = None
    for r in rows:
        n = int(float(r["n"])); x = float(r[key])
        if prev and n in (5, 10, 15, 20, 25, 30, 35, 40):
            log(f"      n = {n:2d}: ||Y_Q|| = {x:.6e}, 前段との比 = {x/prev:.5f}")
        prev = x
    log("    1 - kappa = 0.80000")
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
