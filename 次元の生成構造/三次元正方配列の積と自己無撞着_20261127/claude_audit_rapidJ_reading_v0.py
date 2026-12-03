#!/usr/bin/env python3
"""速報 J の精読用の検算（Claude Code、2026-12-03）。乱数なし。

[1] 対照実験：検証 Z4 の Run 1・Run 2 を、SM 破れを入れない場合と入れた場合の両方で走らせ、
    世代比・CKM 角・各セクターのノルムを並べる。Z4 のスクリプト本体を読み込み、
    破れを入れる行と出力先だけを書き換えて実行する（計算の中身は変えない）。
[2] 114D 4 変数多項式の不動点を、本文の式から密な決定的格子（7^4 = 2401 点）で数え直す。
[3] 表 4（SM 破れ相の係数）を、ゲージ因子ごとの応答の C2 重み付き平均として分数で再現する。
[4] 2 C2(R) < C2(adj) の境界：Sp(2n) 基本表現と G2 の 7 を分数で確かめる。

出力: results/claude_audit_rapidJ_reading_v0.txt
"""
import math, re, sys, time
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
from scipy.optimize import root

HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "claude_audit_rapidJ_reading_v0.txt"
lines = []
def log(s=""):
    print(s, flush=True); lines.append(s)

t0 = time.time()
log("=" * 96)
log("速報 J 精読用の検算（Claude Code）")
log("=" * 96)

# ---------------------------------------------------------------- [3]
log("\n[3] 表 4 の再現：ゲージ因子ごとの応答を C2 で重み付き平均")
log("    因子 i の生成子に対する応答: 自己 3 次 = (1/2)C2adj_i - C2_total, ゲージ駆動 = -(1/2)C2adj_i")
log("    （U(1) は C2adj = 0）。重みは C2_i / C2_total。")
adj = {"SU3": Fr(3), "SU2": Fr(2), "U1": Fr(0)}
secs = [("d^c", Fr(4, 3), Fr(0), Fr(1, 15)), ("L", Fr(0), Fr(3, 4), Fr(3, 20)),
        ("Q", Fr(4, 3), Fr(3, 4), Fr(1, 60)), ("u^c", Fr(4, 3), Fr(0), Fr(4, 15)),
        ("e^c", Fr(0), Fr(0), Fr(3, 5))]
log(f"    {'sector':>6} | {'SU(3) 部':>8} | {'SU(2) 部':>8} | {'U(1) 部':>8} | {'平均（自己3次）':>14} | {'平均（ゲージ駆動）':>16}")
for name, c3, c2, c1 in secs:
    tot = c3 + c2 + c1
    parts = {"SU3": c3, "SU2": c2, "U1": c1}
    selfc = {k: (adj[k] / 2 - tot) if parts[k] != 0 else None for k in parts}
    avg_s = sum(parts[k] * selfc[k] for k in parts if parts[k] != 0) / tot
    avg_g = sum(parts[k] * (-adj[k] / 2) for k in parts if parts[k] != 0) / tot
    f = lambda x: "   -    " if x is None else f"{str(x):>8}"
    log(f"    {name:>6} | {f(selfc['SU3'])} | {f(selfc['SU2'])} | {f(selfc['U1'])} | {str(avg_s):>8} = {float(avg_s):+.6f} | {str(avg_g):>8} = {float(avg_g):+.6f}")
log("    Z4 ログの値: d^c +0.028571/-1.428571, L -0.066667/-0.833333, Q -0.790476/-1.309524,")
log("                 u^c -0.350000/-1.250000, e^c -0.600000/+0.000000")

# ---------------------------------------------------------------- [4]
log("\n[4] 2 C2(R) と C2(adj) の比較（T(基本)=1/2 の規格化）")
for n in (2, 3, 4):
    cadj = Fr(n + 1); cf = Fr(2 * n + 1, 4)
    log(f"    Sp({2*n}) 基本 {2*n}（擬実）: C2(adj)={cadj}, C2(R)={cf}, c3=(C2adj-2C2R)/2={ (cadj-2*cf)/2 }")
log(f"    G2 の 7（実）: C2(adj)=4, C2(R)=2, c3={(Fr(4)-2*Fr(2))/2}")
for N in (3, 4, 5, 6):
    cf = Fr(N * N - 1, 2 * N)
    log(f"    SU({N}) 基本: c3={(Fr(N)-2*cf)/2}")

# ---------------------------------------------------------------- [2]
log("\n[2] 114D 4 変数多項式（本文 §3 の式）の不動点を密な決定的格子から数え直す")
w = np.array([120.0, 216.0, 648.0, 2160.0])
def P(v):
    a, y5, y10, h = v
    return np.array([
        -2.5 * a**3 - 1.5 * y5**3 - 4.5 * y10**3,
        -2.5 * a * y5**2 + 0.1 * y5**3 - 12 * y10 * h**2,
        -2.5 * a * y10**2 - 1.1 * y10**3 - (4 * y5 + 8 * y10) * h**2,
        -2.4 * y10 * (y5 + y10) * h])
def res(z):
    v, lam = z[:4], z[4]
    return np.append(P(v) - lam * v, np.sum(w * v * v) - 1.0)
vals = (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0)
found = []
nseed = 0
for a in vals:
    for y5 in vals:
        for y10 in vals:
            for h in vals:
                v0 = np.array([a, y5, y10, h])
                if not np.any(v0):
                    continue
                nseed += 1
                v0 = v0 / math.sqrt(np.sum(w * v0 * v0))
                lam0 = float(np.sum(w * P(v0) * v0))
                sol = root(res, np.append(v0, lam0), tol=1e-14)
                if not sol.success or np.linalg.norm(res(sol.x)) > 1e-11:
                    continue
                v, lam = sol.x[:4].copy(), float(sol.x[4])
                # 対称性 v -> -v, h -> -h で代表を決める
                cands = []
                for s in (1, -1):
                    for sh in (1, -1):
                        u = s * v; u[3] *= sh
                        cands.append(tuple(np.round(u, 7) + 0.0))
                rep = max(cands)
                key = (round(lam, 9), rep)
                if all(abs(key[0] - k[0]) > 1e-8 or np.linalg.norm(np.array(key[1]) - np.array(k[1])) > 1e-5 for k in found):
                    found.append(key)
found.sort()
log(f"    種の数 = {nseed}、対称性（全体反転・h 反転）で割った不動点 = {len(found)} 族")
for lam, rep in found:
    sh = w * np.array(rep) ** 2
    log(f"      lam={lam:+.6e} | (a,y5,y10,h)=({rep[0]:+.5f},{rep[1]:+.5f},{rep[2]:+.5f},{rep[3]:+.5f}) | 配分=({sh[0]:.3f},{sh[1]:.3f},{sh[2]:.3f},{sh[3]:.3f})")

# ---------------------------------------------------------------- [1]
log("\n[1] 対照実験：Z4 の Run 1・Run 2 を SM 破れなし／ありで比較（Z4 本体を読み込んで実行）")
src = (HERE / "tri_loop_114d_sm_breaking_freeze_v0.py").read_text(encoding="utf-8")
# Run 2 の出力にノルムを足す（計算は変えない）
old_log = '''            log(
                f"    {n:3d} | {hc:6.4f} | {d2:9.3e} | {l2:9.3e} | {q2:9.3e} | {u2:9.3e} | {e2:9.3e} | {ang:9.4f}"
            )'''
new_log = '''            _nrm = [eig_ratios(_Y)[2] for _Y in (Ydc, YL, YQ, Yuc, Yec)]
            log(
                f"    {n:3d} | {hc:6.4f} | {d2:9.3e} | {l2:9.3e} | {q2:9.3e} | {u2:9.3e} | {e2:9.3e} | {ang:9.4f}"
                f" | a3={a3:+.4f} a2={a2:+.4f} | norms(dc,L,Q,uc,ec)=({_nrm[0]:.4f},{_nrm[1]:.4f},{_nrm[2]:.4f},{_nrm[3]:.4f},{_nrm[4]:.4f})"
            )'''
assert old_log in src
src = src.replace(old_log, new_log)
assert src.count("if n == 16:") == 1 and src.count("if n == 11:") == 1
def run_variant(tag, do_break):
    s = src
    if not do_break:
        s = s.replace("if n == 16:", "if False:").replace("if n == 11:", "if False:")
    captured = []
    g = {"__name__": "z4_variant", "__file__": str(HERE / "tri_loop_114d_sm_breaking_freeze_v0.py")}
    exec(compile(s, "z4_variant", "exec"), g)
    # 出力先を差し替える：Path.write_text を使っているので OUT を一時ファイルへ
    tmp = HERE / "results" / f"_claude_tmp_{tag}.txt"
    g["OUT"] = tmp
    g["main"]()
    txt = tmp.read_text(encoding="utf-8"); tmp.unlink()
    i = txt.index("--- Run 1")
    return txt[i:].rstrip()
for tag, flag in (("破れあり（元のまま、ノルム表示を追加）", True), ("破れなし（対照）", False)):
    log(f"\n  ===== {tag} =====")
    for ln in run_variant("brk" if flag else "nobrk", flag).splitlines():
        if ln.startswith("Elapsed"):
            continue
        log("  " + ln)

log(f"\nElapsed: {time.time() - t0:.1f} s")
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
