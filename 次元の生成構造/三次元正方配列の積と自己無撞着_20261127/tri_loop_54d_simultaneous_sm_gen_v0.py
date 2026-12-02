#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 O：フル 54 次元テンソル Tri(T) における
「SU(5) -> G_SM ゲージ破れ（X/Y 微小弱化）」と「3 世代 Z_3 質量分裂」の同時進化。

外から κ_2 を一切入れず、単一の κ でフル 54D 結晶 U* から出発したとき、
ダウンクォーク 3 世代 (y_{3d,1}, y_{3d,2}, y_{3d,3}) と
レプトン 3 世代 (y_{2L,1}, y_{2L,2}, y_{2L,3}) の階層が
SU(5) 破れに伴って自動的にどう分裂するかを直接計測する。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

import hexagon_exp6_54d_kappa_v0 as m
from tri_loop_42d_sm_matrix_map_v0 import build_sm_generators, real10

OUT = "results/tri_loop_54d_simultaneous_sm_gen_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification O: Simultaneous SU(5)->G_SM breaking & 3-generation splitting in FULL 54D Tri")
    log("=" * 98)

    gens = build_sm_generators()  # 0..7: su3, 8..10: su2, 11: u1, 12..23: XY
    f24 = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f24[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))
    R10 = [real10(g) for g in gens]

    idx_su3 = set(range(0, 8))
    idx_su2 = set(range(8, 11))
    idx_u1 = {11}
    idx_xy = set(range(12, 24))
    idx_d = [0, 1, 2, 5, 6, 7]
    idx_L = [3, 4, 8, 9]

    # ゲージ基底 5 種
    Bf3 = np.zeros((54, 54, 54))
    Bf2 = np.zeros((54, 54, 54))
    Bf3X = np.zeros((54, 54, 54))
    Bf2X = np.zeros((54, 54, 54))
    Bf1X = np.zeros((54, 54, 54))
    for a in range(24):
        for b in range(24):
            for c in range(24):
                val = f24[a, b, c]
                if abs(val) < 1e-14:
                    continue
                s = {a, b, c}
                if s <= idx_su3:
                    Bf3[a, b, c] = val
                elif s <= idx_su2:
                    Bf2[a, b, c] = val
                elif len(s & idx_xy) == 2:
                    if s & idx_su3:
                        Bf3X[a, b, c] = val
                    elif s & idx_su2:
                        Bf2X[a, b, c] = val
                    elif s & idx_u1:
                        Bf1X[a, b, c] = val

    # 世代 c=0,1,2 ごとの物質基底: B3d[c], B1d[c], B2L[c], B1L[c], BXm[c]
    def make_mat54_gen(gauge_set, mask_rows, mask_cols, cp):
        T = np.zeros((54, 54, 54))
        mask = np.zeros((10, 10))
        for i in mask_rows:
            for j in mask_cols:
                mask[i, j] = 1.0
        o = 24 + 10 * cp
        for a in gauge_set:
            M = -(R10[a] * mask)
            T[a, o:o+10, o:o+10] += M
            T[o:o+10, o:o+10, a] += M
            T[o:o+10, a, o:o+10] -= M
        return T

    B3d = [make_mat54_gen(idx_su3, idx_d, idx_d, c) for c in range(3)]
    B1d = [make_mat54_gen(idx_u1, idx_d, idx_d, c) for c in range(3)]
    B2L = [make_mat54_gen(idx_su2, idx_L, idx_L, c) for c in range(3)]
    B1L = [make_mat54_gen(idx_u1, idx_L, idx_L, c) for c in range(3)]
    BXm = [make_mat54_gen(idx_xy, idx_d, idx_L, c) + make_mat54_gen(idx_xy, idx_L, idx_d, c) for c in range(3)]

    n_f3 = float(np.vdot(Bf3, Bf3))
    n_f2 = float(np.vdot(Bf2, Bf2))
    n_3d = float(np.vdot(B3d[0], B3d[0]))
    n_2L = float(np.vdot(B2L[0], B2L[0]))
    n_1L = float(np.vdot(B1L[0], B1L[0]))

    def run_case(label, kap, eps_sm, eps_gen, phi_frac, n_steps=45):
        phi = phi_frac * np.pi
        d_gen = sorted([np.cos(2.0 * np.pi * k / 3.0 + phi) for k in range(3)], reverse=True)
        # 初期状態: U* (-0.6 gauge, +1.0 matter) に X/Y 弱化 (1 - eps_sm) と 3 世代摂動 (1 + eps_gen * d_gen[c])
        T = -0.6 * (Bf3 + Bf2 + (1.0 - eps_sm) * (Bf3X + Bf2X + Bf1X))
        for c in range(3):
            w = 1.0 + eps_gen * d_gen[c]
            T = T + w * (B3d[c] + B1d[c] + B2L[c] + B1L[c] + (1.0 - eps_sm) * BXm[c])
        T = T / np.linalg.norm(T)

        log(f"\n--- {label} (kappa={kap}, eps_sm={eps_sm:.0e}, eps_gen={eps_gen:.0e}, phi={phi_frac:.2f}*pi) ---")
        log(f"   {'step':>4s} | {'a3/a2':>7s} | {'sin2_tW':>8s} || {'[d^c] y2/y1':>11s} | {'[d^c] y3/y1':>11s} || {'[L] y2/y1':>11s} | {'[L] y3/y1':>11s} | {'(y2/y1)_L/(y2/y1)_d':>19s}")
        log("   " + "-" * 96)
        for n in range(1, n_steps + 1):
            tr = m.tri(T)
            n_tr = float(np.linalg.norm(tr))
            sgn = 1.0 if float(np.vdot(tr, T)) >= 0 else -1.0
            T = (1.0 - kap) * T + kap * (sgn * tr / n_tr)
            T = T / np.linalg.norm(T)
            if n in (1, 5, 10, 15, 20, 25, 30, 35, 40, 45):
                a3 = float(np.vdot(T, Bf3)) / n_f3
                a2 = float(np.vdot(T, Bf2)) / n_f2
                yd = [float(np.vdot(T, B3d[c])) / n_3d for c in range(3)]
                yL = [float(np.vdot(T, B2L[c])) / n_2L for c in range(3)]
                y1L = [float(np.vdot(T, B1L[c])) / n_1L for c in range(3)]
                r_a32 = a3 / a2 if abs(a2) > 1e-12 else np.nan
                s2w = (0.6 * y1L[0]**2) / (yL[0]**2 + 0.6 * y1L[0]**2) if (yL[0]**2 + 0.6 * y1L[0]**2) > 1e-24 else np.nan
                rd21 = yd[1] / yd[0] if abs(yd[0]) > 1e-15 else np.nan
                rd31 = yd[2] / yd[0] if abs(yd[0]) > 1e-15 else np.nan
                rL21 = yL[1] / yL[0] if abs(yL[0]) > 1e-15 else np.nan
                rL31 = yL[2] / yL[0] if abs(yL[0]) > 1e-15 else np.nan
                ratio_Ld = rL21 / rd21 if (abs(rd21) > 1e-15 and not np.isnan(rL21)) else np.nan
                log(f"   {n:4d} | {r_a32:7.3f} | {s2w:8.5f} || {rd21:11.4e} | {rd31:11.4e} || {rL21:11.4e} | {rL31:11.4e} | {ratio_Ld:19.5f}")

    # Case 1: 同程度の微小摂動 (eps_sm = 1e-3, eps_gen = 1e-3)
    run_case("Case 1: Equal breaking seeds", 0.25, 1e-3, 1e-3, 0.25, n_steps=45)
    # Case 2: ゲージ破れが先 (eps_sm = 1e-2, eps_gen = 1e-3)
    run_case("Case 2: Gauge breaking leads", 0.25, 1e-2, 1e-3, 0.25, n_steps=45)
    # Case 3: Part XI レプトン κ_1 = 0.4832 での同時進化
    run_case("Case 3: Part XI kappa_1=0.4832", 0.4832, 1e-3, 1e-3, 0.25, n_steps=30)

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
