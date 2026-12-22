#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：毎歩そろえ直して捨てていた「全体の大きさの伸び」を測る。形が保たれているあいだと、壊れた・落ち着いたあとで違うか。2026-12-22
Tri は 3 次の同次式なので、大きさ |T| の対数 ℓ は ℓ' = 3ℓ + ln g、g = |Tri(T)| / |T|³（形だけで決まる）。g が大きい形ほど、全体が速く大きくなる。
  そろえ直しは比を変えないので、同日の走行の写像 F をそのまま使い、g を別に記録する。
V = Σ_{a,p} tr(M_a M_p M_a M_p) / |T|⁴（tetra。Tri は、転置を含む双一次形式についての V の勾配）も書く。符号つき。
対象: 粒 1 つ（減衰なし、乱れ 2^-20 と 2^-8）、三角形の粒 3 つ（減衰なし、乱れ 0 と 2^-20）、三角形・減衰つき κ = 1/4（乱れ 2^-20）。乱数なし。
出力: results/<このファイル名>.txt
"""
import importlib.util, pathlib, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("t", HERE / "run_three_pairs_of_blocks_with_quaternion_unit_plates_on_a_triangle_a_chain_or_apart_two_body_and_three_body_phases_with_and_without_damping_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
out = ["g = |Tri(T)| / |T|^3 (rank-1 state: g = 1, the largest possible for a real T by Cauchy-Schwarz); V = tetra / |T|^4"]
def go(name, M, k, e, steps, marks):
    M = M + e * R.noise(M.shape); M /= np.linalg.norm(M); line, G = [], []
    for t in range(steps + 1):
        x = R.tri(M); g = np.linalg.norm(x); G.append(g)
        if t in marks:
            V = sum(np.trace(M[a] @ M[p] @ M[a] @ M[p]) for a in range(len(M)) for p in range(len(M)))
            line.append(f"{t}: g {g:.6f} V {V:+.6f}")
        M = (1 - k) * M + k * x / g; M /= np.linalg.norm(M)
    d = np.diff(G)
    out.append(f"{name}\n   " + "  ".join(line) + f"\n   steps where g goes down by more than 1e-9: {int((d < -1e-9).sum())} of {steps}; g smallest {min(G):.6f}, largest {max(G):.6f}, at the end {G[-1]:.6f}")
r = np.radians
one = R.make([(0, 1)], [0], [0], 3, 5); ring = R.make(R.LAY["ring"], r([50, 0, 0]), -r([50, 0, 0]), 3)
mk = (0, 2, 6, 10, 14, 20, 50, 100, 400, 2000)
go("one pair, no damping, disturbance 2^-20", one, 1, 2.0 ** -20, 2000, mk)
go("one pair, no damping, disturbance 2^-8", one, 1, 2.0 ** -8, 2000, mk)
go("triangle Phi 50, no damping, no disturbance", ring, 1, 0, 24, mk)
go("triangle Phi 50, no damping, disturbance 2^-20", ring, 1, 2.0 ** -20, 400, mk)
go("triangle Phi 50, kappa 1/4, disturbance 2^-20", ring, .25, 2.0 ** -20, 400, mk)
print("\n".join(out)); (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text("\n".join(out) + "\n", encoding="utf-8")
