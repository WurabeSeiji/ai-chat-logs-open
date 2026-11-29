# -*- coding: utf-8 -*-
"""φ・θ 読出し v0 の補助：粒子が残す φ（真空の φ と別の値）を、更新の回数ごとに長く追う（τ は回数の添字のみ）。
真空の φ は全頂点で同じ 1 値（とその和差）なので、それ以外の値を「粒子の φ」として記録する。
あわせて、直交（|k|=1）の対での k の実部 −tanh φ と、虚部（読める側）sech φ を記録する。"""
import numpy as np
from tri_loop_relation_phi_theta_readout_v0 import *

def particle_phis(U):
    V = U.transpose(0, 2, 1); nrm = np.linalg.norm(V, axis=2); ok = nrm > REL_TOL * nrm.max()
    L = np.where(ok, np.log(np.where(ok, nrm, 1.0)), np.nan)
    st = [i for i in range(64) if ok[i].any()]
    vals = []
    for i in st:
        kk = [k for k in st if ok[i, k]]
        Vu = V[i, kk] / nrm[i, kk][:, None]; G = Vu @ Vu.T
        for a in range(len(kk)):
            for b in range(a + 1, len(kk)):
                if abs(G[a, b]) < 1e-6:
                    vals.append(abs(L[i, kk[a]] - L[i, kk[b]]))
    v = np.unique(np.round(vals, 6))
    return v

O8 = np.array(make_mult_table(8), dtype=np.float64)
H, M8, _ = build_H_and_M8(O8)
D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
Q4 = np.zeros((8, 8, 8))
for a in range(4):
    for b in range(4):
        Q4[a, b, :4] = O8[a, b, :4]
for nm, U0 in [("真空", H), ("P4", H + 0.16 * probe(D0, M8)), ("P_H4", H + 0.16 * probe(Q4, M8))]:
    U = U0 / np.linalg.norm(U0)
    print(f"■ {nm}：直交の対の |φ| の値の種類（0 と真空の値 φ_vac、その和差を含む）")
    for t in range(301):
        if t in (0, 1, 2, 5, 10, 20, 40, 60, 80, 100, 150, 200, 250, 300):
            v = particle_phis(U)
            small = v[(v > 1e-6) & (v < 0.3)]
            print(f"  {t:3d} 回：種類 {len(v)}、小さい値 {', '.join(f'{x:.6f}' for x in small)}"
                  + ("" if len(small) == 0 else f"  →  tanh {', '.join(f'{np.tanh(x):.5f}' for x in small)}"))
        U, n = step(U)
    print(f"  最後の規格化前ノルム {n:.6f}")
