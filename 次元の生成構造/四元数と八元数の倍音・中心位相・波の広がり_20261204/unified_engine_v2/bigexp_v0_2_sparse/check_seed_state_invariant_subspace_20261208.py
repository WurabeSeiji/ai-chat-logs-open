#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""種 (0,1,0) から育った状態で「異なる 2 対の間」のマスが厳密にゼロのまま残る理由を確かめる（2026-12-08）。

前段（check_seed_state_symmetry_20261208.py）で分かったこと：
  - 状態は su(3)（e1 を固定する g2 の部分）で不変（N = 8）。N = 64 では外側の g2 と内側の su(3) で不変。
  - su(3) で不変な 8 次元の 3 階テンソルの空間 V は 22 次元で、その中で「d = 1 かつ異なる 2 対の間」のマスに
    成分を持つ方向は 1 本だけ（Ψ とよぶ）。
確かめること（乱数は使わない）：
  (1) Ψ の成分を書き出す。
  (2) V の中で Ψ に直交する 21 次元の部分 W が、Tri で閉じているか。Tri は 3 次なので、W の正規直交基底
      w_a の全ての順序つきの組 (a, b, c) について、3 重線形形式 Tri(w_a, w_b, w_c)_{ijk} = Σ w_a[i,p,q] w_b[q,j,r] w_c[r,p,k]
      の Ψ 方向の成分が 0 かを調べる（21³ = 9,261 通り）。0 なら、W から出発した状態は Ψ の成分を持てない。
  (3) N = 8 の保存状態（512 ビット）の Ψ 方向の成分。
  (4) N = 64：外側の g2 で不変な 3 階テンソルの基底 U（次元を求める）と内側の V の基底で積の基底 U⊗V を作り、
      保存状態（512 ビット、τ = 2, 10, 36, 100）をその基底で展開する。展開の残差と、Ψ と組む係数が外側の
      どの不変テンソルに乗っているかを出す。
出力：runs/seed_state_invariant_subspace_20261208/summary.json
"""
import importlib.util
import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sym", HERE / "check_seed_state_symmetry_20261208.py")
sym = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sym)

OUT = HERE / "runs" / "seed_state_invariant_subspace_20261208"


def invariant_space(gens: np.ndarray) -> np.ndarray:
    """8×8 の生成子の組で不変な 3 階テンソル（長さ 512 のベクトル）の正規直交基底。"""
    I8 = np.eye(8)
    A = np.vstack([np.kron(np.kron(D, I8), I8) + np.kron(np.kron(I8, D), I8) + np.kron(np.kron(I8, I8), D)
                   for D in gens])
    _, s, vt = np.linalg.svd(A)
    return vt[np.sum(s > 1e-9):]


def tri3(a, b, c):
    return np.einsum("ipq,qjr,rpk->ijk", a, b, c)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    C = sym.octonion_table()
    g2 = sym.derivations(C)
    su3 = sym.restrict(g2, [1])
    V = invariant_space(su3)                      # 22 × 512
    cross = [i * 64 + j * 8 + k for i in range(8) for j in range(8) for k in range(8)
             if (i ^ j ^ k) == 1 and i // 2 != j // 2 and i // 2 != 0 and j // 2 != 0]
    # Ψ：V の中で cross に成分を持つ唯一の方向
    u, s, vt = np.linalg.svd(V[:, cross].T, full_matrices=True)   # (24 × 22)ᵀ
    coef_psi = vt[0]                               # cross 成分が最大の組合せ
    psi = coef_psi @ V
    psi /= np.linalg.norm(psi)
    W_coef = vt[1:]                                # cross 成分 0 の 21 方向
    W = W_coef @ V
    q, _ = np.linalg.qr(W.T)
    W = q.T                                        # 正規直交
    res = {"dim_V": int(len(V)), "dim_W": int(len(W)),
           "psi_weight_outside_cross": float(np.linalg.norm(np.delete(psi, cross))),
           "W_weight_on_cross_max": float(np.abs(W[:, cross]).max())}
    nzp = [(idx // 64, (idx // 8) % 8, idx % 8, round(float(psi[idx]), 6)) for idx in np.nonzero(np.abs(psi) > 1e-9)[0]]
    res["psi_entries"] = nzp
    print("dim V =", len(V), " dim W =", len(W), " Ψ outside cross:", res["psi_weight_outside_cross"], flush=True)
    print("Ψ entries (i, j, k, value):", nzp, flush=True)

    # (2) W の閉性
    Wt = W.reshape(-1, 8, 8, 8)
    P = psi.reshape(8, 8, 8)
    worst = 0.0
    for a in range(len(W)):
        for b in range(len(W)):
            ab = np.einsum("ipq,qjr->ipjr", Wt[a], Wt[b])
            for c in range(len(W)):
                t = np.einsum("ipjr,rpk->ijk", ab, Wt[c])
                worst = max(worst, abs(float(np.sum(t * P))))
    res["max_abs_psi_component_of_Tri_on_W_triples"] = worst
    print("max |<Ψ, Tri(w_a, w_b, w_c)>| over all 21^3 triples:", worst, flush=True)
    # 比較：Ψ を 1 つ含む組では Ψ 成分が出るか
    mix = max(abs(float(np.sum(tri3(P, Wt[a], Wt[b]) * P))) + abs(float(np.sum(tri3(Wt[a], P, Wt[b]) * P)))
              + abs(float(np.sum(tri3(Wt[a], Wt[b], P) * P))) for a in range(len(W)) for b in range(len(W)))
    res["max_psi_component_with_one_psi_factor"] = mix
    print("max Ψ component with one Ψ factor (for comparison):", mix, flush=True)

    # (3) N = 8 の保存状態
    for tau in sym.TAUS:
        f = sym.STATES[8] / f"state_tau_{tau:06d}.tri2"
        if f.exists():
            M = sym.load_state(f, 8).reshape(-1)
            res[f"N8_tau{tau}_psi_component_rel"] = float(abs(M @ psi) / np.linalg.norm(M))
            res[f"N8_tau{tau}_outside_V_rel"] = float(np.linalg.norm(M - V.T @ (V @ M)) / np.linalg.norm(M))
    print({k: f"{v:.2e}" for k, v in res.items() if k.startswith("N8_tau")}, flush=True)

    # (4) N = 64
    U = invariant_space(g2)                        # 外側：g2 不変
    res["dim_U_outer_g2_invariant"] = int(len(U))
    print("dim U (g2-invariant 3-tensors) =", len(U), flush=True)
    Ut = U.reshape(-1, 8, 8, 8)
    Vt = V.reshape(-1, 8, 8, 8)
    # 外側の不変テンソルの台（どのマスにあるか）を記録
    res["U_supports"] = [[(i, j, k, round(float(Ut[m][i, j, k]), 4)) for i in range(8) for j in range(8)
                          for k in range(8) if abs(Ut[m][i, j, k]) > 1e-9][:12] for m in range(len(U))]

    def prod(u, v):
        # i = 8 i1 + i2 の並びで、(i1 i2, j1 j2, k1 k2) → 64^3
        t = np.einsum("abc,ijk->aibjck", u, v)
        return t.reshape(64, 64, 64)

    basis = []
    labels = []
    for m in range(len(U)):
        for n in range(len(W)):
            basis.append(prod(Ut[m], Wt[n]).reshape(-1))
            labels.append((m, n))
        basis.append(prod(Ut[m], P).reshape(-1))
        labels.append((m, "psi"))
    B = np.array(basis)
    for tau in (2, 10, 36, 100):
        f = sym.STATES[64] / f"state_tau_{tau:06d}.tri2"
        if not f.exists():
            continue
        M = sym.load_state(f, 64).reshape(-1)
        c, *_ = np.linalg.lstsq(B.T, M, rcond=None)
        resid = float(np.linalg.norm(B.T @ c - M) / np.linalg.norm(M))
        psi_coef = {f"U{m}": float(abs(c[labels.index((m, "psi"))])) for m in range(len(U))}
        res[f"N64_tau{tau}"] = {"residual_rel": resid, "psi_coef_by_outer_invariant": psi_coef}
        print(64, tau, "residual", f"{resid:.2e}", "Ψ coefficients by outer invariant:",
              {k: f"{v:.3e}" for k, v in psi_coef.items()}, flush=True)
    # (5) Ψ だけを反転し、状態を保つ離散の操作を探す。
    #     Tri と交換する操作：3 本の脚すべてに同じ符号の対角行列 Q をかける操作 A_Q と、
    #     S(T)_ijk = s_j T_kji（s は八元数の共役の符号 (1,−1,…,−1)）。積表 C は S で不変、種は S で反転する。
    #     候補：A_Q と S∘A_Q（Q は 2^8 通り）。N = 8 の保存状態すべてを保ち、Ψ を −Ψ にするものを数える。
    sconj = np.array([1] + [-1] * 7, dtype=float)
    states8 = [sym.load_state(sym.STATES[8] / f"state_tau_{t:06d}.tri2", 8) for t in sym.TAUS
               if (sym.STATES[8] / f"state_tau_{t:06d}.tri2").exists()]
    found = []
    for mask in range(256):
        qd = np.array([-1.0 if (mask >> b) & 1 else 1.0 for b in range(8)])
        for useS in (False, True):
            def op(T):
                T2 = np.einsum("i,j,k,ijk->ijk", qd, qd, qd, T)
                if useS:
                    T2 = np.einsum("j,kji->ijk", sconj, T2)
                return T2
            ok_states = all(np.linalg.norm(op(Ms) - Ms) <= 1e-12 * np.linalg.norm(Ms) for Ms in states8)
            if not ok_states:
                continue
            flips_psi = np.linalg.norm(op(P) + P) <= 1e-12
            keeps_psi = np.linalg.norm(op(P) - P) <= 1e-12
            found.append({"Q_diag": [int(x) for x in qd], "with_S": useS, "flips_psi": bool(flips_psi),
                          "keeps_psi": bool(keeps_psi)})
    res["discrete_symmetries_of_N8_states"] = found
    print("discrete ops preserving all N=8 states:", len(found), flush=True)
    for x in found:
        print("   ", x, flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
