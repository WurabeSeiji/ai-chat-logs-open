#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""O8^{\otimes K} (K = 1, 2, 3; N = 8, 64, 512) まわりの 2 歩ヤコビアン解析（2026-12-09）。

目的:
  Tri(T)_{ijk} = sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk} において、
  T_0 = O8^{\otimes K} は周期 2（Tri(O8) = 6 * O8_tilde、Tri^2(O8) = 6^4 * O8）である。
  T_0 のまわりで線形化した 1 歩ヤコビアン L = L^(1) + L^(2) + L^(3) の各成分 L^(m) は
  テンソル積上で厳密に分解する：
    L^(m)_{X \otimes Y}(U \otimes V) = L^(m)_X(U) \otimes L^(m)_Y(V)

  外側・中間の 1 マス種 (0,0,0) は G_2 不変な 5 次元部分空間 {A0, B1, B2, B3, Phi} に閉じ、
  内側の種 (0,1,0) は O8 と (0,1,0) から生成される 1 因子部分空間に閉じる。
  これを用いて K = 1 (N=8), K = 2 (N=64), K = 3 (N=512) の 2 歩ヤコビアン
    J_K = (1 / 6^{4K}) * L_{T_1} @ L_{T_0}
  を厳密に構成・対角化し、不安定固有値（1 歩あたり倍率 |\lambda|^{1/2} > 1）、
  固有モードの空間局在性（外側一様 vs 局在）および内側構造（C vs C^3）、
  ならびに 1 マス種・一様種の各モードへの射影係数を算出する。

出力:
  runs/jacobian_o8_kron_20261209/summary.json
  runs/jacobian_o8_kron_20261209/eigenvalues_K1_K2_K3.tsv
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import platform
import sys

import numpy as np

sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
REF_DIR = HERE.parents[2] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(REF_DIR))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

OUT = HERE / "runs" / "jacobian_o8_kron_20261209"


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_o8_and_tilde() -> tuple[np.ndarray, np.ndarray]:
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    Tri = np.einsum("ipq,qjr,rpk->ijk", O8, O8, O8)
    O8_tilde = Tri / 6.0  # exact +-1 with j==0 sign flipped
    assert np.allclose(np.abs(O8_tilde), np.abs(O8))
    Tri2 = np.einsum("ipq,qjr,rpk->ijk", O8_tilde, O8_tilde, O8_tilde)
    assert np.allclose(Tri2, 6.0 * O8)
    return O8, O8_tilde


def L_m(T: np.ndarray, U: np.ndarray, m: int) -> np.ndarray:
    if m == 1:
        return np.einsum("ipq,qjr,rpk->ijk", U, T, T)
    if m == 2:
        return np.einsum("ipq,qjr,rpk->ijk", T, U, T)
    if m == 3:
        return np.einsum("ipq,qjr,rpk->ijk", T, T, U)
    raise ValueError(m)


def build_g2_outer_basis(O8: np.ndarray) -> tuple[list[str], np.ndarray]:
    """5D G2-invariant orthonormal basis on R^{8^3} spanning O8 and E_{(0,0,0)}."""
    names = ["A0", "B1_0mm", "B2_m0m", "B3_mm0", "Phi_fano"]
    vecs = []
    for name in names:
        v = np.zeros((8, 8, 8), dtype=np.float64)
        for i in range(8):
            for j in range(8):
                for k in range(8):
                    if O8[i, j, k] == 0:
                        continue
                    if name == "A0" and i == 0 and j == 0 and k == 0:
                        v[i, j, k] = O8[i, j, k]
                    elif name == "B1_0mm" and i == 0 and j > 0 and k > 0:
                        v[i, j, k] = O8[i, j, k]
                    elif name == "B2_m0m" and i > 0 and j == 0 and k > 0:
                        v[i, j, k] = O8[i, j, k]
                    elif name == "B3_mm0" and i > 0 and j > 0 and k == 0:
                        v[i, j, k] = O8[i, j, k]
                    elif name == "Phi_fano" and i > 0 and j > 0 and k > 0:
                        v[i, j, k] = O8[i, j, k]
        v /= np.linalg.norm(v)
        vecs.append(v.reshape(-1))
    B = np.stack(vecs, axis=1)  # (512, 5)
    return names, B


def build_inner_closed_basis(O8: np.ndarray, O8_tilde: np.ndarray) -> np.ndarray:
    """Build exact orthonormal basis of smallest subspace closed under L^(m)_{O8} and L^(m)_{O8_tilde}
    containing O8 and E_{(0,1,0)}."""
    E010 = np.zeros((8, 8, 8), dtype=np.float64)
    E010[0, 1, 0] = 1.0
    seeds = [O8.reshape(-1), E010.reshape(-1)]
    # Gram-Schmidt closure
    Q = []
    for s in seeds:
        v = s.copy()
        for q in Q:
            v -= np.dot(v, q) * q
        n = np.linalg.norm(v)
        if n > 1e-12:
            Q.append(v / n)

    idx = 0
    while idx < len(Q):
        U = Q[idx].reshape(8, 8, 8)
        idx += 1
        for T in (O8, O8_tilde):
            for m in (1, 2, 3):
                W = L_m(T, U, m).reshape(-1)
                for q in Q:
                    W -= np.dot(W, q) * q
                n = np.linalg.norm(W)
                if n > 1e-10:
                    Q.append(W / n)
    return np.stack(Q, axis=1)  # (512, d_in)


def restrict_Lm(T: np.ndarray, B: np.ndarray, m: int) -> tuple[np.ndarray, float]:
    """Compute B^T L^(m)_T B and verify exact closure residual."""
    d = B.shape[1]
    M = np.zeros((d, d), dtype=np.float64)
    max_res = 0.0
    for col in range(d):
        U = B[:, col].reshape(8, 8, 8)
        W = L_m(T, U, m).reshape(-1)
        coords = B.T @ W
        M[:, col] = coords
        res = np.linalg.norm(W - B @ coords) / (np.linalg.norm(W) + 1e-30)
        if res > max_res:
            max_res = res
    return M, float(max_res)


def kron_list(mats: list[np.ndarray]) -> np.ndarray:
    res = mats[0]
    for mat in mats[1:]:
        res = np.kron(res, mat)
    return res


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    O8, O8_tilde = build_o8_and_tilde()

    g2_names, B_out = build_g2_outer_basis(O8)
    B_in = build_inner_closed_basis(O8, O8_tilde)
    d_out = B_out.shape[1]
    d_in = B_in.shape[1]
    print(f"Subspace dims: d_out (G2) = {d_out}, d_in (closed from O8, E010) = {d_in}")

    # Restrict L^(m) on outer (5D) and inner (d_in) for both O8 and O8_tilde
    Lm_out_0, Lm_out_1 = {}, {}
    Lm_in_0, Lm_in_1 = {}, {}
    max_closure_res = 0.0
    for m in (1, 2, 3):
        Lm_out_0[m], r1 = restrict_Lm(O8, B_out, m)
        Lm_out_1[m], r2 = restrict_Lm(O8_tilde, B_out, m)
        Lm_in_0[m], r3 = restrict_Lm(O8, B_in, m)
        Lm_in_1[m], r4 = restrict_Lm(O8_tilde, B_in, m)
        max_closure_res = max(max_closure_res, r1, r2, r3, r4)
    print(f"Max closure residual across all L^(m): {max_closure_res:.3e}")
    assert max_closure_res < 1e-12

    # Key vectors in B_out and B_in
    v_O8_out = B_out.T @ O8.reshape(-1)
    v_O8_out_unit = v_O8_out / np.linalg.norm(v_O8_out)
    v_E000_out = np.zeros(d_out)
    v_E000_out[0] = 1.0  # A0 = E_{(0,0,0)}

    E010 = np.zeros((8, 8, 8), dtype=np.float64)
    E010[0, 1, 0] = 1.0
    v_E010_in = B_in.T @ E010.reshape(-1)

    # Masks on B_in for pureC (a,b,c < 2) vs C^3 (not pureC)
    mask_pureC = np.zeros(512, dtype=np.float64)
    for i in range(8):
        for j in range(8):
            for k in range(8):
                if i < 2 and j < 2 and k < 2:
                    mask_pureC[64 * i + 8 * j + k] = 1.0
    P_pureC_in = B_in.T @ (mask_pureC[:, None] * B_in)  # projector onto pureC within B_in

    summary = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "script": pathlib.Path(__file__).name,
        "script_sha256": sha256(pathlib.Path(__file__)),
        "d_out": d_out,
        "d_in": d_in,
        "max_closure_residual": max_closure_res,
        "K_results": {},
    }

    tsv_lines = [
        "\t".join([
            "K", "N", "rank", "eig_abs", "per_step_rate", "eig_real", "eig_imag",
            "outer_uniform_frac", "inner_pureC_frac", "seed1cell_proj_abs", "seed_uniform_proj_abs"
        ])
    ]

    for K in (1, 2, 3):
        N = 8 ** K
        # L0 = sum_m L^(m)_{O8}^{\otimes K} / 6^K, L1 = sum_m L^(m)_{O8_tilde}^{\otimes K} / 6^K
        # Wait: Tri(O8^{\otimes K}) = 6^K O8_tilde^{\otimes K}, and Tri(O8_tilde^{\otimes K}) = 6^K O8^{\otimes K}.
        # So normalized 1-step Jacobian at tau=0->1 is L0 / 6^K, and at tau=1->2 is L1 / 6^K.
        # Thus normalized 2-step Jacobian J_K = (L1 @ L0) / 6^{2K}!
        # Wait: check scaling! Tri(c * O8) = c^3 * 6 * O8_tilde, so L(O8) = 3 * 6 * O8_tilde -> eigenvalue on O8 is 3!
        # Let's check: L0 @ O8 = 3 * 6^K * O8_tilde, L1 @ O8_tilde = 3 * 6^K * O8 -> J_K @ O8 = 9 * O8 (radial mode 3^2 = 9)!
        # So tangential modes (orthogonal to radial O8^{\otimes K}) grow relative to background iff |lambda| > 1!
        # Wait: if background scales by 6^K per step (factor 6^{2K} per 2 steps), then dividing by 6^{2K} makes
        # the background-preserving radial mode have eigenvalue 3^2 = 9, and any perturbation U with J_K U = lambda U
        # has ||U(tau+2)|| / ||bg(tau+2)|| = |lambda| * ||U(tau)|| / ||bg(tau)||!
        # Verify: Tri(bg + eps*U) = 6^K bg_tilde + eps * L0(U) -> ratio is (eps * L0(U)) / 6^K! YES!
        scale1 = 6.0 ** K
        mats0 = []
        mats1 = []
        for m in (1, 2, 3):
            factors0 = [Lm_out_0[m]] * (K - 1) + [Lm_in_0[m]]
            factors1 = [Lm_out_1[m]] * (K - 1) + [Lm_in_1[m]]
            mats0.append(kron_list(factors0))
            mats1.append(kron_list(factors1))
        L0 = sum(mats0) / scale1
        L1 = sum(mats1) / scale1
        J_K = L1 @ L0

        # Projectors in K-factor space
        # Outer-uniform projector: (v_O8_out_unit v_O8_out_unit^T)^{\otimes (K-1)} \otimes I_{d_in}
        if K == 1:
            P_unif = np.eye(d_in)
            P_pureC = P_pureC_in
            seed_1cell = v_E010_in
            seed_unif = v_E010_in
        else:
            P1_u = np.outer(v_O8_out_unit, v_O8_out_unit)
            P_unif = kron_list([P1_u] * (K - 1) + [np.eye(d_in)])
            P_pureC = kron_list([np.eye(d_out)] * (K - 1) + [P_pureC_in])
            seed_1cell = kron_list([v_E000_out] * (K - 1) + [v_E010_in])
            seed_unif = kron_list([v_O8_out_unit] * (K - 1) + [v_E010_in])

        eigvals, eigvecs = np.linalg.eig(J_K)
        # Dual (left) eigenvectors via inverse of eigvecs for exact modal projections
        try:
            V_inv = np.linalg.inv(eigvecs)
            proj_1cell = V_inv @ seed_1cell
            proj_unif = V_inv @ seed_unif
        except np.linalg.LinAlgError:
            proj_1cell = np.full(len(eigvals), np.nan)
            proj_unif = np.full(len(eigvals), np.nan)

        order = np.argsort(-np.abs(eigvals))
        unstable = []
        for rank, idx in enumerate(order, 1):
            ev = eigvals[idx]
            ev_abs = float(np.abs(ev))
            if ev_abs <= 1.0 + 1e-9 and rank > 15:
                break
            v = eigvecs[:, idx]
            v = v / np.linalg.norm(v)
            u_frac = float(np.real(np.vdot(v, P_unif @ v)))
            c_frac = float(np.real(np.vdot(v, P_pureC @ v)))
            p1 = float(np.abs(proj_1cell[idx])) if np.isfinite(proj_1cell[idx]) else None
            pu = float(np.abs(proj_unif[idx])) if np.isfinite(proj_unif[idx]) else None
            rec = {
                "rank": rank,
                "eig_abs": ev_abs,
                "per_step_rate": float(np.sqrt(ev_abs)),
                "eig_real": float(np.real(ev)),
                "eig_imag": float(np.imag(ev)),
                "outer_uniform_frac": u_frac,
                "inner_pureC_frac": c_frac,
                "seed1cell_proj_abs": p1,
                "seed_uniform_proj_abs": pu,
            }
            if ev_abs > 1.0 + 1e-6 or rank <= 15:
                unstable.append(rec)
                tsv_lines.append(
                    "\t".join([
                        str(K), str(N), str(rank), f"{ev_abs:.8f}", f"{np.sqrt(ev_abs):.8f}",
                        f"{np.real(ev):.8f}", f"{np.imag(ev):.8f}",
                        f"{u_frac:.6f}", f"{c_frac:.6f}",
                        "" if p1 is None else f"{p1:.6e}",
                        "" if pu is None else f"{pu:.6e}",
                    ])
                )

        n_unstable_gt1 = int(np.sum(np.abs(eigvals) > 1.0 + 1e-6))
        # Count unstable modes by outer_uniform vs non-uniform
        n_unst_unif = sum(1 for r in unstable if r["eig_abs"] > 1.0 + 1e-6 and r["outer_uniform_frac"] > 0.99)
        n_unst_nonunif = sum(1 for r in unstable if r["eig_abs"] > 1.0 + 1e-6 and r["outer_uniform_frac"] <= 0.99)

        # Also simulate exact linearized trajectory of seed_1cell for tau = 0..20 to verify against engine!
        u_lin = seed_1cell.copy()
        lin_norms = [float(np.linalg.norm(u_lin))]
        for step in range(1, 21):
            u_lin = (L0 @ u_lin) if (step % 2 == 1) else (L1 @ u_lin)
            lin_norms.append(float(np.linalg.norm(u_lin)))

        summary["K_results"][str(K)] = {
            "N": N,
            "dim": int(J_K.shape[0]),
            "n_unstable_gt1": n_unstable_gt1,
            "n_unstable_outer_uniform": n_unst_unif,
            "n_unstable_outer_nonuniform": n_unst_nonunif,
            "top_modes": unstable[:25],
            "lin_1cell_norm_tau0_2_10_20": {
                "0": lin_norms[0], "2": lin_norms[2], "10": lin_norms[10], "20": lin_norms[20],
                "ratio_2_to_10": lin_norms[10] / lin_norms[2],
                "ratio_10_to_20": lin_norms[20] / lin_norms[10],
            },
        }
        print(f"\n=== K={K} (N={N}, dim={J_K.shape[0]}) | unstable(>1): total={n_unstable_gt1} (outer_unif={n_unst_unif}, outer_nonunif={n_unst_nonunif}) ===")
        for r in unstable[:15]:
            print(
                f"  #{r['rank']:2d} |lam|={r['eig_abs']:9.5f} (rate={r['per_step_rate']:7.4f}/step, re={r['eig_real']:+9.5f}) "
                f"| out_unif={r['outer_uniform_frac']:.3f} in_C={r['inner_pureC_frac']:.3f} "
                f"| proj_1cell={r['seed1cell_proj_abs']:.3e} proj_unif={r['seed_uniform_proj_abs']:.3e}"
            )

    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    (OUT / "eigenvalues_K1_K2_K3.tsv").write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")
    print("\nSAVED to", OUT)


if __name__ == "__main__":
    main()
