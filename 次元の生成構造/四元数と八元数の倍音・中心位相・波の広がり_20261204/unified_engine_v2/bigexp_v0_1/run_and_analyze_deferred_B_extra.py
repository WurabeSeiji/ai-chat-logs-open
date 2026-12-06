#!/usr/bin/env python3
"""
Deferred Additional Experiment B (Extra N=64 Readouts on bigexp_v0_1, 256 & 512-bit):
  B3: Part 4 Electroweak Higgs Probe H + 0.16 * P4_4 for tau = 40, 200, 1,000 steps:
      ||W_1(U)|| = ||W_2(U)|| = ||W_3(U)|| degeneracy vs residual 8D SU(3) norm.
  B4: 11/30 Synthesis Vacuum Curvature Radius R_0 (|sum z_C^2| vs sum |z_C|^2)
      on 256-bit vs 512-bit precipitated H = O_8 otimes M_8 (from exact O_8 otimes O_8 + 1e-4*e_{0,1,0} at tau=200).
  B5: Rapid Report 5 4-Class Metric Distortion (site A=0 probe, eps=0.16, tau=40, 200)
      & 16-Vertex Log-Distance MDS Gram Signature on 256-bit vs 512-bit.
"""

from __future__ import annotations
import json
import os
import subprocess
import sys
import time
import mpmath
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_part4_electroweak_parity_v0 import build_site_probe, apply_outer_gen
from tri_loop_sr_and_coord_audit_v3 import extract_q_from_64d
from tri_loop_D3_hp2_gravity_and_multishell_gram_v0 import extract_state_vertex_W, mds_gram_eigs

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_B_supplement")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def load_normalized_np(path: str, eval_prec: int = 320) -> np.ndarray:
    st = tbio.load_bigexp_state_mpmath(path, eval_prec)
    N = st["N"]
    ea = st["entries"]
    arr = np.zeros((N, N, N), dtype=np.float64)
    if not ea:
        return arr
    with mpmath.workprec(eval_prec):
        emax = max(e for _, e in ea.values())
        guard = eval_prec // 2 + 64
        vals = {}
        n2 = mpmath.mpf(0)
        for idx, (m, e) in ea.items():
            if e - emax >= -guard:
                v = mpmath.ldexp(m, e - emax)
                vals[idx] = v
                n2 += v * v
        invn = mpmath.mpf(1) / mpmath.sqrt(n2)
        for (i, j, k), v in vals.items():
            arr[i, j, k] = float(v * invn)
    return arr


def proj_dist_states(pa: str, pb: str, eval_prec: int = 320) -> str:
    sa = tbio.load_bigexp_state_mpmath(pa, eval_prec)
    sb = tbio.load_bigexp_state_mpmath(pb, eval_prec)
    ea, eb = sa["entries"], sb["entries"]
    if not ea or not eb:
        return "1.0"
    with mpmath.workprec(eval_prec):
        ema = max(e for _, e in ea.values())
        emb = max(e for _, e in eb.values())
        guard = eval_prec // 2 + 64
        ua = {k: mpmath.ldexp(m, e - ema) for k, (m, e) in ea.items() if e - ema >= -guard}
        ub = {k: mpmath.ldexp(m, e - emb) for k, (m, e) in eb.items() if e - emb >= -guard}
        na2 = sum(v * v for v in ua.values())
        nb2 = sum(v * v for v in ub.values())
        dot = sum(ua[k] * ub[k] for k in set(ua.keys()) & set(ub.keys()))
        cos2 = (dot * dot) / (na2 * nb2)
        if cos2 >= 1:
            return "0.0"
        return mpmath.nstr(mpmath.sqrt(1 - cos2), 10)


def build_ew_generators(O8: np.ndarray):
    # Build G2 generators (14D) fixing e0 and preserving O8 multiplication
    basis = []
    for i in range(1, 8):
        for j in range(i + 1, 8):
            G = np.zeros((8, 8))
            G[i, j] = 1.0
            G[j, i] = -1.0
            basis.append(G)
    rows = []
    for G in basis:
        der = (
            np.einsum("ia,ajk->ijk", G, O8)
            + np.einsum("ja,iak->ijk", G, O8)
            + np.einsum("ka,ija->ijk", G, O8)
        )
        rows.append(der.ravel())
    M = np.column_stack(rows)
    _, s, vt = np.linalg.svd(M, full_matrices=True)
    g2_gens = [sum(v[k] * basis[k] for k in range(len(basis))) for v in vt[np.sum(s > 1e-10):]]

    # Pure 4-space SU(2)_L generators inside G2 (acting only on {4,5,6,7} -> wait: in G2, SD acts on {4,5,6,7} with 0 on {1,2,3}?
    # Let's check Part 4 exact definition of su2_L_ext!)
    # Self-dual 2-forms on {4,5,6,7}:
    sd = []
    pairs = [((4, 5), (6, 7), 1.0), ((4, 6), (7, 5), 1.0), ((4, 7), (5, 6), 1.0)]
    for (a, b), (c, d), sg in pairs:
        G = np.zeros((8, 8))
        G[a, b] = 1.0; G[b, a] = -1.0
        G[c, d] = sg; G[d, c] = -sg
        sd.append(G)
    # Check if sd or asd is in G2:
    asd = []
    for (a, b), (c, d), sg in pairs:
        G = np.zeros((8, 8))
        G[a, b] = 1.0; G[b, a] = -1.0
        G[c, d] = -sg; G[d, c] = sg
        asd.append(G)
    # Project onto G2 span to see which has 100% overlap
    G2_mat = np.column_stack([g.ravel() / np.linalg.norm(g) for g in g2_gens])
    ov_sd = sum(np.linalg.norm(G2_mat.T @ (g.ravel() / np.linalg.norm(g))) ** 2 for g in sd) / 3.0
    ov_asd = sum(np.linalg.norm(G2_mat.T @ (g.ravel() / np.linalg.norm(g))) ** 2 for g in asd) / 3.0
    su2_L_ext = sd if ov_sd > ov_asd else asd

    fix_e4_eqs = [G[:, 4] for G in g2_gens]
    _, s_f4, vt_f4 = np.linalg.svd(np.column_stack(fix_e4_eqs), full_matrices=True)
    su3_fix4_gens = [sum(v[k] * g2_gens[k] for k in range(len(g2_gens))) for v in vt_f4[np.sum(s_f4 > 1e-10):]]
    W_norm = [G / np.linalg.norm(G, "fro") * np.sqrt(2.0) for G in su2_L_ext]
    R_norm = [G / np.linalg.norm(G, "fro") * np.sqrt(2.0) for G in su3_fix4_gens]
    return W_norm, R_norm


def measure_4class_distortion(T: np.ndarray, O8: np.ndarray):
    """Measure edge energy E(A, B, C) = sum_{a,b,c} T[8A+a, 8B+b, 8C+c]^2 on the 64 O8 edges."""
    T6 = T.reshape(8, 8, 8, 8, 8, 8)
    E_edge = np.sum(T6 ** 2, axis=(1, 3, 5))  # (8, 8, 8)
    mask = np.abs(O8) > 0.5
    e_000 = float(E_edge[0, 0, 0])
    m_m0m = [E_edge[m, 0, m] for m in range(1, 8)]
    m_0mm = [E_edge[0, m, m] for m in range(1, 8)] + [E_edge[m, m, 0] for m in range(1, 8)]
    m_mnp = [E_edge[A, B, C] for A in range(1, 8) for B in range(1, 8) for C in range(1, 8) if mask[A, B, C]]
    ref = float(np.mean(m_m0m))
    if ref < 1e-30:
        return {
            "collapsed_to_center": True,
            "e_000": round(e_000, 8),
            "ref_m0m": ref,
        }
    return {
        "collapsed_to_center": False,
        "excess_000_pct": round((e_000 / ref - 1.0) * 100.0, 5),
        "excess_mnp_pct": round((float(np.mean(m_mnp)) / ref - 1.0) * 100.0, 5),
        "excess_0mm_pct": round((float(np.mean(m_0mm)) / ref - 1.0) * 100.0, 5),
    }


def measure_mds_signature(T: np.ndarray):
    idx_i, W = extract_state_vertex_W(T)
    wmax = float(np.max(W))
    n = len(idx_i)
    D = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            if a != b and W[a, b] > 1e-30:
                D[a, b] = -np.log(W[a, b] / wmax)
    eigs = mds_gram_eigs(D)
    n_pos = int(np.sum(eigs > 1e-9))
    n_neg = int(np.sum(eigs < -1e-9))
    return {"n_vertices": n, "n_pos": n_pos, "n_neg": n_neg, "top3_pos": [round(float(x), 6) for x in eigs[:3]], "most_neg": round(float(eigs[-1]), 6)}


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    W_norm, R_norm = build_ew_generators(O8)

    # 1. Precipitate exact H from O8 x O8 + 1e-4 * e_{0,1,0} at tau=200 in 256 & 512 bit
    # Wait: O8 x O8 has 4096 +-1 entries; normalize by 64 (= sqrt(4096)) so ||T0||=1, then + 1e-4 at (0,1,0)!
    entries_h0 = {}
    with mpmath.workprec(600):
        inv64 = mpmath.mpf(1) / 64
        for A in range(8):
            for B in range(8):
                for C in range(8):
                    vo = int(O8[A, B, C])
                    if vo == 0:
                        continue
                    for a in range(8):
                        for b in range(8):
                            for c in range(8):
                                vi = int(O8[a, b, c])
                                if vi != 0:
                                    idx = (8 * A + a, 8 * B + b, 8 * C + c)
                                    entries_h0[idx] = mpmath.mpf(vo * vi) * inv64
        entries_h0[(0, 1, 0)] = entries_h0.get((0, 1, 0), mpmath.mpf(0)) + mpmath.mpf("1e-4")
        str_h0 = {k: mpmath.nstr(v, 175) for k, v in entries_h0.items() if v != 0}
    init_h0 = os.path.join(OUT_BASE, "init_O8xO8_seed1e-4.tri2")
    tbio.write_bigexp_state_dec(init_h0, 64, str_h0, E=0, tau=0, prec_bits=512)

    b4_res = {}
    H_dict = {}
    M8_dict = {}
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"H_precip_p{prec}")
        st_f = os.path.join(od, "states", "state_tau_000200.tri2")
        if not os.path.exists(st_f):
            rc, _, err = run_engine([
                "--init-file", init_h0, "--steps", "200", "--prec", str(prec),
                "--threads", "10", "--save-steps", "200", "--out-dir", od,
            ])
            if rc != 0:
                raise RuntimeError(err)
        H = load_normalized_np(st_f)
        H_dict[prec] = H
        H_mat = H.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
        _, _, vt_svd = np.linalg.svd(H_mat, full_matrices=False)
        M8 = vt_svd[0].reshape(8, 8, 8)
        # Fix sign of M8 consistently
        if M8[4, 0, 4] < 0:
            M8 = -M8
        M8_dict[prec] = M8

        z = extract_q_from_64d(H, O8, channel="bg")
        sum_abs2 = float(np.sum(np.abs(z) ** 2))
        abs_sum_z2 = float(np.abs(np.sum(z ** 2)))
        R0 = float(np.sqrt(sum_abs2))
        # Note: in original float64 script, O8 was NOT divided by sqrt(512), i.e., ||O8||^2 = 64,
        # so blk = einsum(O8[:,C,:], U6) gives R0^2 ~ 2.534693 -> R0 ~ 1.592072! Let's check!
        b4_res[str(prec)] = {
            "R0": round(R0, 8),
            "R0_sq": round(sum_abs2, 8),
            "ratio_abs_sum_z2_over_sum_abs2": round(abs_sum_z2 / max(sum_abs2, 1e-30), 8),
            "mds_vacuum": measure_mds_signature(H),
        }
    b4_res["dist_H_256_512"] = proj_dist_states(
        os.path.join(OUT_BASE, "H_precip_p256", "states", "state_tau_000200.tri2"),
        os.path.join(OUT_BASE, "H_precip_p512", "states", "state_tau_000200.tri2"),
    )
    print(f"[B4] Vacuum H R0: 256={b4_res['256']['R0']} (ratio={b4_res['256']['ratio_abs_sum_z2_over_sum_abs2']}), 512={b4_res['512']['R0']}, d(256,512)={b4_res['dist_H_256_512']}", flush=True)

    # 2. B3: Part 4 Higgs probe H + 0.16 * P4_4 for tau = 40, 200, 1000 (256 & 512 bit)
    H_ref = H_dict[512]
    M8_ref = M8_dict[512]
    P4_4 = build_site_probe(4, M8_ref)
    Uh0 = H_ref + 0.16 * P4_4
    Uh0 /= np.linalg.norm(Uh0)
    nz_uh = np.argwhere(np.abs(Uh0) > 1e-15)
    init_uh = os.path.join(OUT_BASE, "init_part4_higgs_016.tri2")
    tbio.write_bigexp_state_dec(
        init_uh, 64, {(int(i), int(j), int(k)): repr(float(Uh0[i, j, k])) for i, j, k in nz_uh},
        E=0, tau=0, prec_bits=512,
    )

    b3_res = {"steps": [40, 200, 1000], "runs": {}}
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"part4_higgs_p{prec}")
        if not os.path.exists(os.path.join(od, "states", "state_tau_001000.tri2")):
            rc, _, err = run_engine([
                "--init-file", init_uh, "--steps", "1000", "--prec", str(prec),
                "--threads", "10", "--save-steps", "40,200,1000", "--out-dir", od,
            ])
            if rc != 0:
                raise RuntimeError(err)
        snaps = {}
        for st in (40, 200, 1000):
            U = load_normalized_np(os.path.join(od, "states", f"state_tau_{st:06d}.tri2"))
            w_vals = [round(float(np.linalg.norm(apply_outer_gen(U, G))), 8) for G in W_norm]
            r_max = float(max(np.linalg.norm(apply_outer_gen(U, G)) for G in R_norm))
            T6_h = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
            e_pr = round(float(np.sum(T6_h[:, :, :, :, 2:4, :] ** 2)), 8)
            snaps[str(st)] = {"W1_W2_W3": w_vals, "res_8D_max": r_max, "E_probe": e_pr}
        b3_res["runs"][str(prec)] = snaps
    b3_res["dist_256_512_tau1000"] = proj_dist_states(
        os.path.join(OUT_BASE, "part4_higgs_p256", "states", "state_tau_001000.tri2"),
        os.path.join(OUT_BASE, "part4_higgs_p512", "states", "state_tau_001000.tri2"),
    )
    print(f"[B3] Part 4 Higgs tau=1000 (512b): W={b3_res['runs']['512']['1000']['W1_W2_W3']}, res8D={b3_res['runs']['512']['1000']['res_8D_max']:.3e}, d={b3_res['dist_256_512_tau1000']}", flush=True)

    # 3. B5: Rapid 5 site A=0 probe H + 0.16 * P4_0 for tau = 40, 200 (4-class distortion & 16-vertex MDS)
    P4_0 = build_site_probe(0, M8_ref)
    Um0 = H_ref + 0.16 * P4_0
    Um0 /= np.linalg.norm(Um0)
    nz_um = np.argwhere(np.abs(Um0) > 1e-15)
    init_um = os.path.join(OUT_BASE, "init_rapid5_mass_016.tri2")
    tbio.write_bigexp_state_dec(
        init_um, 64, {(int(i), int(j), int(k)): repr(float(Um0[i, j, k])) for i, j, k in nz_um},
        E=0, tau=0, prec_bits=512,
    )
    b5_res = {"runs": {}}
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"rapid5_mass_p{prec}")
        if not os.path.exists(os.path.join(od, "states", "state_tau_000200.tri2")):
            rc, _, err = run_engine([
                "--init-file", init_um, "--steps", "200", "--prec", str(prec),
                "--threads", "10", "--save-steps", "40,200", "--out-dir", od,
            ])
            if rc != 0:
                raise RuntimeError(err)
        snaps = {}
        for st in (40, 200):
            U = load_normalized_np(os.path.join(od, "states", f"state_tau_{st:06d}.tri2"))
            snaps[str(st)] = {
                "four_class": measure_4class_distortion(U, O8),
                "mds": measure_mds_signature(U),
            }
        b5_res["runs"][str(prec)] = snaps
    b5_res["dist_256_512_tau200"] = proj_dist_states(
        os.path.join(OUT_BASE, "rapid5_mass_p256", "states", "state_tau_000200.tri2"),
        os.path.join(OUT_BASE, "rapid5_mass_p512", "states", "state_tau_000200.tri2"),
    )
    print(f"[B5] Rapid 5 tau=40 (512b): 4class={b5_res['runs']['512']['40']['four_class']}, mds={b5_res['runs']['512']['40']['mds']}, d200={b5_res['dist_256_512_tau200']}", flush=True)

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "B3_part4_higgs_1000": b3_res,
        "B4_vacuum_R0": b4_res,
        "B5_rapid5_4class_and_mds": b5_res,
    }
    with open(os.path.join(OUT_BASE, "summary_B_extra.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done B_extra in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
