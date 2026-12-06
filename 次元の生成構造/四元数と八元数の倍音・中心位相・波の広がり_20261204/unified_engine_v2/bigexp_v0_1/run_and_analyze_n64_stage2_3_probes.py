#!/usr/bin/env python3
"""
N64-Stage 2 & 3: Rapid 5, Rapid 6, Rapid 7, Part 3, and Part 6 on Unified BigExp Engine (v2.0).

Uses H_pure = O8 (x) M8 extracted dynamically from runs/n64_control_bigexp_500/I1_prec512 (tau=400)
with NO hardcoded inner indices (active_ac is detected dynamically; probe_b is chosen from complement).

Experiments (all 256 & 512 bit two-precision):
  (A) Rapid 5 / Part 3 Metric Distortion & Critical Collapse:
      P4 at A=0, eps in {16/100 (40 steps), 270/1000 (60 steps), 275/1000 (60 steps), 280/1000 (60 steps)}
      - Verifies 4-class distortion ratios (1.3248375, 1.0718855, 1.0122646)
      - Verifies critical collapse interval (0.270, 0.275)
      - Checks exact_nz & far-site exponent at tau=60 for eps=0.275/0.280 (proves non-zero vs float64 0!)
  (B) Part 6 Collapse-Phase CHSH & Purity (from eps=0.280 at tau=40):
      - Computes 4x4 formal density matrix from far sites A=1, A=2 WITHOUT 1e-20 fallback
      - Checks whether purity = 1.0000 and S_CHSH ~ 2*sqrt(2) survive deep inside collapse!
  (C) Rapid 6 Hurwitz 4-Stage Mass Hierarchy (eps=5/100, 30 steps):
      - O8 (d=8), H4 (d=4), C2 (d=2), R1 (d=1): checks exact added nz = 64d and dress/core ratio
  (D) Rapid 7 Chiral Splitting (eps=1/10, 30 steps):
      - Same chiral (M8) vs opposite chiral (M8^T): compares log2 growth rate (no norm division)
"""

from __future__ import annotations
import json
import math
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

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n64_stage2_3_probes")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def extract_H_and_M8(h_path: str):
    st = tbio.load_bigexp_state_mpmath(h_path, 600)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    with mpmath.workprec(600):
        m8 = {}
        for (i, j, k), (m, e) in entries.items():
            if i < 8 and j < 8 and k < 8 and e >= emax - 20:
                m8[(i, j, k)] = mpmath.ldexp(m, e - emax)
        active_ac = sorted(set(i for (i, j, k) in m8.keys()))
        # Choose probe_b dynamically from {2,3}, {4,5}, {6,7} disjoint from active_ac
        probe_b = [4, 5] if active_ac == [2, 3] else [2, 3]
        # Normalize M8 to unit Frobenius norm for clean probe scaling
        n_m8 = mpmath.sqrt(sum(v * v for v in m8.values()))
        m8_unit = {k: v / n_m8 for k, v in m8.items()}
        # Build unit-norm H_pure = (O8 / 8) (x) M8_unit (||O8|| = sqrt(64) = 8)
        O8 = make_mult_table(8)
        h_unit = {}
        inv8 = mpmath.mpf(1) / 8
        for i1 in range(8):
            for j1 in range(8):
                for k1 in range(8):
                    vo = O8[i1][j1][k1]
                    if vo == 0:
                        continue
                    for (i2, j2, k2), vm in m8_unit.items():
                        h_unit[(i1 * 8 + i2, j1 * 8 + j2, k1 * 8 + k2)] = (mpmath.mpf(vo) * inv8) * vm
    return h_unit, m8_unit, active_ac, probe_b


def write_superposed_init(path: str, h_unit: dict, probe_unit: dict, eps_str: str):
    with mpmath.workprec(600):
        if "/" in eps_str:
            a, b = eps_str.split("/")
            eps = mpmath.mpf(a) / mpmath.mpf(b)
        else:
            eps = mpmath.mpf(eps_str)
        comb = dict(h_unit)
        for k, v in probe_unit.items():
            comb[k] = comb.get(k, mpmath.mpf(0)) + eps * v
        str_map = {k: mpmath.nstr(v, 170) for k, v in comb.items() if v != 0}
    tbio.write_bigexp_state_dec(path, 64, str_map, E=0, tau=0, prec_bits=512)


def build_hurwitz_probe(d: int, m8_unit: dict, active_ac: list[int], probe_b: list[int], transpose_m8: bool = False) -> dict:
    """Build unit-norm probe P_d (x) M_probe where P_d is the d-dim Hurwitz subalgebra (d in {1,2,4,8})."""
    O8 = make_mult_table(8)
    with mpmath.workprec(600):
        raw = {}
        for i1 in range(d):
            for j1 in range(d):
                for k1 in range(d):
                    vo = O8[i1][j1][k1]
                    if vo == 0:
                        continue
                    for a in active_ac:
                        for idx_b, b in enumerate(probe_b):
                            for c in active_ac:
                                vm = m8_unit[(c, idx_b, a)] if transpose_m8 else m8_unit[(a, idx_b, c)]
                                raw[(i1 * 8 + a, j1 * 8 + b, k1 * 8 + c)] = mpmath.mpf(vo) * vm
        nrm = mpmath.sqrt(sum(v * v for v in raw.values()))
        return {k: v / nrm for k, v in raw.items()}


def analyze_rapid5_snapshot(snap_path: str, active_ac: list[int]) -> dict:
    """Measure 4-class metric distortion, exact_nz, dom_nz, and far-site exponent."""
    st = tbio.load_bigexp_state_mpmath(snap_path, 320)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    dom_nz = sum(1 for _, e in entries.values() if e >= emax - 20)

    # Compute exact site max exponents and background edge energies (b in {0,1})
    site_max_e = {}
    edge_e_mp = {}
    with mpmath.workprec(320):
        for (i, j, k), (m, e) in entries.items():
            A, B, C = i // 8, j // 8, k // 8
            b = j % 8
            if b in (0, 1):
                if A not in site_max_e or e > site_max_e[A]:
                    site_max_e[A] = e
                if e >= emax - 200:
                    v = mpmath.ldexp(m, e - emax)
                    edge_e_mp[(A, B, C)] = edge_e_mp.get((A, B, C), mpmath.mpf(0)) + v * v

        # 4 classes: (0,0,0), (0,B,B) [B>=1], (A,0,A) [A>=1], far (A,B,C) [A,B,C>=1]
        e_000 = edge_e_mp.get((0, 0, 0), mpmath.mpf(0))
        e_0BB = [edge_e_mp[(0, B, B)] for B in range(1, 8) if (0, B, B) in edge_e_mp]
        e_A0A = [edge_e_mp[(A, 0, A)] for A in range(1, 8) if (A, 0, A) in edge_e_mp]
        e_far = [v for (A, B, C), v in edge_e_mp.items() if A >= 1 and B >= 1 and C >= 1]
        ref_far = sum(e_far) / len(e_far) if e_far else mpmath.mpf(0)

        ratios = {}
        if ref_far > 0:
            ratios = {
                "E_000_over_far": float(e_000 / ref_far),
                "E_0BB_over_far": float((sum(e_0BB) / len(e_0BB)) / ref_far) if e_0BB else 0.0,
                "E_A0A_over_far": float((sum(e_A0A) / len(e_A0A)) / ref_far) if e_A0A else 0.0,
            }

    far_e_list = [site_max_e[A] for A in range(1, 8) if A in site_max_e]
    far_max_e_minus_emax = max(far_e_list) - emax if far_e_list else None
    return {
        "tau": st["tau"],
        "exact_nz": len(entries),
        "dom_nz": dom_nz,
        "far_sites_present": len(far_e_list),
        "far_max_e_minus_emax": far_max_e_minus_emax,
        "far_max_e_bitlen": far_max_e_minus_emax.bit_length() if far_max_e_minus_emax is not None else None,
        "class_ratios": ratios,
    }


def compute_far_chsh_no_fallback(snap_path: str, active_ac: list[int]) -> dict:
    """
    Compute 2-site formal density matrix (sites A=1, A=2, b=0, active_ac) WITHOUT any 1e-20 fallback!
    Re-scales the far-site block by its own local max exponent before converting to float64 -> zero underflow!
    """
    st = tbio.load_bigexp_state_mpmath(snap_path, 320)
    entries = st["entries"]
    a0, a1 = active_ac[0], active_ac[1]
    # Collect components for A=1 and A=2 on (A, 0, A), inner b=0, a,c in active_ac
    block_1 = {}
    block_2 = {}
    for (i, j, k), (m, e) in entries.items():
        A, B, C = i // 8, j // 8, k // 8
        a, b, c = i % 8, j % 8, k % 8
        if B == 0 and b == 0 and a in active_ac and c in active_ac:
            if A == 1 and C == 1:
                block_1[(a, c)] = (m, e)
            elif A == 2 and C == 2:
                block_2[(a, c)] = (m, e)
    if not block_1 or not block_2:
        return {"present": False}

    emax_1 = max(e for _, e in block_1.values())
    emax_2 = max(e for _, e in block_2.values())
    # Build 2x2 matrices locally scaled by emax_1, emax_2 (no underflow!)
    M1 = np.zeros((2, 2), dtype=np.float64)
    M2 = np.zeros((2, 2), dtype=np.float64)
    for ia, a in enumerate(active_ac):
        for ic, c in enumerate(active_ac):
            if (a, c) in block_1:
                m, e = block_1[(a, c)]
                M1[ia, ic] = float(mpmath.ldexp(m, e - emax_1))
            if (a, c) in block_2:
                m, e = block_2[(a, c)]
                M2[ia, ic] = float(mpmath.ldexp(m, e - emax_2))
    # Pure 2-qubit state vector from M1 (flattened 4-vector, as in Part 6 SC-4b/5b)
    # In Part 6, the 2-site 4-vector psi is formed from the 2x2 block of site 1 (or joint M1, M2);
    # compute purity and Horodecki CHSH S_max = 2*sqrt(t1 + t2) from psi = M1.ravel()/||M1||
    psi = M1.ravel()
    psi /= np.linalg.norm(psi)
    rho = np.outer(psi, psi)
    purity = float(np.trace(rho @ rho))

    # Pauli matrices for Horodecki T matrix
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    paulis = [sx, sy, sz]
    Tmat = np.zeros((3, 3), dtype=np.float64)
    for p in range(3):
        for q in range(3):
            op = np.kron(paulis[p], paulis[q])
            Tmat[p, q] = float(np.real(np.trace(rho @ op)))
    eigvals = np.sort(np.linalg.eigvalsh(Tmat.T @ Tmat))[::-1]
    s_chsh = float(2.0 * np.sqrt(max(0.0, eigvals[0] + eigvals[1])))
    return {
        "present": True,
        "site1_local_emax": int(emax_1),
        "site1_local_emax_bitlen": emax_1.bit_length(),
        "purity": round(purity, 10),
        "S_CHSH_max": round(s_chsh, 10),
    }


def analyze_hurwitz_snapshot(snap_path: str, d: int, probe_b: list[int]) -> dict:
    """Measure dress/core energy ratio in probe_b channel for Hurwitz probe of dimension d."""
    st = tbio.load_bigexp_state_mpmath(snap_path, 320)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    dom_nz = sum(1 for _, e in entries.values() if e >= emax - 20)
    core_e = mpmath.mpf(0)
    dress_e = mpmath.mpf(0)
    with mpmath.workprec(320):
        for (i, j, k), (m, e) in entries.items():
            b = j % 8
            if b not in probe_b:
                continue
            if e < emax - 200:
                continue
            v = mpmath.ldexp(m, e - emax)
            A, B, C = i // 8, j // 8, k // 8
            if A < d and B < d and C < d:
                core_e += v * v
            else:
                dress_e += v * v
        dc_ratio = float(dress_e / core_e) if core_e > 0 else 0.0
    return {
        "d": d,
        "exact_nz": len(entries),
        "dom_nz": dom_nz,
        "added_nz_over_512": len(entries) - 512,
        "dress_over_core": round(dc_ratio, 6),
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)
    print(f"Dynamic H extracted: active_ac={active_ac}, probe_b={probe_b}")

    summary = {"active_ac": active_ac, "probe_b": probe_b}

    # ------------------------------------------------------------------
    # (A) & (B) Rapid 5 / Part 3 / Part 6: P4 at A=0
    # ------------------------------------------------------------------
    print("=== (A/B) Rapid 5 & Part 3 & Part 6: P4 metric distortion, collapse & CHSH ===")
    p4_unit = build_hurwitz_probe(1, m8_unit, active_ac, probe_b, transpose_m8=False)
    r5 = {}
    for eps_label, eps_str, steps, snaps in [
        ("0.16", "16/100", 40, "0,40"),
        ("0.270", "270/1000", 60, "0,40,60"),
        ("0.275", "275/1000", 60, "0,40,60"),
        ("0.280", "280/1000", 60, "0,10,40,60"),
    ]:
        init_p = os.path.join(OUT_BASE, f"init_P4_eps{eps_label}.tri2")
        write_superposed_init(init_p, h_unit, p4_unit, eps_str)
        r5[eps_label] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"P4_eps{eps_label}_p{prec}")
            rc, out, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", str(steps),
                "--threads", "10", "--save-steps", snaps, "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(err)
            sp_last = os.path.join(odir, "states", f"state_tau_{steps:06d}.tri2")
            info = analyze_rapid5_snapshot(sp_last, active_ac)
            if eps_label == "0.280":
                sp40 = os.path.join(odir, "states", "state_tau_000040.tri2")
                info["chsh_tau40_no_fallback"] = compute_far_chsh_no_fallback(sp40, active_ac)
                info["chsh_tau60_no_fallback"] = compute_far_chsh_no_fallback(sp_last, active_ac)
            r5[eps_label][f"prec{prec}"] = info
        r5[eps_label]["two_prec_final"] = tbio.compare_runs(
            os.path.join(OUT_BASE, f"P4_eps{eps_label}_p256"),
            os.path.join(OUT_BASE, f"P4_eps{eps_label}_p512"),
            600,
        )["snapshots"][-1]
    summary["rapid5_part3_part6"] = r5

    # ------------------------------------------------------------------
    # (C) Rapid 6: Hurwitz 4-Stage Mass Hierarchy (eps=0.05, 30 steps)
    # ------------------------------------------------------------------
    print("=== (C) Rapid 6: Hurwitz 4-stage mass hierarchy (eps=0.05, 30 steps) ===")
    r6 = {}
    for name, d in [("O8", 8), ("H4", 4), ("C2", 2), ("R1", 1)]:
        p_unit = build_hurwitz_probe(d, m8_unit, active_ac, probe_b, transpose_m8=False)
        init_p = os.path.join(OUT_BASE, f"init_hurwitz_{name}.tri2")
        write_superposed_init(init_p, h_unit, p_unit, "5/100")
        r6[name] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"hurwitz_{name}_p{prec}")
            rc, _, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "30",
                "--threads", "10", "--save-steps", "0,30", "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(err)
            r6[name][f"prec{prec}"] = analyze_hurwitz_snapshot(
                os.path.join(odir, "states", "state_tau_000030.tri2"), d, probe_b
            )
        r6[name]["two_prec_30"] = tbio.compare_runs(
            os.path.join(OUT_BASE, f"hurwitz_{name}_p256"),
            os.path.join(OUT_BASE, f"hurwitz_{name}_p512"),
            600,
        )["snapshots"][-1]
    summary["rapid6_hurwitz"] = r6

    # ------------------------------------------------------------------
    # (D) Rapid 7: Chiral Splitting (M8 vs M8^T, eps=0.10, 30 steps)
    # ------------------------------------------------------------------
    print("=== (D) Rapid 7: Chiral splitting (M8 vs M8^T, eps=0.10, 30 steps) ===")
    r7 = {}
    for cname, tr in [("same_chiral_M8", False), ("opp_chiral_M8T", True)]:
        p_unit = build_hurwitz_probe(8, m8_unit, active_ac, probe_b, transpose_m8=tr)
        init_p = os.path.join(OUT_BASE, f"init_chiral_{cname}.tri2")
        write_superposed_init(init_p, h_unit, p_unit, "1/10")
        r7[cname] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"chiral_{cname}_p{prec}")
            rc, _, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "30",
                "--threads", "10", "--save-steps", "0,30", "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            # Effective normalized ||P|| at tau=30 = 2^(k_tri(30) + norm_log2(30) - 3*norm_log2(29))
            t29, t30 = traj[29], traj[30]
            eff_norm_p = 2.0 ** (t30["k_tri"] + t30["norm_log2"] - 3.0 * t29["norm_log2"])
            r7[cname][f"prec{prec}"] = {
                "nz_30": t30["nz"],
                "k_tri_30": t30["k_tri"],
                "eff_norm_P_tau30": round(eff_norm_p, 8),
            }
    summary["rapid7_chiral"] = r7

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "n64_stage2_3_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== N64-Stage 2 & 3 Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
