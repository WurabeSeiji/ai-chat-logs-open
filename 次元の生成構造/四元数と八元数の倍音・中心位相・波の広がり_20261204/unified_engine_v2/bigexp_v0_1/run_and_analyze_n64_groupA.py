#!/usr/bin/env python3
"""
N64 Group A: Rapid 2 Case 3 (imaginary seed, 250 steps), Rapid 3 (2-particle coexistence &
Walsh-Hadamard harmonics), and Part 4 (EW Higgs condensation ||W_1(U)|| up to tau=200)
on Unified BigExp Engine (bigexp_v0_1, 256 & 512 bit, no norm division).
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
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, write_superposed_init
from run_and_analyze_rapid1_complex import load_complex_tri2_dom

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n64_groupA")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def build_P4_at_site(A_site: int, m8_unit: dict, active_ac: list[int], probe_b: list[int]) -> dict:
    with mpmath.workprec(600):
        raw = {}
        for a in active_ac:
            for idx_b, b in enumerate(probe_b):
                for c in active_ac:
                    raw[(A_site * 8 + a, 0 * 8 + b, A_site * 8 + c)] = m8_unit[(a, idx_b, c)]
        nrm = mpmath.sqrt(sum(v * v for v in raw.values()))
        return {k: v / nrm for k, v in raw.items()}


def load_dense_f64_from_tri2(path: str) -> tuple[np.ndarray, int]:
    st = tbio.load_bigexp_state_mpmath(path, 320)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    arr = np.zeros((64, 64, 64), dtype=np.float64)
    for (i, j, k), (m, e) in entries.items():
        if e - emax >= -500:
            arr[i, j, k] = float(mpmath.ldexp(m, e - emax))
    nrm = float(np.linalg.norm(arr))
    if nrm > 0:
        arr /= nrm
    return arr, len(entries)


def su2_L_W1_action_norm(U: np.ndarray) -> float:
    """
    Compute ||W_1(U)|| where W_1 is the self-dual SU(2)_L generator acting on outer 4D space {4,5,6,7}:
    (4<->5, 6<->7) with self-dual signs, acting as derivation on 3-tensor U:
      (W . U)_{ijk} = sum_a W_{ia} U_{ajk} + W_{ja} U_{iak} + W_{ka} U_{ija}.
    """
    W = np.zeros((8, 8), dtype=np.float64)
    # Self-dual generator on {4,5,6,7} normalized to ||W||_op = 1/2 (standard SU(2) spin-1/2 normalization)
    W[4, 5], W[5, 4] = 0.5, -0.5
    W[6, 7], W[7, 6] = 0.5, -0.5
    T6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)  # (A,B,C,a,b,c)
    dT = (np.einsum("ia,ajkxyz->ijkxyz", W, T6)
          + np.einsum("ja,iakxyz->ijkxyz", W, T6)
          + np.einsum("ka,ijaxyz->ijkxyz", W, T6))
    return float(np.linalg.norm(dT))


def wht_8(vec: np.ndarray) -> np.ndarray:
    """8-point Walsh-Hadamard transform (orthonormal)."""
    h = np.array([[1, 1], [1, -1]], dtype=np.float64) / math.sqrt(2.0)
    H8 = np.kron(np.kron(h, h), h)
    return H8 @ vec


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)
    summary = {"active_ac": active_ac, "probe_b": probe_b}

    # ------------------------------------------------------------------
    # (1) Rapid 2 Case 3: Outer O8 imaginary seed (0,1,0)+1e-4j (x) M8, 250 steps
    # ------------------------------------------------------------------
    print("=== (1) Rapid 2 Case 3: Imaginary seed (250 steps) ===", flush=True)
    init_h = os.path.join(OUT_BASE, "init_H_pure.tri2")
    with mpmath.workprec(600):
        tbio.write_bigexp_state_dec(init_h, 64, {k: mpmath.nstr(v, 170) for k, v in h_unit.items()}, E=0, tau=0, prec_bits=512)
        # Seed imag on outer (0,1,0) (x) M8_unit * (1/10000) / 8
        imag_seeds = []
        eps = mpmath.mpf(1) / 80000
        for (i2, j2, k2), vm in m8_unit.items():
            imag_seeds += ["--seed-imag", f"{0*8+i2},{1*8+j2},{0*8+k2},{mpmath.nstr(eps * vm, 170)}"]

    r_case3 = {}
    for prec in (256, 512):
        odir = os.path.join(OUT_BASE, f"case3_p{prec}")
        rc, out, err = run_engine([
            "--init-file", init_h, *imag_seeds,
            "--prec", str(prec), "--steps", "250", "--threads", "10",
            "--save-steps", "0,45,100,150,250", "--out-dir", odir
        ])
        print(out, flush=True)
        if rc != 0:
            raise RuntimeError(err)
        snaps = {}
        for t in [0, 45, 100, 150, 250]:
            nz, dom, _ = load_complex_tri2_dom(os.path.join(odir, "states", f"state_tau_{t:06d}.tri2"))
            snaps[str(t)] = {"exact_nz": nz, "dom_nz": dom}
        r_case3[f"prec{prec}"] = snaps
    summary["rapid2_case3"] = r_case3

    # ------------------------------------------------------------------
    # (2) Rapid 3: 2-particle 1:1 coexistence (eps=0.08, 30 steps) & WHT harmonics (eps=0.10, 30 steps)
    # ------------------------------------------------------------------
    print("=== (2) Rapid 3: 2-particle coexistence & WHT harmonics ===", flush=True)
    p4_0 = build_P4_at_site(0, m8_unit, active_ac, probe_b)
    p4_1 = build_P4_at_site(1, m8_unit, active_ac, probe_b)
    p4_two = {}
    with mpmath.workprec(600):
        for k in set(p4_0.keys()) | set(p4_1.keys()):
            p4_two[k] = p4_0.get(k, mpmath.mpf(0)) + p4_1.get(k, mpmath.mpf(0))
    init_2p = os.path.join(OUT_BASE, "init_rapid3_2p.tri2")
    write_superposed_init(init_2p, h_unit, p4_two, "8/100")

    init_wht = os.path.join(OUT_BASE, "init_rapid3_wht_p4.tri2")
    write_superposed_init(init_wht, h_unit, p4_0, "1/10")

    r3 = {"two_particle": {}, "wht_harmonics_P4": {}}
    for prec in (256, 512):
        # 2-particle
        odir = os.path.join(OUT_BASE, f"rapid3_2p_p{prec}")
        rc, _, err = run_engine([
            "--init-file", init_2p, "--prec", str(prec), "--steps", "30",
            "--threads", "10", "--save-steps", "0,30", "--out-dir", odir
        ])
        if rc != 0:
            raise RuntimeError(err)
        U, nz = load_dense_f64_from_tri2(os.path.join(odir, "states", "state_tau_000030.tri2"))
        T6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
        e_p0 = float(np.sum(T6[0, :, :, :, probe_b, :] ** 2))
        e_p1 = float(np.sum(T6[1, :, :, :, probe_b, :] ** 2))
        r3["two_particle"][f"prec{prec}"] = {
            "exact_nz_30": nz,
            "E_site0_probe": round(e_p0, 8),
            "E_site1_probe": round(e_p1, 8),
            "ratio_E0_over_E1": round(e_p0 / e_p1, 10) if e_p1 > 0 else 0.0,
        }

        # WHT harmonics on P4 (eps=0.10, 30 steps)
        odir2 = os.path.join(OUT_BASE, f"rapid3_wht_p{prec}")
        rc, _, err = run_engine([
            "--init-file", init_wht, "--prec", str(prec), "--steps", "30",
            "--threads", "10", "--save-steps", "0,30", "--out-dir", odir2
        ])
        if rc != 0:
            raise RuntimeError(err)
        U2, nz2 = load_dense_f64_from_tri2(os.path.join(odir2, "states", "state_tau_000030.tri2"))
        T6_2 = U2.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
        # Outer site energies in probe channel -> WHT by Hamming weight (0,1,2,3)
        site_e = np.array([np.sum(T6_2[A, :, :, :, probe_b, :] ** 2) for A in range(8)])
        spec = wht_8(np.sqrt(site_e)) ** 2
        spec /= np.sum(spec)
        by_hw = [0.0, 0.0, 0.0, 0.0]
        for idx in range(8):
            by_hw[bin(idx).count("1")] += float(spec[idx])
        r3["wht_harmonics_P4"][f"prec{prec}"] = {
            "exact_nz_30": nz2,
            "hw_spectrum_0_1_2_3": [round(x, 6) for x in by_hw],
        }
    summary["rapid3"] = r3

    # ------------------------------------------------------------------
    # (3) Part 4: Higgs condensation P4_4 (eps_H in {0.05, 0.16, 0.22}, up to tau=200)
    # ------------------------------------------------------------------
    print("=== (3) Part 4: Higgs condensation ||W_1(U)|| up to tau=200 ===", flush=True)
    p4_4 = build_P4_at_site(4, m8_unit, active_ac, probe_b)
    r4 = {}
    for eps_label, eps_str in [("0.05", "5/100"), ("0.16", "16/100"), ("0.22", "22/100")]:
        init_p = os.path.join(OUT_BASE, f"init_part4_eps{eps_label}.tri2")
        write_superposed_init(init_p, h_unit, p4_4, eps_str)
        r4[eps_label] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"part4_eps{eps_label}_p{prec}")
            rc, _, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "200",
                "--threads", "10", "--save-steps", "0,10,40,80,120,200", "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(err)
            w_series = {}
            for t in [0, 10, 40, 80, 120, 200]:
                Ut, _ = load_dense_f64_from_tri2(os.path.join(odir, "states", f"state_tau_{t:06d}.tri2"))
                w_series[str(t)] = round(su2_L_W1_action_norm(Ut), 8)
            r4[eps_label][f"prec{prec}"] = w_series
    summary["part4_higgs_W1"] = r4

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "n64_groupA_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== Group A Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
