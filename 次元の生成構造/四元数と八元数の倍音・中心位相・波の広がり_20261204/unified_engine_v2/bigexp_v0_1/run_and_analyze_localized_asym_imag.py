#!/usr/bin/env python3
"""
Localized Probe with Asymmetric Imaginary Part on Stable Background H (tau=400, 512-bit).
Tests 4 cases (256-bit & 512-bit two-precision, tau=0..200):
  Case A: Symmetric real P4 at A=0 (control)
  Case B: Real P4 at A=0 + asymmetric directional imag at outer (0,1,1)
  Case C: Wavepacket-like: Real P4 at A=0 + antisymmetric imag (+i at A=1, -i at A=7)
  Case D: Real P4 at A=0 + asymmetric Fano-triple imag at outer (1,2,3)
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
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "localized_asym_imag_v1")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def load_complex_or_real_array(path: str) -> tuple[np.ndarray, int, int]:
    """Load real or complex .tri2 into unit-normalized complex128 (64,64,64) array."""
    entries = []
    is_complex = False
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("FORMAT"):
                is_complex = "COMPLEX" in line
                break
        with mpmath.workprec(320):
            if is_complex:
                for line in f:
                    parts = line.split()
                    if len(parts) != 7:
                        continue
                    i, j, k = int(parts[0]), int(parts[1]), int(parts[2])
                    rm_s, re = parts[3], int(parts[4])
                    im_s, ie = parts[5], int(parts[6])
                    if rm_s == "0" and im_s == "0":
                        continue
                    rm = tbio.hex_mant_to_mpf(rm_s) if rm_s != "0" else mpmath.mpf(0)
                    im = tbio.hex_mant_to_mpf(im_s) if im_s != "0" else mpmath.mpf(0)
                    em = max(re if rm_s != "0" else -10**30, ie if im_s != "0" else -10**30)
                    entries.append(((i, j, k), rm, re, im, ie, em))
            else:
                for line in f:
                    parts = line.split()
                    if len(parts) != 5:
                        continue
                    i, j, k = int(parts[0]), int(parts[1]), int(parts[2])
                    rm_s, re = parts[3], int(parts[4])
                    if rm_s == "0":
                        continue
                    rm = tbio.hex_mant_to_mpf(rm_s)
                    entries.append(((i, j, k), rm, re, mpmath.mpf(0), -10**30, re))

    if not entries:
        return np.zeros((64, 64, 64), dtype=np.complex128), 0, 0

    emax = max(x[5] for x in entries)
    dom_nz = sum(1 for x in entries if x[5] >= emax - 20)
    arr = np.zeros((64, 64, 64), dtype=np.complex128)
    with mpmath.workprec(320):
        for (i, j, k), rm, re, im, ie, em in entries:
            rv = float(mpmath.ldexp(rm, re - emax)) if (rm != 0 and re - emax >= -500) else 0.0
            iv = float(mpmath.ldexp(im, ie - emax)) if (im != 0 and ie - emax >= -500) else 0.0
            if rv != 0.0 or iv != 0.0:
                arr[i, j, k] = complex(rv, iv)
    nrm = float(np.linalg.norm(arr))
    if nrm > 0:
        arr /= nrm
    return arr, len(entries), dom_nz


def make_outer_cell_probe(A: int, B: int, C: int, m8_unit: dict, active_ac: list[int], probe_b: list[int]) -> dict:
    """Unit-norm probe localized on outer triple (A, B, C) in probe_b channel."""
    with mpmath.workprec(600):
        raw = {}
        for a in active_ac:
            for idx_b, b in enumerate(probe_b):
                for c in active_ac:
                    raw[(A * 8 + a, B * 8 + b, C * 8 + c)] = m8_unit[(a, idx_b, c)]
        nrm = mpmath.sqrt(sum(v * v for v in raw.values()))
        return {k: v / nrm for k, v in raw.items()}


def analyze_snapshot(path: str, probe_b: list[int]) -> dict:
    arr, exact_nz, dom_nz = load_complex_or_real_array(path)
    T6 = arr.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)  # (A, B, C, a, b, c)
    abs2 = (T6.real ** 2) + (T6.imag ** 2)

    # Energy by b-channel pair
    ch_e = {
        "(0,1)": float(np.sum(abs2[:, :, :, :, [0, 1], :])),
        "(2,3)": float(np.sum(abs2[:, :, :, :, [2, 3], :])),
        "(4,5)": float(np.sum(abs2[:, :, :, :, [4, 5], :])),
        "(6,7)": float(np.sum(abs2[:, :, :, :, [6, 7], :])),
    }

    # Background (b in {0,1}) site distribution and 4-class ratios
    bg_abs2 = abs2[:, :, :, :, [0, 1], :]
    bg_site = [round(float(np.sum(bg_abs2[A])), 6) for A in range(8)]
    bg_imag_frac = float(np.sum(T6[:, :, :, :, [0, 1], :].imag ** 2)) / max(float(np.sum(bg_abs2)), 1e-30)

    edge_bg = np.sum(bg_abs2, axis=(3, 4, 5))  # (8, 8, 8)
    e_000 = float(edge_bg[0, 0, 0])
    e_0BB = float(np.mean([edge_bg[0, B, B] for B in range(1, 8)]))
    e_A0A = float(np.mean([edge_bg[A, 0, A] for A in range(1, 8)]))
    far_vals = [edge_bg[A, B, C] for A in range(1, 8) for B in range(1, 8) for C in range(1, 8) if edge_bg[A, B, C] > 0]
    ref_far = float(np.mean(far_vals)) if far_vals else 0.0
    ratios = {
        "E_000_over_far": round(e_000 / ref_far, 6) if ref_far > 0 else 0.0,
        "E_0BB_over_far": round(e_0BB / ref_far, 6) if ref_far > 0 else 0.0,
        "E_A0A_over_far": round(e_A0A / ref_far, 6) if ref_far > 0 else 0.0,
    }

    # Probe channel (b in probe_b) site distribution (A-index) and real/imag split
    pr_t = T6[:, :, :, :, probe_b, :]
    pr_abs2 = (pr_t.real ** 2) + (pr_t.imag ** 2)
    pr_tot = float(np.sum(pr_abs2))
    pr_site_norm = [round(float(np.sum(pr_abs2[A])) / pr_tot, 6) if pr_tot > 0 else 0.0 for A in range(8)]
    pr_real_e = float(np.sum(pr_t.real ** 2))
    pr_imag_e = float(np.sum(pr_t.imag ** 2))

    # Top-5 outer triples (A, B, C) in probe channel
    pr_edge = np.sum(pr_abs2, axis=(3, 4, 5))
    flat_idx = np.argsort(pr_edge.ravel())[::-1][:5]
    top_triples = []
    for idx in flat_idx:
        A, B, C = np.unravel_index(idx, (8, 8, 8))
        val = float(pr_edge[A, B, C])
        if val > 0:
            top_triples.append([int(A), int(B), int(C), round(val / pr_tot, 6) if pr_tot > 0 else 0.0])

    # Specific asymmetric edge check in background: (0,1,1) vs (0,2,2), (1,0,1) vs (2,0,2)
    bg_asym = {
        "bg_011_over_022": round(float(edge_bg[0, 1, 1] / edge_bg[0, 2, 2]), 6) if edge_bg[0, 2, 2] > 0 else 0.0,
        "bg_101_over_202": round(float(edge_bg[1, 0, 1] / edge_bg[2, 0, 2]), 6) if edge_bg[2, 0, 2] > 0 else 0.0,
    }

    return {
        "exact_nz": exact_nz,
        "dom_nz": dom_nz,
        "channel_energy": {k: round(v, 8) for k, v in ch_e.items()},
        "bg_site_energy": bg_site,
        "bg_imag_frac": round(bg_imag_frac, 8),
        "bg_class_ratios": ratios,
        "bg_asym": bg_asym,
        "probe_total_energy": round(pr_tot, 8),
        "probe_real_frac": round(pr_real_e / pr_tot, 6) if pr_tot > 0 else 0.0,
        "probe_imag_frac": round(pr_imag_e / pr_tot, 6) if pr_tot > 0 else 0.0,
        "probe_site_norm": pr_site_norm,
        "probe_top5_triples": top_triples,
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)
    print(f"Extracted H: active_ac={active_ac}, probe_b={probe_b}", flush=True)

    p_000 = make_outer_cell_probe(0, 0, 0, m8_unit, active_ac, probe_b)
    p_011 = make_outer_cell_probe(0, 1, 1, m8_unit, active_ac, probe_b)
    p_101 = make_outer_cell_probe(1, 0, 1, m8_unit, active_ac, probe_b)
    p_707 = make_outer_cell_probe(7, 0, 7, m8_unit, active_ac, probe_b)
    p_123 = make_outer_cell_probe(1, 2, 3, m8_unit, active_ac, probe_b)

    # Common base real init: H + 0.16 * P4(0,0,0)
    eps = mpmath.mpf(16) / 100
    init_real_path = os.path.join(OUT_BASE, "init_H_plus_P000_real.tri2")
    with mpmath.workprec(600):
        comb = dict(h_unit)
        for k, v in p_000.items():
            comb[k] = comb.get(k, mpmath.mpf(0)) + eps * v
        str_map = {k: mpmath.nstr(v, 170) for k, v in comb.items() if v != 0}
    tbio.write_bigexp_state_dec(init_real_path, 64, str_map, E=0, tau=0, prec_bits=512)

    def build_imag_args(probe_dict: dict, scale: mpmath.mpf) -> list[str]:
        args = []
        with mpmath.workprec(600):
            for (i, j, k), v in probe_dict.items():
                args += ["--seed-imag", f"{i},{j},{k},{mpmath.nstr(scale * v, 170)}"]
        return args

    cases = [
        ("CaseA_ctrl_real", []),
        ("CaseB_dir_011_imag", build_imag_args(p_011, eps)),
        ("CaseC_wavepkt_1_7_imag", build_imag_args(p_101, eps / 2) + build_imag_args(p_707, -eps / 2)),
        ("CaseD_fano_123_imag", build_imag_args(p_123, eps)),
    ]

    save_steps = [0, 1, 2, 5, 10, 20, 40, 60, 100, 200]
    save_str = ",".join(str(s) for s in save_steps)

    summary = {"active_ac": active_ac, "probe_b": probe_b, "save_steps": save_steps, "cases": {}}

    for cname, imag_args in cases:
        print(f"\n=== Running {cname} ===", flush=True)
        cres = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"{cname}_p{prec}")
            rc, out, err = run_engine([
                "--init-file", init_real_path, *imag_args,
                "--prec", str(prec), "--steps", "200", "--threads", "10",
                "--save-steps", save_str, "--out-dir", odir,
            ])
            if rc != 0:
                raise RuntimeError(f"{cname} p{prec} failed: {err}")
            snaps = {}
            for s in save_steps:
                sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                snaps[str(s)] = analyze_snapshot(sp, probe_b)
            cres[f"prec{prec}"] = snaps
            print(f"  {cname} p{prec}: tau=200 nz={snaps['200']['exact_nz']} dom={snaps['200']['dom_nz']} "
                  f"E_pr={snaps['200']['probe_total_energy']} pr_im={snaps['200']['probe_imag_frac']} "
                  f"pr_sites={snaps['200']['probe_site_norm']}", flush=True)
        # Check max diff between 256 and 512 at tau=200
        a256, _, _ = load_complex_or_real_array(os.path.join(OUT_BASE, f"{cname}_p256", "states", "state_tau_000200.tri2"))
        a512, _, _ = load_complex_or_real_array(os.path.join(OUT_BASE, f"{cname}_p512", "states", "state_tau_000200.tri2"))
        # Align global phase if needed (or raw L2 diff)
        diff_raw = float(np.linalg.norm(a256 - a512))
        cres["tau200_l2_diff_256_vs_512"] = diff_raw
        summary["cases"][cname] = cres

    summary["elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"\nDone in {summary['elapsed_sec']}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
