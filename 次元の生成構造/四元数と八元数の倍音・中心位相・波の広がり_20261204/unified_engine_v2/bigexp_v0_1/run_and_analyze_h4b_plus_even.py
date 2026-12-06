#!/usr/bin/env python3
"""
Controlled experiment: S3 (H4-B) + ONE even harmonic (m=2), keeping everything else identical.
Compares against H4-B control (tau=0..1000, 256 & 512 bit):
  Ctrl         : H + 0.16*H4{0..3} + 0.08i*H4(B=1)
  Even_C2_real : Ctrl + 0.08 * C2{0,1} (half-wavelength subalgebra, real)
  Even_C2_imag : Ctrl + 0.08i * C2{0,1} (half-wavelength subalgebra, imag)
  Even_AntiAl  : Ctrl + 0.08 * H4_comp(A,C in {4..7}, B in {0..3}) (direct antipodal alias offset)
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
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, build_hurwitz_probe
from run_and_analyze_h4_asym_imag import build_outer_subset_probe, analyze_h4_snapshot

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "h4b_plus_even_v1")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def write_real_init(path: str, base_dict: dict, extras: list[tuple[dict, mpmath.mpf]]):
    with mpmath.workprec(600):
        comb = dict(base_dict)
        for d, sc in extras:
            for k, v in d.items():
                comb[k] = comb.get(k, mpmath.mpf(0)) + sc * v
        str_map = {k: mpmath.nstr(v, 170) for k, v in comb.items() if v != 0}
    tbio.write_bigexp_state_dec(path, 64, str_map, E=0, tau=0, prec_bits=512)


def build_imag_args(extras: list[tuple[dict, mpmath.mpf]]) -> list[str]:
    with mpmath.workprec(600):
        comb = {}
        for d, sc in extras:
            for k, v in d.items():
                comb[k] = comb.get(k, mpmath.mpf(0)) + sc * v
        args = []
        for (i, j, k), v in comb.items():
            if v != 0:
                args += ["--seed-imag", f"{i},{j},{k},{mpmath.nstr(v, 170)}"]
    return args


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = make_mult_table(8)
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)

    h4_outer = np.zeros((8, 8, 8), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                h4_outer[i, j, k] = O8[i][j][k]
    u_h4_ref = h4_outer.ravel() / np.linalg.norm(h4_outer)

    eps = mpmath.mpf(16) / 100
    eps_im = mpmath.mpf(8) / 100
    eps_even = mpmath.mpf(8) / 100

    p_h4 = build_hurwitz_probe(4, m8_unit, active_ac, probe_b)
    p_c2 = build_hurwitz_probe(2, m8_unit, active_ac, probe_b)
    triples_B = [(A, 1, C, O8[A][1][C]) for A in range(4) for C in range(4) if O8[A][1][C] != 0]
    p_im_B = build_outer_subset_probe(triples_B, m8_unit, active_ac, probe_b)

    # Complement dress triples: A,C in {4..7}, B in {0..3}
    triples_comp = [(A, B, C, O8[A][B][C]) for A in range(4, 8) for B in range(4) for C in range(4, 8) if O8[A][B][C] != 0]
    p_comp = build_outer_subset_probe(triples_comp, m8_unit, active_ac, probe_b)

    cases = [
        ("Ctrl_H4B", [(p_h4, eps)], [(p_im_B, eps_im)]),
        ("Even_C2_real", [(p_h4, eps), (p_c2, eps_even)], [(p_im_B, eps_im)]),
        ("Even_C2_imag", [(p_h4, eps)], [(p_im_B, eps_im), (p_c2, eps_even)]),
        ("Even_AntiAlias", [(p_h4, eps), (p_comp, eps_even)], [(p_im_B, eps_im)]),
    ]

    save_steps = [0, 20, 60, 120, 200, 280, 340, 400, 500, 750, 1000]
    save_str = ",".join(str(s) for s in save_steps)
    summary = {"save_steps": save_steps, "cases": {}}

    for cname, real_extras, imag_extras in cases:
        init_p = os.path.join(OUT_BASE, f"init_{cname}.tri2")
        write_real_init(init_p, h_unit, real_extras)
        iargs = build_imag_args(imag_extras)
        cres = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"{cname}_p{prec}")
            rc, _, err = run_engine([
                "--init-file", init_p, *iargs,
                "--prec", str(prec), "--steps", "1000", "--threads", "10",
                "--save-steps", save_str, "--out-dir", odir,
            ])
            if rc != 0:
                raise RuntimeError(f"{cname} p{prec} failed: {err}")
            snaps = {}
            for s in save_steps:
                sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                snaps[str(s)] = analyze_h4_snapshot(sp, probe_b, u_h4_ref)
            cres[f"prec{prec}"] = snaps
        summary["cases"][cname] = cres
        print(f"\n=== {cname} (512-bit) ===", flush=True)
        for s in save_steps:
            r5 = cres["prec512"][str(s)]
            r2 = cres["prec256"][str(s)]
            d256 = abs(r5["bg_ratios"]["bg_011_over_022"] - r2["bg_ratios"]["bg_011_over_022"])
            print("  tau=%4d | r1=%.4f h4_ov=%.4f E_pr=%.5f pr_im=%.4f | 03s=%.4f | bg011/022=%.5f (d256=%.1e)" % (
                s, r5["r1_pr"], r5["h4_ov"], r5["probe_total_energy"], r5["probe_imag_frac"],
                r5["pr_in_03_sites"], r5["bg_ratios"]["bg_011_over_022"], d256
            ), flush=True)

    summary["elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"\nDone in {summary['elapsed_sec']}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
