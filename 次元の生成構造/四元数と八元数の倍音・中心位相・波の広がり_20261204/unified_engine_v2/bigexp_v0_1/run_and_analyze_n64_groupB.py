#!/usr/bin/env python3
"""
N64 Group B:
  (1) Part 6 SC-3: 2-particle critical collapse boundary (0.265 vs 0.270, 40 steps)
      vs 1-particle (0.270 vs 0.275) — verifies collapse threshold lowering by 2nd particle.
  (2) Part 5 / Part 6 Spin-2 (sigma_x) phase shift dependence on background H phase
      (H at tau=400 vs H at tau=401 -> checks whether sign of delta_theta flips with H phase!).
  (3) Part 9 Full 64D kappa sweep at kappa in {0.6340, 0.6395, 0.6440} (200 steps, 256 & 512 bit):
      Checks whether the float64 "2.08x resonance jump at kappa=0.6395" exists under pow2 multiprecision.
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
from run_and_analyze_n64_groupA import build_P4_at_site, load_dense_f64_from_tri2

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC_400 = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
H_SRC_500 = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000500.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n64_groupB")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def extract_site0_phase(U: np.ndarray, active_ac: list[int]) -> float:
    a0, a1 = active_ac[0], active_ac[1]
    T6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
    B = T6[0, 0, 0, [a0, a1], 0, :][:, [a0, a1]]
    c0 = 0.5 * (B[0, 0] + B[1, 1])
    cJ = 0.5 * (B[1, 0] - B[0, 1])
    return float(math.atan2(cJ, c0))


def wrap_pi(x: float) -> float:
    return (x + math.pi) % (2.0 * math.pi) - math.pi


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    h400, m8_400, ac400, pb400 = extract_H_and_M8(H_SRC_400)
    h500, m8_500, ac500, pb500 = extract_H_and_M8(H_SRC_500)
    summary = {"active_ac": ac400, "probe_b": pb400}

    # ------------------------------------------------------------------
    # (1) Part 6 SC-3: 2-particle critical collapse boundary (40 steps)
    # ------------------------------------------------------------------
    print("=== (1) Part 6 SC-3: 2-particle critical collapse boundary ===", flush=True)
    p4_0 = build_P4_at_site(0, m8_400, ac400, pb400)
    p4_1 = build_P4_at_site(1, m8_400, ac400, pb400)
    p4_two = {}
    with mpmath.workprec(600):
        for k in set(p4_0.keys()) | set(p4_1.keys()):
            p4_two[k] = p4_0.get(k, mpmath.mpf(0)) + p4_1.get(k, mpmath.mpf(0))

    sc3 = {}
    for eps_label, eps_str in [("0.268", "268/1000"), ("0.270", "270/1000")]:
        init_p = os.path.join(OUT_BASE, f"init_2p_eps{eps_label}.tri2")
        write_superposed_init(init_p, h400, p4_two, eps_str)
        sc3[eps_label] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"sc3_2p_eps{eps_label}_p{prec}")
            rc, _, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "40",
                "--threads", "10", "--save-steps", "40", "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(err)
            st = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000040.tri2"), prec + 64)
            emax = max(e for _, e in st["entries"].values())
            dom_nz = sum(1 for _, e in st["entries"].values() if e >= emax - 20)
            sc3[eps_label][f"prec{prec}"] = {"exact_nz": len(st["entries"]), "dom_nz": dom_nz}
    summary["part6_sc3_two_particle"] = sc3

    # ------------------------------------------------------------------
    # (2) Part 5/6 Spin-2 (sigma_x) phase shift vs background H phase (tau=400 vs tau=500)
    # ------------------------------------------------------------------
    print("=== (2) Part 5/6 Spin-2 sigma_x phase shift vs H phase ===", flush=True)
    sx_res = {}
    for htag, h_u, ac in [("H_tau400", h400, ac400), ("H_tau500", h500, ac500)]:
        # Build sigma_x probe on site A=0, b=0, inner active_ac
        a0, a1 = ac[0], ac[1]
        with mpmath.workprec(600):
            inv_s2 = mpmath.mpf(1) / mpmath.sqrt(2)
            sx_probe = {(a0, 0, a1): inv_s2, (a1, 0, a0): inv_s2}
        init_bg = os.path.join(OUT_BASE, f"init_bg_{htag}.tri2")
        init_sx = os.path.join(OUT_BASE, f"init_sx_{htag}.tri2")
        write_superposed_init(init_bg, h_u, {}, "0")
        write_superposed_init(init_sx, h_u, sx_probe, "2/100")

        sx_res[htag] = {}
        for prec in (256, 512):
            od_bg = os.path.join(OUT_BASE, f"sx_bg_{htag}_p{prec}")
            od_sx = os.path.join(OUT_BASE, f"sx_pr_{htag}_p{prec}")
            for ip, od in [(init_bg, od_bg), (init_sx, od_sx)]:
                rc, _, err = run_engine([
                    "--init-file", ip, "--prec", str(prec), "--steps", "10",
                    "--threads", "10", "--save-steps", "2,10", "--out-dir", od
                ])
                if rc != 0:
                    raise RuntimeError(err)
            dth = {}
            for t in (2, 10):
                Ub, _ = load_dense_f64_from_tri2(os.path.join(od_bg, "states", f"state_tau_{t:06d}.tri2"))
                Us, _ = load_dense_f64_from_tri2(os.path.join(od_sx, "states", f"state_tau_{t:06d}.tri2"))
                dth[f"tau{t}"] = round(wrap_pi(extract_site0_phase(Us, ac) - extract_site0_phase(Ub, ac)), 10)
            sx_res[htag][f"prec{prec}"] = dth
    summary["part5_6_spin2_phase_shift"] = sx_res

    # ------------------------------------------------------------------
    # (3) Part 9 Full 64D kappa sweep: 0.6340, 0.6395, 0.6440 (200 steps, 256 & 512 bit)
    # ------------------------------------------------------------------
    print("=== (3) Part 9 Full 64D kappa sweep (0.6340, 0.6395, 0.6440, 200 steps) ===", flush=True)
    p9_res = {}
    for klabel, kstr in [("0.6340", "6340/10000"), ("0.6395", "6395/10000"), ("0.6440", "6440/10000")]:
        p9_res[klabel] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"part9_64d_k{klabel}_p{prec}")
            rc, out, err = run_engine([
                "--init", "O8xO8", "--seed", "0,1,0,5/100",
                "--kappa", kstr, "--prec", str(prec), "--steps", "200",
                "--threads", "10", "--save-steps", "0,199,200", "--out-dir", odir
            ])
            print(f"  k={klabel} p={prec}: {out}", flush=True)
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            t199, t200 = traj[199], traj[200]
            eff_tri_norm = 2.0 ** (t200["k_tri"] + t200["norm_log2"] - 3.0 * t199["norm_log2"])
            p9_res[klabel][f"prec{prec}"] = {
                "nz_200": t200["nz"],
                "k_tri_200": t200["k_tri"],
                "k_mix_200": t200["k_mix"],
                "eff_tri_norm_200": round(eff_tri_norm, 8),
            }
    summary["part9_64d_kappa"] = p9_res

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "n64_groupB_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== Group B Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
