#!/usr/bin/env python3
"""
N64-Stage 4: Part 7 & Part 10 (N=27 Exceptional Jordan Algebra J_3(O) & J_off)
on Unified Unlimited-Exponent Engine (bigexp_v0_1).

Verifies:
  (A) Pure J_off (24D off-diagonal 3-generation product inside N=27):
      - Unseeded pure Tri (kappa=1, 200 steps, 256 & 512 bit): exact fixed point Tri(J_off) = c * J_off
      - Unseeded kappa mixing (kappa in {1/4, 2/5, 3/4}, 200 steps, --sign-align, 256 & 512 bit):
        Checks Part 10 [GEN-0] claim of "rational attractors 1/6, 1/12" (which float64 audit found
        were rounding-seeded escapes from the exact fixed point J_off!).
  (B) Full J_3(O) (27D, unseeded, kappa=1, 100 steps, 256 & 512 bit):
      Checks Part 7 [J3-1] collapse to equal-weight diagonal rank-1 point E1, E2, E3.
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
from tri_loop_part7_jordan_generations_v0 import build_j3o_tensors

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n27_part7_10_j3o")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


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


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    J_full, _, J_off, _ = build_j3o_tensors(O8)

    # Convert J_off to exact integer ±1 tensor (since all nonzero entries of J_off are ±1/(2*sqrt(2)))
    joff_map = {}
    for i in range(27):
        for j in range(27):
            for k in range(27):
                v = J_off[i, j, k]
                if abs(v) > 1e-12:
                    joff_map[(i, j, k)] = 1 if v > 0 else -1

    # Convert J_full cleanly (entries are 0, ±1, ±1/2, ±1/(2*sqrt(2)))
    jfull_map = {}
    with mpmath.workprec(600):
        inv2s2 = mpmath.mpf(1) / (2 * mpmath.sqrt(2))
        for i in range(27):
            for j in range(27):
                for k in range(27):
                    v = J_full[i, j, k]
                    if abs(v) < 1e-12:
                        continue
                    # Recognize exact value
                    av = abs(v)
                    sg = 1 if v > 0 else -1
                    if abs(av - 1.0) < 1e-9:
                        jfull_map[(i, j, k)] = str(sg)
                    elif abs(av - 0.5) < 1e-9:
                        jfull_map[(i, j, k)] = f"{sg}/2"
                    elif abs(av - 1.0 / (2 * np.sqrt(2))) < 1e-9:
                        jfull_map[(i, j, k)] = mpmath.nstr(sg * inv2s2, 170)
                    else:
                        jfull_map[(i, j, k)] = repr(float(v))

    init_joff = os.path.join(OUT_BASE, "init_J_off_exact.tri2")
    init_jfull = os.path.join(OUT_BASE, "init_J_full_exact.tri2")
    tbio.write_bigexp_state_dec(init_joff, 27, joff_map, E=0, tau=0, prec_bits=512)
    tbio.write_bigexp_state_dec(init_jfull, 27, jfull_map, E=0, tau=0, prec_bits=512)
    print(f"Built exact N=27 J_off (nz={len(joff_map)}) and J_full (nz={len(jfull_map)})")

    summary = {"joff_nz": len(joff_map), "jfull_nz": len(jfull_map), "J_off_unseeded": {}, "J_full_unseeded": {}}

    # (A) Pure J_off unseeded: kappa in {1, 1/4, 2/5, 3/4}, 200 steps
    for kstr in ["1", "1/4", "2/5", "3/4"]:
        kname = kstr.replace("/", "_")
        extra = ["--sign-align"] if kstr != "1" else []
        summary["J_off_unseeded"][kstr] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"Joff_k{kname}_p{prec}")
            rc, out, err = run_engine([
                "--init-file", init_joff, "--kappa", kstr, *extra,
                "--prec", str(prec), "--steps", "200", "--threads", "10",
                "--save-steps", "0,50,100,200", "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            d200 = proj_dist_states(
                os.path.join(odir, "states", "state_tau_000000.tri2"),
                os.path.join(odir, "states", "state_tau_000200.tri2"),
                prec + 64,
            )
            summary["J_off_unseeded"][kstr][f"prec{prec}"] = {
                "nz_200": traj[-1]["nz"],
                "dist_from_Joff_at_tau200": d200,
                "k_tri_first3": [r["k_tri"] for r in traj[1:4]],
            }

    # (B) Full J_3(O) unseeded: kappa=1, 100 steps
    for prec in (256, 512):
        odir = os.path.join(OUT_BASE, f"Jfull_k1_p{prec}")
        rc, out, err = run_engine([
            "--init-file", init_jfull, "--kappa", "1",
            "--prec", str(prec), "--steps", "100", "--threads", "10",
            "--save-steps", "0,20,100", "--out-dir", odir
        ])
        if rc != 0:
            raise RuntimeError(err)
        st100 = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000100.tri2"), prec + 64)
        entries = st100["entries"]
        emax = max(e for _, e in entries.values())
        dom_keys = sorted(k for k, (_, e) in entries.items() if e >= emax - 20)
        summary["J_full_unseeded"][f"prec{prec}"] = {
            "exact_nz_100": len(entries),
            "dom_nz_100": len(dom_keys),
            "dom_keys_sample": dom_keys[:10],
            "min_e_bitlen_100": min(e for _, e in entries.values()).bit_length(),
        }

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "n27_stage4_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== N64-Stage 4 (N=27 J3(O)) Complete in {summary['total_elapsed_sec']}s ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
