#!/usr/bin/env python3
"""
Stage X3: Non-N=64 Rapid J 114D Exact Rational Closure SU(5) (+) 3*(5+5bar) (+) 3*(10+10bar)
on Unified BigExp Engine (bigexp_v0_1, 256 & 512 bit).

Constructs exact 600-bit mpmath 114D tensor T(a, y5, y10) with zero float64 error:
  (1) 1-step exact rational closure verification on full 114^3 tensor (256 & 512 bit):
      verifies exact rational map coefficients a' = -5/2 a^3 - 3/2 y5^3 - 9/2 y10^3,
      y5' = -5/2 a y5^2 + 1/10 y5^3, y10' = -5/2 a y10^2 - 11/10 y10^3 and zero leakage.
  (2) Pure Tri (kappa=1, --antisym ON, 200 steps) from (a=-3/5, y5=1, y10=1):
      checks 5 vs 10 sector competition at 256 & 512 bit.
  (3) kappa = 0.64 long run (--antisym ON, 1,000 steps) from (a=-3/5, y5=1, y10=1):
      checks long-term coexistence vs collapse on full 114^3 tensor at 256 & 512 bit.
"""

from __future__ import annotations
import json
import math
import os
import subprocess
import sys
import time
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import tri_bigexp_io as tbio
from run_and_analyze_stageX2_54d_rapidFHI import build_su5_generators_mp, matmul_mp

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "stageX3_114d_rapidJ")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def build_114d_mp(a_val: mpmath.mpf, y5_val: mpmath.mpf, y10_val: mpmath.mpf) -> dict[tuple[int, int, int], mpmath.mpf]:
    """Exact 600-bit 114D tensor T(a, y5, y10) with diagonal 3-gen reps."""
    gens = build_su5_generators_mp()
    entries: dict[tuple[int, int, int], mpmath.mpf] = {}

    # 0..23: su(5) structure constants
    if a_val != 0:
        for a in range(24):
            for b in range(a + 1, 24):
                AB = matmul_mp(gens[a], gens[b])
                BA = matmul_mp(gens[b], gens[a])
                C = [[AB[i][j] - BA[i][j] for j in range(5)] for i in range(5)]
                for c in range(b + 1, 24):
                    tr = mpmath.mpc(0)
                    for i in range(5):
                        for j in range(5):
                            tr += C[i][j] * gens[c][j][i]
                    val = -2 * tr.real
                    if abs(val) > mpmath.mpf("1e-120"):
                        av = a_val * val
                        for (p, q, r), sgn in [
                            ((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1),
                            ((a, c, b), -1), ((c, b, a), -1), ((b, a, c), -1),
                        ]:
                            entries[(p, q, r)] = sgn * av

    def realify_sparse(M, n: int):
        sp = []
        for i in range(n):
            for j in range(n):
                re = M[i][j].real
                im = M[i][j].imag
                if abs(re) > mpmath.mpf("1e-120"):
                    sp.append((i, j, re))
                    sp.append((n + i, n + j, re))
                if abs(im) > mpmath.mpf("1e-120"):
                    sp.append((i, n + j, -im))
                    sp.append((n + i, j, im))
        return sp

    # 24..53: 3 * (5 + 5bar) (real 10x10)
    if y5_val != 0:
        R10_sp = [realify_sparse(g, 5) for g in gens]
        for cp in range(3):
            o = 24 + 10 * cp
            for a in range(24):
                for r, c, val in R10_sp[a]:
                    mv = -y5_val * val
                    entries[(a, o + r, o + c)] = mv
                    entries[(o + r, o + c, a)] = mv
                    entries[(o + r, a, o + c)] = -mv

    # 54..113: 3 * (10 + 10bar) (real 20x20 from Lambda^2(5))
    if y10_val != 0:
        pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
        pidx = {p: k for k, p in enumerate(pairs)}
        R20_sp = []
        for g in gens:
            M = [[mpmath.mpc(0) for _ in range(10)] for _ in range(10)]
            for col, (i, j) in enumerate(pairs):
                for k in range(5):
                    if k != j:
                        sgn = 1 if k < j else -1
                        p = (k, j) if k < j else (j, k)
                        M[pidx[p]][col] += sgn * g[k][i]
                    if k != i:
                        sgn = 1 if i < k else -1
                        p = (i, k) if i < k else (k, i)
                        M[pidx[p]][col] += sgn * g[k][j]
            R20_sp.append(realify_sparse(M, 10))

        for cp in range(3):
            o = 54 + 20 * cp
            for a in range(24):
                for r, c, val in R20_sp[a]:
                    mv = -y10_val * val
                    entries[(a, o + r, o + c)] = mv
                    entries[(o + r, o + c, a)] = mv
                    entries[(o + r, a, o + c)] = -mv

    return entries


def sector_norms_114d(snap_path: str) -> dict:
    """Fractional Frobenius norms of gauge (0..23), 5+5bar (24..53), 10+10bar (54..113), and other."""
    st = tbio.load_bigexp_state_mpmath(snap_path, 160)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    g2 = s5 = s10 = other = 0.0
    for (i, j, k), (m, e) in entries.items():
        if e - emax < -400:
            continue
        v = float(mpmath.ldexp(m, e - emax))
        v2 = v * v
        if i < 24 and j < 24 and k < 24:
            g2 += v2
        elif all((x < 24 or 24 <= x < 54) for x in (i, j, k)):
            s5 += v2
        elif all((x < 24 or x >= 54) for x in (i, j, k)):
            s10 += v2
        else:
            other += v2
    tot = g2 + s5 + s10 + other
    if tot == 0.0:
        return {"gauge": 0.0, "rep5": 0.0, "rep10": 0.0, "other": 0.0}
    return {
        "gauge": round(math.sqrt(g2 / tot), 8),
        "rep5": round(math.sqrt(s5 / tot), 8),
        "rep10": round(math.sqrt(s10 / tot), 8),
        "other": round(math.sqrt(other / tot), 8),
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    mpmath.mp.prec = 600

    print("=== Building exact 600-bit 114D tensors ===", flush=True)
    t_unit = build_114d_mp(mpmath.mpf(1), mpmath.mpf(1), mpmath.mpf(1))
    t_init = build_114d_mp(mpmath.mpf(-3) / 5, mpmath.mpf(1), mpmath.mpf(1))

    init_unit = os.path.join(OUT_BASE, "init_114d_111.tri2")
    init_run = os.path.join(OUT_BASE, "init_114d_m06_1_1.tri2")
    tbio.write_bigexp_state_dec(init_unit, 114, {k: mpmath.nstr(v, 170) for k, v in t_unit.items()}, E=0, tau=0, prec_bits=512)
    tbio.write_bigexp_state_dec(init_run, 114, {k: mpmath.nstr(v, 170) for k, v in t_init.items()}, E=0, tau=0, prec_bits=512)
    print(f"114D init nz={len(t_unit)}", flush=True)

    summary = {"init_nz": len(t_unit), "exact_rational_closure": {}, "pure_tri_200": {}, "kappa064_long1000": {}}

    # ------------------------------------------------------------------
    # (1) 1-step exact rational closure test on (1, 1, 1):
    #     Expected: a' = -2.5 - 1.5 - 4.5 = -8.5 (-17/2)
    #               y5' = -2.5 + 0.1 = -2.4 (-12/5)
    #               y10' = -2.5 - 1.1 = -3.6 (-18/5)
    # ------------------------------------------------------------------
    print("=== (1) 114D 1-step Exact Rational Closure Check (256 & 512 bit) ===", flush=True)
    for prec in (256, 512):
        odir = os.path.join(OUT_BASE, f"closure_111_p{prec}")
        t_r = time.time()
        rc, out, err = run_engine([
            "--init-file", init_unit, "--prec", str(prec), "--steps", "1",
            "--threads", "10", "--save-steps", "0,1", "--out-dir", odir
        ])
        el = round(time.time() - t_r, 3)
        print(f"  114D closure p={prec}: {out} ({el}s)", flush=True)
        if rc != 0:
            raise RuntimeError(err)
        st0 = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000000.tri2"), prec + 64)
        st1 = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000001.tri2"), prec + 64)
        E1 = int(st1["E"])
        with mpmath.workprec(prec + 64):
            targets = {
                "gauge": mpmath.mpf(-17) / 2,
                "rep5": mpmath.mpf(-12) / 5,
                "rep10": mpmath.mpf(-18) / 5,
            }
            max_err = {"gauge": mpmath.mpf(0), "rep5": mpmath.mpf(0), "rep10": mpmath.mpf(0)}
            for key, (m0, e0) in st0["entries"].items():
                i, j, k = key
                v0 = mpmath.ldexp(m0, e0)
                m1, e1 = st1["entries"][key]
                v1 = mpmath.ldexp(m1, e1 + E1)
                if i < 24 and j < 24 and k < 24:
                    sec = "gauge"
                elif all((x < 24 or 24 <= x < 54) for x in (i, j, k)):
                    sec = "rep5"
                else:
                    sec = "rep10"
                err_v = abs(v1 / v0 - targets[sec]) / abs(targets[sec])
                if err_v > max_err[sec]:
                    max_err[sec] = err_v
            # Check leak outside st0 support
            leak_keys = set(st1["entries"].keys()) - set(st0["entries"].keys())
            max_leak = mpmath.mpf(0)
            for lk in leak_keys:
                ml, el_l = st1["entries"][lk]
                val = abs(mpmath.ldexp(ml, el_l + E1))
                if val > max_leak:
                    max_leak = val
        summary["exact_rational_closure"][f"prec{prec}"] = {
            "elapsed_sec": el,
            "nz_tau1": len(st1["entries"]),
            "max_rel_err": {k: mpmath.nstr(v, 6) for k, v in max_err.items()},
            "leak_count": len(leak_keys),
            "max_abs_leak": mpmath.nstr(max_leak, 6),
        }

    # ------------------------------------------------------------------
    # (2) Pure Tri (200 steps, --antisym ON) from (-3/5, 1, 1)
    # ------------------------------------------------------------------
    print("=== (2) 114D Pure Tri (200 steps, --antisym ON) ===", flush=True)
    for prec in (256, 512):
        odir = os.path.join(OUT_BASE, f"pure200_p{prec}")
        t_r = time.time()
        rc, out, err = run_engine([
            "--init-file", init_run, "--antisym", "--prec", str(prec), "--steps", "200",
            "--threads", "10", "--save-steps", "0,50,100,200", "--out-dir", odir
        ])
        el = round(time.time() - t_r, 3)
        print(f"  114D pure200 p={prec}: {out} ({el}s)", flush=True)
        if rc != 0:
            raise RuntimeError(err)
        traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
        snaps = {}
        for s in (50, 100, 200):
            sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
            eff = 2.0 ** (traj[s]["k_tri"] + traj[s]["norm_log2"] - 3.0 * traj[s - 1]["norm_log2"])
            snaps[f"tau{s}"] = {"nz": traj[s]["nz"], "eff_tri_norm": round(eff, 8), "sectors": sector_norms_114d(sp)}
        summary["pure_tri_200"][f"prec{prec}"] = {"elapsed_sec": el, "snapshots": snaps}

    # ------------------------------------------------------------------
    # (3) kappa = 0.64 long run (1,000 steps, --antisym ON)
    # ------------------------------------------------------------------
    print("=== (3) 114D kappa=0.64 Long Run (1,000 steps, --antisym ON) ===", flush=True)
    for prec in (256, 512):
        odir = os.path.join(OUT_BASE, f"kappa064_1000_p{prec}")
        t_r = time.time()
        rc, out, err = run_engine([
            "--init-file", init_run, "--kappa", "64/100", "--antisym",
            "--prec", str(prec), "--steps", "1000",
            "--threads", "10", "--save-steps", "0,200,400,1000", "--out-dir", odir
        ])
        el = round(time.time() - t_r, 3)
        print(f"  114D k=0.64 (1000 steps) p={prec}: {out} ({el}s)", flush=True)
        if rc != 0:
            raise RuntimeError(err)
        traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
        snaps = {}
        for s in (200, 400, 1000):
            sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
            eff = 2.0 ** (traj[s]["k_tri"] + traj[s]["norm_log2"] - 3.0 * traj[s - 1]["norm_log2"])
            snaps[f"tau{s}"] = {"nz": traj[s]["nz"], "eff_tri_norm": round(eff, 8), "sectors": sector_norms_114d(sp)}
        summary["kappa064_long1000"][f"prec{prec}"] = {"elapsed_sec": el, "snapshots": snaps}

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "stageX3_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== Stage X3 Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
