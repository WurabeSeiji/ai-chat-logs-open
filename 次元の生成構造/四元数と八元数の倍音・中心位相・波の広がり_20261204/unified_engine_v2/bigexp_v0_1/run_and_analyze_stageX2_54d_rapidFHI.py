#!/usr/bin/env python3
"""
Stage X2: Non-N=64 Rapid F / Rapid H / Rapid I / Hexagon 54D Anti-Jacobi 2-Block Crystal
SU(5) (+) 3*(5 + 5bar) on Unified BigExp Engine (bigexp_v0_1, 256 & 512 bit).

Constructs exact 600-bit mpmath 54D tensor T(x, y1, y2, y3) with zero float64 error:
  (1) Rapid F exact positive-eigenvalue fixed point U* (x = -3/5, y1=y2=y3=1): 1-step relative error
      at 256 & 512 bit.
  (2) Pure Tri (kappa=1) 500 steps (--antisym OFF vs ON) at 256 & 512 bit.
  (3) Rapid H/I/Hexagon full-54D kappa sweep (kappa in {0.50, 0.64, 0.70}, --antisym ON) with explicit
      3-generation perturbation y = (1 + 1/1000, 1, 1 - 1/1000): 500 steps + 2,000-step long run at
      kappa = 0.64 and 0.70.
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
from run_and_analyze_stageX1_lie_part11_rapidC import antisym_residual

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "stageX2_54d_rapidFHI")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def build_su5_generators_mp():
    """Exact 600-bit mpmath 24 anti-Hermitian 5x5 generators of su(5), Tr(T_a T_b) = -1/2 delta_ab."""
    gens = []
    half = mpmath.mpf(1) / 2
    for i in range(5):
        for j in range(i + 1, 5):
            A = [[mpmath.mpc(0) for _ in range(5)] for _ in range(5)]
            A[i][j] = mpmath.mpc(half, 0)
            A[j][i] = mpmath.mpc(-half, 0)
            gens.append(A)
            B = [[mpmath.mpc(0) for _ in range(5)] for _ in range(5)]
            B[i][j] = mpmath.mpc(0, half)
            B[j][i] = mpmath.mpc(0, half)
            gens.append(B)
    for k in range(1, 5):
        D = [[mpmath.mpc(0) for _ in range(5)] for _ in range(5)]
        v = mpmath.mpf(1) / mpmath.sqrt(mpmath.mpf(2 * k * (k + 1)))
        for m in range(k):
            D[m][m] = mpmath.mpc(0, v)
        D[k][k] = mpmath.mpc(0, -k * v)
        gens.append(D)
    return gens


def matmul_mp(A, B):
    n = len(A)
    out = [[mpmath.mpc(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik == 0:
                continue
            for j in range(n):
                bkj = B[k][j]
                if bkj != 0:
                    out[i][j] += aik * bkj
    return out


def build_54d_mp(x_val: mpmath.mpf, y_vals: tuple[mpmath.mpf, mpmath.mpf, mpmath.mpf]) -> dict[tuple[int, int, int], mpmath.mpf]:
    """Exact 600-bit 54D tensor T = x f_su(5) + sum_{cp=0..2} y_cp T_{su(5)^V_cp^V_cp}."""
    gens = build_su5_generators_mp()
    entries: dict[tuple[int, int, int], mpmath.mpf] = {}

    # Structure constants f_{abc} = -2 Re Tr([T_a, T_b] T_c)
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
                    xv = x_val * val
                    for (p, q, r), sgn in [
                        ((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1),
                        ((a, c, b), -1), ((c, b, a), -1), ((b, a, c), -1),
                    ]:
                        entries[(p, q, r)] = sgn * xv

    # Real 10x10 rep R10[a]
    R10_sparse = []
    for a in range(24):
        g = gens[a]
        sp = []
        for i in range(5):
            for j in range(5):
                re = g[i][j].real
                im = g[i][j].imag
                if abs(re) > mpmath.mpf("1e-120"):
                    sp.append((i, j, re))
                    sp.append((5 + i, 5 + j, re))
                if abs(im) > mpmath.mpf("1e-120"):
                    sp.append((i, 5 + j, -im))
                    sp.append((5 + i, j, im))
        R10_sparse.append(sp)

    for cp in range(3):
        o = 24 + 10 * cp
        yc = y_vals[cp]
        if yc == 0:
            continue
        for a in range(24):
            for r, c, val in R10_sparse[a]:
                mv = -yc * val
                entries[(a, o + r, o + c)] = mv
                entries[(o + r, o + c, a)] = mv
                entries[(o + r, a, o + c)] = -mv

    return entries


def sector_norms_54d(snap_path: str) -> dict:
    """Compute fractional Frobenius norms of gauge (0..23) and 3 generations (24..33, 34..43, 44..53)."""
    st = tbio.load_bigexp_state_mpmath(snap_path, 160)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    g2 = 0.0
    gen2 = [0.0, 0.0, 0.0]
    other2 = 0.0
    for (i, j, k), (m, e) in entries.items():
        if e - emax < -400:
            continue
        v = float(mpmath.ldexp(m, e - emax))
        v2 = v * v
        if i < 24 and j < 24 and k < 24:
            g2 += v2
        else:
            # Check which generation block the matter indices belong to
            mats = [idx for idx in (i, j, k) if idx >= 24]
            if len(mats) == 2 and (mats[0] - 24) // 10 == (mats[1] - 24) // 10:
                gen2[(mats[0] - 24) // 10] += v2
            else:
                other2 += v2
    tot = g2 + sum(gen2) + other2
    if tot == 0.0:
        return {"gauge": 0.0, "gen": [0.0, 0.0, 0.0], "other": 0.0}
    return {
        "gauge": round(math.sqrt(g2 / tot), 8),
        "gen": [round(math.sqrt(x / tot), 8) for x in gen2],
        "other": round(math.sqrt(other2 / tot), 8),
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    mpmath.mp.prec = 600

    print("=== Building exact 600-bit 54D anti-Jacobi 2-block tensors ===", flush=True)
    x_star = mpmath.mpf(-3) / 5
    t_star = build_54d_mp(x_star, (mpmath.mpf(1), mpmath.mpf(1), mpmath.mpf(1)))
    t_pert = build_54d_mp(
        x_star,
        (mpmath.mpf(1001) / 1000, mpmath.mpf(1), mpmath.mpf(999) / 1000),
    )

    init_star = os.path.join(OUT_BASE, "init_54d_Ustar.tri2")
    init_pert = os.path.join(OUT_BASE, "init_54d_Upert.tri2")
    tbio.write_bigexp_state_dec(init_star, 54, {k: mpmath.nstr(v, 170) for k, v in t_star.items()}, E=0, tau=0, prec_bits=512)
    tbio.write_bigexp_state_dec(init_pert, 54, {k: mpmath.nstr(v, 170) for k, v in t_pert.items()}, E=0, tau=0, prec_bits=512)
    print(f"54D init nz={len(t_star)}", flush=True)

    summary = {"init_nz": len(t_star), "rapidF_exact_fp": {}, "pure_tri_500": {}, "kappa_sweep_3gen": {}}

    # ------------------------------------------------------------------
    # (1) Rapid F: 1-step exact positive-eigenvalue fixed point check
    # ------------------------------------------------------------------
    print("=== (1) Rapid F 1-step exact fixed point U* (256 & 512 bit) ===", flush=True)
    for prec in (256, 512):
        odir = os.path.join(OUT_BASE, f"fp_Ustar_p{prec}")
        t_r = time.time()
        rc, out, err = run_engine([
            "--init-file", init_star, "--prec", str(prec), "--steps", "1",
            "--threads", "10", "--save-steps", "0,1", "--out-dir", odir
        ])
        el = round(time.time() - t_r, 3)
        print(f"  U* p={prec}: {out} ({el}s)", flush=True)
        if rc != 0:
            raise RuntimeError(err)
        st0 = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000000.tri2"), prec + 64)
        st1 = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000001.tri2"), prec + 64)
        E1 = int(st1["E"])
        with mpmath.workprec(prec + 64):
            ratios = []
            for key, (m0, e0) in st0["entries"].items():
                v0 = mpmath.ldexp(m0, e0)
                m1, e1 = st1["entries"][key]
                v1 = mpmath.ldexp(m1, e1 + E1)
                ratios.append(v1 / v0)
            lam = ratios[0]
            max_spread = max(abs(r - lam) / abs(lam) for r in ratios)
        summary["rapidF_exact_fp"][f"prec{prec}"] = {
            "elapsed_sec": el,
            "nz_tau1": len(st1["entries"]),
            "eigenvalue_lambda": mpmath.nstr(lam, 18),
            "max_rel_spread": mpmath.nstr(max_spread, 6),
        }

    # ------------------------------------------------------------------
    # (2) Pure Tri (kappa=1) 500 steps on U*: --antisym OFF vs ON
    # ------------------------------------------------------------------
    print("=== (2) Pure Tri (500 steps) on U*: OFF vs ON ===", flush=True)
    for mode_label, extra in [("antisym_OFF", []), ("antisym_ON", ["--antisym"])]:
        summary["pure_tri_500"][mode_label] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"pure500_{mode_label}_p{prec}")
            t_r = time.time()
            rc, out, err = run_engine([
                "--init-file", init_star, "--prec", str(prec), "--steps", "500",
                "--threads", "10", "--save-steps", "0,100,200,500", "--out-dir", odir
            ] + extra)
            el = round(time.time() - t_r, 3)
            print(f"  pure500 {mode_label} p={prec}: {out} ({el}s)", flush=True)
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            snaps = {}
            for s in (100, 200, 500):
                sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                eff = 2.0 ** (traj[s]["k_tri"] + traj[s]["norm_log2"] - 3.0 * traj[s - 1]["norm_log2"])
                snaps[f"tau{s}"] = {
                    "nz": traj[s]["nz"],
                    "eff_tri_norm": round(eff, 8),
                    "antisym_res": float(f"{antisym_residual(sp):.4e}"),
                    "sectors": sector_norms_54d(sp),
                }
            summary["pure_tri_500"][mode_label][f"prec{prec}"] = {"elapsed_sec": el, "snapshots": snaps}

    # ------------------------------------------------------------------
    # (3) Full 54D kappa sweep with 3-generation perturbation (--antisym ON)
    #     kappa = 0.50 (500 steps), 0.64 & 0.70 (2,000 steps long run!)
    # ------------------------------------------------------------------
    print("=== (3) Full 54D kappa sweep with 3-gen perturbation (--antisym ON) ===", flush=True)
    for klabel, kstr, nsteps, saves in [
        ("0.50", "50/100", 500, [0, 100, 500]),
        ("0.64", "64/100", 2000, [0, 200, 500, 1000, 2000]),
        ("0.70", "70/100", 2000, [0, 200, 500, 1000, 2000]),
    ]:
        summary["kappa_sweep_3gen"][klabel] = {}
        save_str = ",".join(str(s) for s in saves)
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"kappa_{klabel}_s{nsteps}_p{prec}")
            t_r = time.time()
            rc, out, err = run_engine([
                "--init-file", init_pert, "--kappa", kstr, "--antisym",
                "--prec", str(prec), "--steps", str(nsteps),
                "--threads", "10", "--save-steps", save_str, "--out-dir", odir
            ])
            el = round(time.time() - t_r, 3)
            print(f"  54D k={klabel} ({nsteps} steps) p={prec}: {out} ({el}s)", flush=True)
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            snaps = {}
            for s in saves:
                if s == 0:
                    continue
                sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                eff = 2.0 ** (traj[s]["k_tri"] + traj[s]["norm_log2"] - 3.0 * traj[s - 1]["norm_log2"])
                snaps[f"tau{s}"] = {
                    "nz": traj[s]["nz"],
                    "eff_tri_norm": round(eff, 8),
                    "sectors": sector_norms_54d(sp),
                }
            summary["kappa_sweep_3gen"][klabel][f"prec{prec}"] = {"elapsed_sec": el, "snapshots": snaps}

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "stageX2_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== Stage X2 Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
