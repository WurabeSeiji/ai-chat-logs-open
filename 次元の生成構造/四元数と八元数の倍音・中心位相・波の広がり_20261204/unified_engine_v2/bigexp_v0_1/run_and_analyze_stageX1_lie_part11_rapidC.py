#!/usr/bin/env python3
"""
Stage X1: Non-N=64 Part 11 (E8 exact crystal theorem, 248^3) & Rapid C (GUT cascade Lie algebras:
SU(2) 3^3, SU(3) 8^3, SU(5) 24^3, SO(10) 45^3) on Unified BigExp Engine (bigexp_v0_1, 256 & 512 bit).

Constructs exact 600-bit mpmath structure constants (zero float64 SVD rounding error):
  (1) Part 11 exact crystal eigenvalue ladder: Tri(f_G) = -(h^v / 2) f_G for SU(2), SU(3), SU(5), SO(10), E_8.
  (2) Rapid C full-tensor antisymmetry stability (--antisym OFF vs --antisym ON) at 256 & 512 bit:
      measures exact antisymmetry-breaking step tau_break for SU(3) (8^3), SU(5) (24^3), SO(10) (45^3),
      plus 5,000-step long run for SU(3) & SU(5) (--antisym ON).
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
from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "stageX1_lie_part11_rapidC")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def snap_exact_e8_mp(val: float) -> mpmath.mpf:
    """Map exact E_8 structure constant entry in ±{1/(2√2), 1/2, 1/√2} to 600-bit mpmath."""
    s = mpmath.mpf(1) if val > 0 else mpmath.mpf(-1)
    av = abs(val)
    if abs(av - 0.5) < 1e-9:
        return s * mpmath.mpf(1) / 2
    elif abs(av - 1.0 / math.sqrt(2.0)) < 1e-9:
        return s / mpmath.sqrt(2)
    elif abs(av - 1.0 / (2.0 * math.sqrt(2.0))) < 1e-9:
        return s / (2 * mpmath.sqrt(2))
    raise ValueError(f"Unexpected E8 entry: {val}")


def gram_schmidt_mp(vecs: list[list[mpmath.mpf]]) -> list[list[mpmath.mpf]]:
    """Exact 600-bit Gram-Schmidt orthonormalization of integer/half-integer root vectors."""
    basis: list[list[mpmath.mpf]] = []
    for v in vecs:
        w = list(v)
        for u in basis:
            dot = sum(w[i] * u[i] for i in range(8))
            w = [w[i] - dot * u[i] for i in range(8)]
        nrm = mpmath.sqrt(sum(x * x for x in w))
        if nrm > mpmath.mpf("1e-50"):
            basis.append([x / nrm for x in w])
    return basis


def extract_exact_subalgebra_mp(clean_mp: dict, R: np.ndarray, coords: np.ndarray, pos_idx: list[int], allowed_nodes: list[int]):
    """Extract exact 600-bit orthonormal structure constants for simple subalgebra on allowed_nodes."""
    pos_map = {ridx: k for k, ridx in enumerate(pos_idx)}
    sub_r = [
        ridx for ridx in pos_idx
        if all(coords[ridx, k] == 0 for k in range(8) if k not in allowed_nodes)
    ]
    # Exact 600-bit Cartan basis spanning R[sub_r]
    root_vecs_mp = [[mpmath.mpf(int(round(2 * x))) / 2 for x in R[ridx]] for ridx in sub_r]
    cartan_basis = gram_schmidt_mp(root_vecs_mp)
    rk = len(cartan_basis)

    # Index mapping: 0..rk-1 -> rotated Cartan; rk.. -> X_alpha, Y_alpha for alpha in sub_r
    root_orig_idxs = []
    for ridx in sub_r:
        k = pos_map[ridx]
        root_orig_idxs.extend([8 + k, 128 + k])
    orig_to_new = {orig: rk + idx for idx, orig in enumerate(root_orig_idxs)}
    n_sub = rk + len(root_orig_idxs)

    # Build rotated structure constants in 600-bit mpmath
    sub_map: dict[tuple[int, int, int], mpmath.mpf] = {}
    for (a, b, c), v in clean_mp.items():
        # Three cases: (Cartan, root, root), (root, Cartan, root), (root, root, Cartan), or (root, root, root)
        in_c = [x < 8 for x in (a, b, c)]
        nc = sum(in_c)
        if nc == 0:
            if a in orig_to_new and b in orig_to_new and c in orig_to_new:
                key = (orig_to_new[a], orig_to_new[b], orig_to_new[c])
                sub_map[key] = sub_map.get(key, mpmath.mpf(0)) + v
        elif nc == 1:
            if in_c[0] and b in orig_to_new and c in orig_to_new:
                nb, nc_i = orig_to_new[b], orig_to_new[c]
                for r in range(rk):
                    val = cartan_basis[r][a] * v
                    if val != 0:
                        key = (r, nb, nc_i)
                        sub_map[key] = sub_map.get(key, mpmath.mpf(0)) + val
            elif in_c[1] and a in orig_to_new and c in orig_to_new:
                na, nc_i = orig_to_new[a], orig_to_new[c]
                for r in range(rk):
                    val = cartan_basis[r][b] * v
                    if val != 0:
                        key = (na, r, nc_i)
                        sub_map[key] = sub_map.get(key, mpmath.mpf(0)) + val
            elif in_c[2] and a in orig_to_new and b in orig_to_new:
                na, nb = orig_to_new[a], orig_to_new[b]
                for r in range(rk):
                    val = cartan_basis[r][c] * v
                    if val != 0:
                        key = (na, nb, r)
                        sub_map[key] = sub_map.get(key, mpmath.mpf(0)) + val

    # Drop exact zeros (< 1e-120)
    clean_sub = {k: v for k, v in sub_map.items() if abs(v) > mpmath.mpf("1e-120")}
    return n_sub, rk, clean_sub


def antisym_residual(snap_path: str) -> float:
    """Measure ||T - Antisym(T)||_F / ||T||_F from a .tri2 snapshot (float64 relative to emax)."""
    st = tbio.load_bigexp_state_mpmath(snap_path, 160)
    entries = st["entries"]
    if not entries:
        return 0.0
    emax = max(e for _, e in entries.values())
    vals = {}
    for k, (m, e) in entries.items():
        if e - emax >= -400:
            vals[k] = float(mpmath.ldexp(m, e - emax))
    n2 = sum(v * v for v in vals.values())
    if n2 == 0.0:
        return 0.0
    keys = set(vals.keys())
    all_sym_keys = set()
    for (i, j, k) in keys:
        all_sym_keys.update([(i, j, k), (j, k, i), (k, i, j), (i, k, j), (k, j, i), (j, i, k)])
    res2 = 0.0
    for (i, j, k) in all_sym_keys:
        v = vals.get((i, j, k), 0.0)
        anti = (
            vals.get((i, j, k), 0.0) + vals.get((j, k, i), 0.0) + vals.get((k, i, j), 0.0)
            - vals.get((i, k, j), 0.0) - vals.get((k, j, i), 0.0) - vals.get((j, i, k), 0.0)
        ) / 6.0
        d = v - anti
        res2 += d * d
    return math.sqrt(res2 / n2)


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    mpmath.mp.prec = 600

    print("=== Building exact 600-bit E_8 and GUT subalgebras ===", flush=True)
    simple, A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    clean_mp = {k: snap_exact_e8_mp(v) for k, v in clean.items()}

    algebras = [
        ("SU2", [0], 3, 2),
        ("SU3", [0, 1], 8, 3),
        ("SU5", [0, 1, 2, 3], 24, 5),
        ("SO10", [2, 3, 4, 5, 6], 45, 8),
    ]

    summary = {"part11_crystal_ladder": {}, "rapidC_antisym_test": {}, "long_runs_5000": {}}

    # ------------------------------------------------------------------
    # (1) Part 11 exact crystal eigenvalue ladder: SU(2), SU(3), SU(5), SO(10), E_8
    # ------------------------------------------------------------------
    init_paths = {}
    for name, nodes, expected_n, h_dual in algebras:
        n_sub, rk, sub_mp = extract_exact_subalgebra_mp(clean_mp, R, coords, pos_idx, nodes)
        assert n_sub == expected_n, f"{name}: got {n_sub} != {expected_n}"
        init_p = os.path.join(OUT_BASE, f"init_{name}_{n_sub}d.tri2")
        str_map = {k: mpmath.nstr(v, 170) for k, v in sub_mp.items()}
        tbio.write_bigexp_state_dec(init_p, n_sub, str_map, E=0, tau=0, prec_bits=512)
        init_paths[name] = (init_p, n_sub, len(sub_mp), h_dual)

    # Also write E_8 (248^3) exact 600-bit init
    init_e8 = os.path.join(OUT_BASE, "init_E8_248d.tri2")
    e8_str_map = {k: mpmath.nstr(v, 170) for k, v in clean_mp.items()}
    tbio.write_bigexp_state_dec(init_e8, 248, e8_str_map, E=0, tau=0, prec_bits=512)
    init_paths["E8"] = (init_e8, 248, len(clean_mp), 30)

    print("=== (1) Part 11 Exact Crystal Theorem (1-step 256 & 512 bit) ===", flush=True)
    for name in ["SU2", "SU3", "SU5", "SO10", "E8"]:
        init_p, n_sub, nz0, h_dual = init_paths[name]
        # Exact theoretical eigenvalue on unnormalized f_G: Tri(f) = -(h_dual / 2) f
        # On unit-norm U = f / sqrt(d * h_dual), ||Tri(U)|| / ||U||^3 = (h_dual / 2) / (d * h_dual) = 1 / (2 * d)
        theo_eff = 1.0 / (2.0 * n_sub)
        res_alg = {"dim": n_sub, "h_dual": h_dual, "init_nz": nz0, "theo_eff_tri_norm": round(theo_eff, 12)}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"crystal_{name}_p{prec}")
            t_r = time.time()
            rc, out, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "1",
                "--threads", "10", "--save-steps", "0,1", "--out-dir", odir
            ])
            el = round(time.time() - t_r, 3)
            print(f"  {name} ({n_sub}D) p={prec}: {out} ({el}s)", flush=True)
            if rc != 0:
                raise RuntimeError(err)
            # Compute exact ratio Tri(f)_ijk / f_ijk in high precision
            st0 = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000000.tri2"), prec + 64)
            st1 = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000001.tri2"), prec + 64)
            E1 = int(st1["E"])
            # Since E0 = 0, Tri(f) = 2^{E1} * st1
            with mpmath.workprec(prec + 64):
                target = -mpmath.mpf(h_dual) / 2
                max_rel_err = mpmath.mpf(0)
                for key, (m0, e0) in st0["entries"].items():
                    v0 = mpmath.ldexp(m0, e0)
                    if key in st1["entries"]:
                        m1, e1 = st1["entries"][key]
                        v1 = mpmath.ldexp(m1, e1 + E1)
                    else:
                        v1 = mpmath.mpf(0)
                    err_v = abs(v1 / v0 - target) / abs(target)
                    if err_v > max_rel_err:
                        max_rel_err = err_v
            res_alg[f"prec{prec}"] = {
                "elapsed_sec": el,
                "nz_tau1": len(st1["entries"]),
                "max_rel_err_to_minus_hdual_over_2": mpmath.nstr(max_rel_err, 6),
                "antisym_res_tau1": round(antisym_residual(os.path.join(odir, "states", "state_tau_000001.tri2")), 12),
            }
        summary["part11_crystal_ladder"][name] = res_alg

    # ------------------------------------------------------------------
    # (2) Rapid C: Full-tensor antisymmetry stability (--antisym OFF vs ON)
    #     SU(3) (8^3), SU(5) (24^3), SO(10) (45^3) for 500 steps at 256 & 512 bit
    # ------------------------------------------------------------------
    print("=== (2) Rapid C Full-Tensor Antisymmetry Test (500 steps, OFF vs ON) ===", flush=True)
    check_steps = [0, 50, 100, 150, 200, 300, 400, 500]
    save_str = ",".join(str(s) for s in check_steps)
    for name in ["SU3", "SU5", "SO10"]:
        init_p, n_sub, nz0, h_dual = init_paths[name]
        res_c = {}
        for mode_label, extra_flags in [("antisym_OFF", []), ("antisym_ON", ["--antisym"])]:
            res_c[mode_label] = {}
            for prec in (256, 512):
                odir = os.path.join(OUT_BASE, f"rapidC_{name}_{mode_label}_p{prec}")
                t_r = time.time()
                rc, out, err = run_engine([
                    "--init-file", init_p, "--prec", str(prec), "--steps", "500",
                    "--threads", "10", "--save-steps", save_str, "--out-dir", odir
                ] + extra_flags)
                el = round(time.time() - t_r, 3)
                print(f"  {name} {mode_label} p={prec}: {out} ({el}s)", flush=True)
                if rc != 0:
                    raise RuntimeError(err)
                traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
                snaps = {}
                for s in check_steps:
                    sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                    ares = antisym_residual(sp)
                    entry = {"nz": traj[s]["nz"], "antisym_res": float(f"{ares:.4e}")}
                    if s > 0:
                        eff = 2.0 ** (traj[s]["k_tri"] + traj[s]["norm_log2"] - 3.0 * traj[s - 1]["norm_log2"])
                        entry["eff_tri_norm"] = round(eff, 8)
                    snaps[f"tau{s}"] = entry
                res_c[mode_label][f"prec{prec}"] = {"elapsed_sec": el, "snapshots": snaps}
        summary["rapidC_antisym_test"][name] = res_c

    # ------------------------------------------------------------------
    # (3) Long Runs (5,000 steps): SU(3) & SU(5) with --antisym ON (256 & 512 bit)
    # ------------------------------------------------------------------
    print("=== (3) Long Runs (5,000 steps): SU(3) & SU(5) --antisym ON ===", flush=True)
    for name in ["SU3", "SU5"]:
        init_p, n_sub, nz0, h_dual = init_paths[name]
        res_l = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"long5000_{name}_antisymON_p{prec}")
            t_r = time.time()
            rc, out, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "5000",
                "--threads", "10", "--antisym", "--save-steps", "0,1000,5000", "--out-dir", odir
            ])
            el = round(time.time() - t_r, 3)
            print(f"  long5000 {name} p={prec}: {out} ({el}s)", flush=True)
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            t5000 = traj[5000]
            eff5000 = 2.0 ** (t5000["k_tri"] + t5000["norm_log2"] - 3.0 * traj[4999]["norm_log2"])
            res_l[f"prec{prec}"] = {
                "elapsed_sec": el,
                "nz_5000": t5000["nz"],
                "eff_tri_norm_5000": round(eff5000, 10),
                "antisym_res_5000": float(f"{antisym_residual(os.path.join(odir, 'states', 'state_tau_005000.tri2')):.4e}"),
            }
        summary["long_runs_5000"][name] = res_l

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "stageX1_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== Stage X1 Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
