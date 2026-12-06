#!/usr/bin/env python3
"""
Deferred Additional Experiment A3: Part 10 Seeded [GEN-1] & [GEN-3]
on Unified Unlimited-Exponent Engine (bigexp_v0_1, 256-bit & 512-bit).

Exact matched setup to `tri_loop_part10_ckm_cp_generations_v0.py`:
  - [GEN-1]: J_off + 0.12 * P_u / P_d, tau=60, kappa in {0.10, 0.25, 0.40, 0.50, 0.625, 0.70, 0.80, 0.90, 1.00},
             --sign-align ON, 256-bit & 512-bit.
             Extracts 3x3 Hermitian H_u, H_d via J_7 = L_{e7}, CKM angles (theta_12, theta_23, theta_13),
             Jarlskog invariant |J_CP|, Koide Q(m_u), Q(m_d), and mass hierarchy m3/m1.
  - [GEN-3]: J_off + 0.04 * P_u, tau=400, representative 15 kappa values across [0.10, 1.00],
             --sign-align ON, 256-bit & 512-bit.
             Checks period, dominant frequency, Koide Q, and 256 vs 512-bit agreement.
"""

from __future__ import annotations
import json
import os
import subprocess
import sys
import time
from fractions import Fraction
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
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_A3_part10_cp")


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


def koide_Q(ms):
    ms = np.maximum(np.array(ms, dtype=np.float64), 0.0)
    sr = float(np.sum(np.sqrt(ms)))
    return float(np.sum(ms) / (sr * sr)) if sr > 1e-15 else 0.0


def extract_3x3_complex_mass_matrix(U: np.ndarray, J7_mat: np.ndarray) -> np.ndarray:
    M24 = U[3:27, :, :].reshape(24, 27 * 27)
    G24 = M24 @ M24.T
    H = np.zeros((3, 3), dtype=np.complex128)
    for g1 in range(3):
        for g2 in range(3):
            blk = G24[g1 * 8 : (g1 + 1) * 8, g2 * 8 : (g2 + 1) * 8]
            H[g1, g2] = float(np.trace(blk)) + 1j * float(np.trace(blk @ J7_mat))
    return 0.5 * (H + H.conj().T)


def compute_ckm_and_jarlskog(Hu: np.ndarray, Hd: np.ndarray):
    eu, Uu = np.linalg.eigh(Hu)
    ed, Ud = np.linalg.eigh(Hd)
    V = Uu.conj().T @ Ud
    absV = np.abs(V)
    J_cp = float(np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])))
    s13 = float(np.clip(absV[0, 2], 0.0, 1.0))
    c13 = np.sqrt(max(1.0 - s13 * s13, 1e-15))
    s12 = float(np.clip(absV[0, 1] / c13, 0.0, 1.0))
    s23 = float(np.clip(absV[1, 2] / c13, 0.0, 1.0))
    th12 = float(np.degrees(np.arcsin(s12)))
    th23 = float(np.degrees(np.arcsin(s23)))
    th13 = float(np.degrees(np.arcsin(s13)))
    return eu, ed, abs(J_cp), (th12, th23, th13)


def build_yukawa_pert_mp(dir_diag, dir_off12, dir_off23, dir_off13, w_gen, w_mix):
    P = {}
    offs = [3, 11, 19]
    for g, wg in enumerate(w_gen):
        idx = offs[g] + dir_diag
        P[(idx, idx, idx)] = P.get((idx, idx, idx), mpmath.mpf(0)) + mpmath.mpf(wg)
    pairs_mix = [(0, 1, dir_off12, "1"), (1, 2, dir_off23, "0.4"), (0, 2, dir_off13, "0.15")]
    wm_base = mpmath.mpf(w_mix)
    for g1, g2, d_ax, wm_s in pairs_mix:
        wm = wm_base * mpmath.mpf(wm_s)
        i1, i2 = offs[g1] + 0, offs[g2] + d_ax
        j_env = offs[g1] + dir_diag
        P[(i1, j_env, i2)] = P.get((i1, j_env, i2), mpmath.mpf(0)) + wm
        P[(i2, j_env, i1)] = P.get((i2, j_env, i1), mpmath.mpf(0)) + wm
        i1b, i2b = offs[g1] + d_ax, offs[g2] + 0
        P[(i1b, j_env, i2b)] = P.get((i1b, j_env, i2b), mpmath.mpf(0)) - mpmath.mpf("0.5") * wm
    nP = mpmath.sqrt(sum(v * v for v in P.values()))
    return {k: v / nP for k, v in P.items() if v != 0}


def detect_period_and_freq(series: np.ndarray, max_p: int = 32, tol: float = 1e-5):
    n = len(series)
    amp = float(np.max(series) - np.min(series))
    if amp < 1e-10:
        return 1, 0.0, "0/1", amp
    p_found = 0
    for p in range(1, max_p + 1):
        if float(np.max(np.abs(series[-p:] - series[-2 * p : -p]))) < tol * max(amp, 1.0):
            p_found = p
            break
    s0 = series - np.mean(series)
    spec = np.abs(np.fft.rfft(s0))
    spec[0] = 0.0
    k_peak = int(np.argmax(spec))
    freq = k_peak / float(n)
    frac = Fraction(freq).limit_denominator(24)
    return p_found, freq, f"{frac.numerator}/{frac.denominator}", amp


def parse_traj_norm_log2(traj_path: str) -> np.ndarray:
    rows = tbio.load_trajectory(traj_path)
    vals = []
    for r in rows[1:]:
        vals.append(float(r["k_tri"]) + float(r["norm_log2"]))
    return np.array(vals, dtype=np.float64)


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    _, _, J_off, _ = build_j3o_tensors(O8)
    J7_full = O8[7, :, :].T.copy()

    with mpmath.workprec(600):
        # Exact J_off unit-normalized in 600-bit
        joff_raw = {}
        for i in range(27):
            for j in range(27):
                for k in range(27):
                    v = J_off[i, j, k]
                    if abs(v) > 1e-12:
                        joff_raw[(i, j, k)] = mpmath.mpf(1 if v > 0 else -1)
        n_joff = mpmath.sqrt(mpmath.mpf(len(joff_raw)))
        joff_hat = {k: v / n_joff for k, v in joff_raw.items()}

        Pu = build_yukawa_pert_mp(4, 5, 1, 2, ("1", "0.35", "0.12"), "0.30")
        Pd = build_yukawa_pert_mp(6, 7, 3, 5, ("1", "0.40", "0.15"), "0.30")

        def write_seeded(name: str, pert: dict, eps_s: str) -> str:
            eps = mpmath.mpf(eps_s)
            all_k = set(joff_hat.keys()) | set(pert.keys())
            T = {k: joff_hat.get(k, mpmath.mpf(0)) + eps * pert.get(k, mpmath.mpf(0)) for k in all_k}
            nT = mpmath.sqrt(sum(v * v for v in T.values()))
            T_str = {k: mpmath.nstr(v / nT, 175) for k, v in T.items() if v != 0}
            p = os.path.join(OUT_BASE, f"init_{name}.tri2")
            tbio.write_bigexp_state_dec(p, 27, T_str, E=0, tau=0, prec_bits=512)
            return p

        init_u_012 = write_seeded("gen1_u_012", Pu, "0.12")
        init_d_012 = write_seeded("gen1_d_012", Pd, "0.12")
        init_u_004 = write_seeded("gen3_u_004", Pu, "0.04")

    # ==========================================================
    # [GEN-1] CKM & Jarlskog J_CP at tau=60 (256 & 512 bit)
    # ==========================================================
    gen1_kappas = ["0.10", "0.25", "0.40", "0.50", "0.625", "0.70", "0.80", "0.90", "1.00"]
    gen1_results = []
    for ks in gen1_kappas:
        rec = {"kappa": ks, "tau": 60, "runs": {}}
        for prec in (256, 512):
            du = os.path.join(OUT_BASE, f"gen1_u_k{ks}_p{prec}")
            dd = os.path.join(OUT_BASE, f"gen1_d_k{ks}_p{prec}")
            for init_p, out_d in ((init_u_012, du), (init_d_012, dd)):
                target_st = os.path.join(out_d, "states", "state_tau_000060.tri2")
                if not os.path.exists(target_st):
                    rc, _, err = run_engine([
                        "--init-file", init_p,
                        "--steps", "60",
                        "--kappa", ks,
                        "--sign-align",
                        "--prec", str(prec),
                        "--threads", "4",
                        "--save-steps", "60",
                        "--out-dir", out_d,
                    ])
                    if rc != 0:
                        raise RuntimeError(f"Engine failed gen1 k={ks} p={prec}: {err}")
            Uu = load_normalized_np(os.path.join(du, "states", "state_tau_000060.tri2"))
            Ud = load_normalized_np(os.path.join(dd, "states", "state_tau_000060.tri2"))
            eu, ed, jcp, (t12, t23, t13) = compute_ckm_and_jarlskog(
                extract_3x3_complex_mass_matrix(Uu, J7_full),
                extract_3x3_complex_mass_matrix(Ud, J7_full),
            )
            rec["runs"][str(prec)] = {
                "theta_12": round(t12, 4),
                "theta_23": round(t23, 4),
                "theta_13": round(t13, 4),
                "abs_J_CP": jcp,
                "koide_u": round(koide_Q(eu), 5),
                "koide_d": round(koide_Q(ed), 5),
                "m3_over_m1_u": round(float(eu[2] / max(eu[0], 1e-12)), 4),
            }
        rec["dist_u_256_512"] = proj_dist_states(
            os.path.join(OUT_BASE, f"gen1_u_k{ks}_p256", "states", "state_tau_000060.tri2"),
            os.path.join(OUT_BASE, f"gen1_u_k{ks}_p512", "states", "state_tau_000060.tri2"),
        )
        rec["dist_d_256_512"] = proj_dist_states(
            os.path.join(OUT_BASE, f"gen1_d_k{ks}_p256", "states", "state_tau_000060.tri2"),
            os.path.join(OUT_BASE, f"gen1_d_k{ks}_p512", "states", "state_tau_000060.tri2"),
        )
        gen1_results.append(rec)
        r5 = rec["runs"]["512"]
        print(
            f"[A3 GEN-1] k={ks:5s} | th=({r5['theta_12']:6.3f}, {r5['theta_23']:6.3f}, {r5['theta_13']:6.3f}) "
            f"|J_CP|={r5['abs_J_CP']:.4e} Qu={r5['koide_u']:.4f} Qd={r5['koide_d']:.4f} "
            f"d_u={rec['dist_u_256_512']} d_d={rec['dist_d_256_512']}",
            flush=True,
        )

    # ==========================================================
    # [GEN-3] tau=400 representative kappa sweep (256 & 512 bit)
    # ==========================================================
    gen3_kappas = ["0.10", "0.25", "0.40", "0.625", "0.80", "1.00"]
    gen3_results = []
    for ks in gen3_kappas:
        rec = {"kappa": ks, "tau": 400, "runs": {}}
        for prec in (256, 512):
            od = os.path.join(OUT_BASE, f"gen3_u_k{ks}_p{prec}")
            target_st = os.path.join(od, "states", "state_tau_000400.tri2")
            if not os.path.exists(target_st):
                rc, _, err = run_engine([
                    "--init-file", init_u_004,
                    "--steps", "400",
                    "--kappa", ks,
                    "--sign-align",
                    "--prec", str(prec),
                    "--threads", "10",
                    "--save-steps", "400",
                    "--out-dir", od,
                ])
                if rc != 0:
                    raise RuntimeError(f"Engine failed gen3 k={ks} p={prec}: {err}")
            U = load_normalized_np(os.path.join(od, "states", "state_tau_000400.tri2"))
            Hu = extract_3x3_complex_mass_matrix(U, J7_full)
            eu = np.linalg.eigvalsh(Hu)
            traj = parse_traj_norm_log2(os.path.join(od, "trajectory.tsv"))
            tail = traj[-128:]
            p, freq, fstr, amp = detect_period_and_freq(tail, max_p=32, tol=1e-5)
            rec["runs"][str(prec)] = {
                "period": p,
                "freq_str": fstr,
                "amp_log2": amp,
                "koide_u": round(koide_Q(eu), 5),
                "m3_over_m1_u": round(float(eu[2] / max(eu[0], 1e-12)), 4),
            }
        rec["dist_256_512"] = proj_dist_states(
            os.path.join(OUT_BASE, f"gen3_u_k{ks}_p256", "states", "state_tau_000400.tri2"),
            os.path.join(OUT_BASE, f"gen3_u_k{ks}_p512", "states", "state_tau_000400.tri2"),
        )
        gen3_results.append(rec)
        r2 = rec["runs"]["256"]
        r5 = rec["runs"]["512"]
        print(
            f"[A3 GEN-3] k={ks:5s} | 256: p={r2['period']:2d} ({r2['freq_str']:>4s}) Q={r2['koide_u']:.4f} | "
            f"512: p={r5['period']:2d} ({r5['freq_str']:>4s}) Q={r5['koide_u']:.4f} | d={rec['dist_256_512']}",
            flush=True,
        )

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "gen1": gen1_results,
        "gen3": gen3_results,
    }
    with open(os.path.join(OUT_BASE, "summary_A3_part10_cp.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done A3 in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
