#!/usr/bin/env python3
"""
Deferred Additional Experiment B (Supplement):
  B1: Sedenion S_16 (N=16, exact +-1 Cayley-Dickson table) for tau = 1,000 steps
      on unified bigexp_v0_1 engine (256-bit & 512-bit, no per-step norm division).
  B2: Symmetric Sandwich Operator S(T)_{ijk} = sum_{p,q,r} T_{ipq} T_{rjq} T_{rpk}
      in 256-bit & 512-bit mpmath:
        (a) Exact identity S(T) + Tri(T) = 0 on generic antisymmetric N=6 tensor in Lambda^3
        (b) Exact action and 50-step iteration of S(T) on O_8 (8^3 octonion table)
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

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_B_supplement")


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


def run_B1_sedenion_1000():
    S16 = np.array(make_mult_table(16), dtype=np.int64)
    entries = {}
    for i in range(16):
        for j in range(16):
            for k in range(16):
                v = int(S16[i, j, k])
                if v != 0:
                    entries[(i, j, k)] = v
    init_p = os.path.join(OUT_BASE, "init_S16_exact.tri2")
    tbio.write_bigexp_state_dec(init_p, 16, entries, E=0, tau=0, prec_bits=512)
    print(f"[B1] Wrote S_16 exact init (nz={len(entries)})", flush=True)

    res = {"nz_init": len(entries), "steps": 1000, "runs": {}}
    save_steps = "0,1,2,10,100,500,998,999,1000"
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"S16_1000_p{prec}")
        rc, _, err = run_engine([
            "--init-file", init_p, "--steps", "1000", "--prec", str(prec),
            "--threads", "4", "--save-steps", save_steps, "--out-dir", od,
        ])
        if rc != 0:
            raise RuntimeError(f"S16 failed p{prec}: {err}")
        traj = tbio.load_trajectory(os.path.join(od, "trajectory.tsv"))
        st1000 = tbio.load_bigexp_state_mpmath(os.path.join(od, "states", "state_tau_001000.tri2"), prec + 64)
        d_998_1000 = proj_dist_states(
            os.path.join(od, "states", "state_tau_000998.tri2"),
            os.path.join(od, "states", "state_tau_001000.tri2"),
            prec + 64,
        )
        d_999_1000 = proj_dist_states(
            os.path.join(od, "states", "state_tau_000999.tri2"),
            os.path.join(od, "states", "state_tau_001000.tri2"),
            prec + 64,
        )
        res["runs"][str(prec)] = {
            "nz_1000": len(st1000["entries"]),
            "E_1000_bitlen": abs(st1000["E"]).bit_length(),
            "E_1000_sign": 1 if st1000["E"] >= 0 else -1,
            "dist_998_1000": d_998_1000,
            "dist_999_1000": d_999_1000,
            "last5_k_tri": [r["k_tri"] for r in traj[-5:]],
        }
    res["dist_256_512_tau1000"] = proj_dist_states(
        os.path.join(OUT_BASE, "S16_1000_p256", "states", "state_tau_001000.tri2"),
        os.path.join(OUT_BASE, "S16_1000_p512", "states", "state_tau_001000.tri2"),
        eval_prec=320,
    )
    print(
        f"[B1] S_16 tau=1000 | p256 nz={res['runs']['256']['nz_1000']} d(998,1000)={res['runs']['256']['dist_998_1000']} d(999,1000)={res['runs']['256']['dist_999_1000']} | "
        f"d(256,512)={res['dist_256_512_tau1000']}",
        flush=True,
    )
    return res


def op_S_mp(T, N):
    """S(T)_{ijk} = sum_{p,q,r} T[i,p,q] T[r,j,q] T[r,p,k] using matrix form S(T)_j = sum_p M_p M_j^T M_p?
    Wait: M_p[i, q] = T[i, p, q], M_j[r, q] = T[r, j, q], M_p[r, k] = T[r, p, k] ->
    (M_p @ M_j^T)[i, r] = sum_q T[i, p, q] T[r, j, q], then @ M_p -> sum_r (M_p M_j^T)[i,r] T[r,p,k].
    Exact!"""
    # M[p][i][q] = T[i][p][q]
    out = [[[mpmath.mpf(0)] * N for _ in range(N)] for _ in range(N)]
    for p in range(N):
        # Mp[i][q] = T[i][p][q]
        for j in range(N):
            # A[i][r] = sum_q T[i][p][q] * T[r][j][q]
            for i in range(N):
                row_ip = T[i][p]
                for r in range(N):
                    row_rj = T[r][j]
                    s = mpmath.mpf(0)
                    for q in range(N):
                        if row_ip[q] != 0 and row_rj[q] != 0:
                            s += row_ip[q] * row_rj[q]
                    if s != 0:
                        row_rp = T[r][p]
                        for k in range(N):
                            if row_rp[k] != 0:
                                out[i][j][k] += s * row_rp[k]
    return out


def op_Tri_mp(T, N):
    out = [[[mpmath.mpf(0)] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for p in range(N):
            for q in range(N):
                v1 = T[i][p][q]
                if v1 == 0:
                    continue
                for j in range(N):
                    for r in range(N):
                        v2 = T[q][j][r]
                        if v2 == 0:
                            continue
                        v12 = v1 * v2
                        for k in range(N):
                            v3 = T[r][p][k]
                            if v3 != 0:
                                out[i][j][k] += v12 * v3
    return out


def run_B2_sym_sandwich():
    res = {"lambda3_N6": {}, "O8_action": {}}
    O8_np = np.array(make_mult_table(8), dtype=np.int64)
    for prec in (256, 512):
        with mpmath.workprec(prec):
            # (a) Generic antisymmetric N=6 tensor in Lambda^3
            N = 6
            A = [[[mpmath.mpf(0)] * N for _ in range(N)] for _ in range(N)]
            for i in range(N):
                for j in range(i + 1, N):
                    for k in range(j + 1, N):
                        val = mpmath.sin(mpmath.mpf(1 + i + 3 * j + 7 * k))
                        for (a, b, c), sgn in (
                            ((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1),
                            ((i, k, j), -1), ((k, j, i), -1), ((j, i, k), -1),
                        ):
                            A[a][b][c] = sgn * val
            SA = op_S_mp(A, N)
            TA = op_Tri_mp(A, N)
            max_err = max(abs(SA[i][j][k] + TA[i][j][k]) for i in range(N) for j in range(N) for k in range(N))
            norm_T = mpmath.sqrt(sum(TA[i][j][k] ** 2 for i in range(N) for j in range(N) for k in range(N)))
            res["lambda3_N6"][str(prec)] = {
                "max_abs_S_plus_Tri": mpmath.nstr(max_err, 6),
                "rel_err": mpmath.nstr(max_err / norm_T, 6),
            }

            # (b) Exact action of S on O_8
            O8 = [[[mpmath.mpf(int(O8_np[i, j, k])) for k in range(8)] for j in range(8)] for i in range(8)]
            SO8 = op_S_mp(O8, 8)
            S2O8 = op_S_mp(SO8, 8)
            # Check if S(O8) is proportional to O8
            nO = mpmath.sqrt(sum(O8[i][j][k] ** 2 for i in range(8) for j in range(8) for k in range(8)))
            nSO = mpmath.sqrt(sum(SO8[i][j][k] ** 2 for i in range(8) for j in range(8) for k in range(8)))
            dot = sum(O8[i][j][k] * SO8[i][j][k] for i in range(8) for j in range(8) for k in range(8))
            lam_est = dot / (nO * nO)
            err_fp = mpmath.sqrt(sum((SO8[i][j][k] - lam_est * O8[i][j][k]) ** 2 for i in range(8) for j in range(8) for k in range(8))) / nSO
            res["O8_action"][str(prec)] = {
                "norm_SO8_over_norm_O8": mpmath.nstr(nSO / nO, 12),
                "rayleigh_lam": mpmath.nstr(lam_est, 12),
                "rel_err_proportional_to_O8": mpmath.nstr(err_fp, 8),
            }
    print(f"[B2] Lambda^3 N=6 S+Tri rel_err: 256={res['lambda3_N6']['256']['rel_err']}, 512={res['lambda3_N6']['512']['rel_err']}", flush=True)
    print(f"[B2] S(O8): lam={res['O8_action']['512']['rayleigh_lam']}, rel_err={res['O8_action']['512']['rel_err_proportional_to_O8']}", flush=True)
    return res


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    b1 = run_B1_sedenion_1000()
    b2 = run_B2_sym_sandwich()
    summary = {"elapsed_sec": round(time.time() - t0, 2), "B1_S16_1000": b1, "B2_sym_sandwich": b2}
    with open(os.path.join(OUT_BASE, "summary_B_supplement.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done B in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
