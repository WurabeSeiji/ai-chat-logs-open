#!/usr/bin/env python3
"""
Deferred Additional Experiment A1: Rapid Report E §6 E7 Matched Initial Condition
on Unified Unlimited-Exponent Engine (bigexp_v0_1, 256-bit & 512-bit).

Exact matched setup to `cmp_ops_phi_to_octonion_rapidE_extra_v0.py` part_c():
  T_0 = phi8 / ||phi8|| + 0.1 * (O8 - phi8) / ||O8 - phi8|| + eta * P_q
  where P_q = (P - proj_{V5}(P)) / ||...|| (built in 600-bit mpmath precision),
  P in { sin(1+i+2j+3k), cos(1+i*j+k), e_(1,2,4) },
  eta in { 1e-14, 1e-10, 1e-6 },
  4,000 steps of pure Tri (no per-step norm division, power-of-two scaling).

Resolves whether the endpoint rank [2,2,2] vs [1,1,1] for e_(1,2,4) was due to
initial-condition difference or float64 rounding.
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
from cmp_ops_common_v0 import cd_table
from cmp_ops_g2_phi_spectrum_v0 import g2_phi
from cmp_ops_phi_to_octonion_flow_E_v0 import basis_v5

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_A1_rapidE_e7")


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


def unfolding_ranks_and_svals(T: np.ndarray):
    ranks_1e6 = []
    ranks_1e12 = []
    svals_top = []
    for m in range(3):
        M = np.moveaxis(T, m, 0).reshape(8, 64)
        s = np.linalg.svd(M, compute_uv=False)
        s0 = s[0] if s[0] > 0 else 1.0
        rel = s / s0
        ranks_1e6.append(int(np.sum(rel > 1e-6)))
        ranks_1e12.append(int(np.sum(rel > 1e-12)))
        svals_top.append([round(float(x), 8) for x in rel[:4]])
    return ranks_1e6, ranks_1e12, svals_top


def build_exact_basis_v5_mp(prec: int = 600):
    """Build exact orthonormal V5 basis in mpmath from exact integer/sqrt(7)/sqrt(42) structure."""
    O_np = cd_table(8)
    phi_np = np.zeros((8, 8, 8))
    phi_np[1:, 1:, 1:] = g2_phi()
    B_np = basis_v5()  # shape (5, 8, 8, 8)
    # Recognize exact entries of B_np: they are 0, +-1, +-1/sqrt(7), +-1/sqrt(42)
    with mpmath.workprec(prec):
        B_mp = []
        cands = [
            (1.0, mpmath.mpf(1)),
            (1.0 / np.sqrt(7.0), mpmath.mpf(1) / mpmath.sqrt(7)),
            (1.0 / np.sqrt(42.0), mpmath.mpf(1) / mpmath.sqrt(42)),
        ]
        for a in range(5):
            ba = {}
            for i in range(8):
                for j in range(8):
                    for k in range(8):
                        v = B_np[a, i, j, k]
                        if abs(v) < 1e-12:
                            continue
                        sgn = 1 if v > 0 else -1
                        av = abs(v)
                        matched = None
                        for fv, mv in cands:
                            if abs(av - fv) < 1e-12:
                                matched = sgn * mv
                                break
                        assert matched is not None, f"Unexpected V5 entry {v}"
                        ba[(i, j, k)] = matched
            # Verify unit norm
            n2 = sum(val * val for val in ba.values())
            assert abs(n2 - 1) < mpmath.mpf("1e-150"), f"V5 norm err {n2}"
            B_mp.append(ba)

        phi_mp = {}
        unit_mp = {}
        for i in range(8):
            for j in range(8):
                for k in range(8):
                    vp = int(round(phi_np[i, j, k]))
                    vo = int(round(O_np[i, j, k]))
                    vu = vo - vp
                    if vp != 0:
                        phi_mp[(i, j, k)] = mpmath.mpf(vp)
                    if vu != 0:
                        unit_mp[(i, j, k)] = mpmath.mpf(vu)
        n_phi = mpmath.sqrt(sum(v * v for v in phi_mp.values()))
        n_unit = mpmath.sqrt(sum(v * v for v in unit_mp.values()))
        phi_hat = {idx: v / n_phi for idx, v in phi_mp.items()}
        unit_hat = {idx: v / n_unit for idx, v in unit_mp.items()}
    return B_mp, phi_hat, unit_hat


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    prec_init = 600
    B_mp, phi_hat, unit_hat = build_exact_basis_v5_mp(prec_init)

    perts = ["sin_1_i_2j_3k", "cos_1_ij_k", "e_1_2_4"]
    etas = ["1e-14", "1e-10", "1e-6"]
    steps = 4000
    results = []

    with mpmath.workprec(prec_init):
        # Build exact P_q (projected out of V5, unit norm)
        pq_dict = {}
        for pname in perts:
            P = {}
            for i in range(8):
                for j in range(8):
                    for k in range(8):
                        if pname == "sin_1_i_2j_3k":
                            v = mpmath.sin(1 + i + 2 * j + 3 * k)
                        elif pname == "cos_1_ij_k":
                            v = mpmath.cos(1 + i * j + k)
                        elif pname == "e_1_2_4":
                            v = mpmath.mpf(1) if (i == 1 and j == 2 and k == 4) else mpmath.mpf(0)
                        else:
                            raise ValueError(pname)
                        if v != 0:
                            P[(i, j, k)] = v
            # Project out V5
            Pq = dict(P)
            for ba in B_mp:
                dot = sum(Pq.get(idx, mpmath.mpf(0)) * bv for idx, bv in ba.items())
                if dot != 0:
                    for idx, bv in ba.items():
                        Pq[idx] = Pq.get(idx, mpmath.mpf(0)) - dot * bv
            n_pq = mpmath.sqrt(sum(v * v for v in Pq.values()))
            pq_dict[pname] = {idx: v / n_pq for idx, v in Pq.items() if abs(v) > mpmath.mpf("1e-170")}

        for pname in perts:
            Pq = pq_dict[pname]
            for eta_s in etas:
                eta = mpmath.mpf(eta_s)
                T0 = {}
                all_keys = set(phi_hat.keys()) | set(unit_hat.keys()) | set(Pq.keys())
                for idx in all_keys:
                    v = phi_hat.get(idx, mpmath.mpf(0)) + mpmath.mpf("0.1") * unit_hat.get(idx, mpmath.mpf(0)) + eta * Pq.get(idx, mpmath.mpf(0))
                    if v != 0:
                        T0[idx] = mpmath.nstr(v, 175)
                tag = f"{pname}_eta_{eta_s}"
                init_path = os.path.join(OUT_BASE, f"init_{tag}.tri2")
                tbio.write_bigexp_state_dec(init_path, 8, T0, E=0, tau=0, prec_bits=512)

                case_res = {"pert": pname, "eta": eta_s, "steps": steps, "runs": {}}
                for prec in (256, 512):
                    rdir = os.path.join(OUT_BASE, f"{tag}_p{prec}")
                    rc, out, err = run_engine([
                        "--init-file", init_path,
                        "--steps", str(steps),
                        "--prec", str(prec),
                        "--threads", "1",
                        "--save-steps", "20,40,80,4000",
                        "--out-dir", rdir,
                    ])
                    if rc != 0:
                        raise RuntimeError(f"Engine failed {tag} p{prec}: {err}")
                    fin = os.path.join(rdir, "states", f"state_tau_{steps:06d}.tri2")
                    T_fin = load_normalized_np(fin)
                    r6, r12, sv = unfolding_ranks_and_svals(T_fin)
                    # Fixed point check: dist(Tri(T), T)
                    P_fin = np.einsum("ipq,qjr,rpk->ijk", T_fin, T_fin, T_fin, optimize=True)
                    nP = float(np.linalg.norm(P_fin))
                    cos_fp = abs(float(np.sum(T_fin * P_fin))) / max(nP, 1e-300)
                    dist_fp = float(np.sqrt(max(0.0, 1.0 - min(1.0, cos_fp * cos_fp))))
                    st_fin = tbio.load_bigexp_state_mpmath(fin, 256)
                    E_fin = st_fin["E"]
                    case_res["runs"][str(prec)] = {
                        "ranks_1e6": r6,
                        "ranks_1e12": r12,
                        "svals_top4": sv,
                        "dist_TriT_T": dist_fp,
                        "E_final": str(E_fin),
                    }
                d_256_512 = proj_dist_states(
                    os.path.join(OUT_BASE, f"{tag}_p256", "states", f"state_tau_{steps:06d}.tri2"),
                    os.path.join(OUT_BASE, f"{tag}_p512", "states", f"state_tau_{steps:06d}.tri2"),
                    eval_prec=320,
                )
                case_res["dist_256_vs_512"] = d_256_512
                results.append(case_res)
                r256 = case_res["runs"]["256"]
                r512 = case_res["runs"]["512"]
                print(
                    f"[A1] {pname:14s} eta={eta_s:5s} | "
                    f"256: r6={r256['ranks_1e6']} r12={r256['ranks_1e12']} fp={r256['dist_TriT_T']:.2e} | "
                    f"512: r6={r512['ranks_1e6']} r12={r512['ranks_1e12']} fp={r512['dist_TriT_T']:.2e} | "
                    f"d(256,512)={d_256_512}",
                    flush=True,
                )

    summary = {"elapsed_sec": round(time.time() - t0, 2), "cases": results}
    with open(os.path.join(OUT_BASE, "summary_A1_rapidE_e7.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done A1 in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
