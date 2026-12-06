#!/usr/bin/env python3
"""
Deferred Additional Experiment A6: Rapid Report J
  Part 1: Full 114^3 with Yukawa h != 0 (T_yuk) on bigexp_v0_1 (256 & 512-bit):
          - 1-step closure leak check
          - 200-step evolution at kappa = 0.20 (--antisym --sign-align)
  Part 2: Full 122^3 (su(5) + su(3)_F + (5,3) + (10,3) + T_yuk) 7-variable closure
          1-step verification on bigexp_v0_1 (256 & 512-bit)
  Part 3: Full 114^3 (h = 0) pure-gauge collapse boundary scan for
          kappa in {0.20, 0.35, 0.50, 0.58, 0.62, 0.64} (300 steps, 256 & 512-bit)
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
from tri_loop_114d_su5_5_10_yukawa_map_v0 import build_su5_reps, build_5_10_10_tensor
from tri_loop_114d_4var_exact_and_casimir_theorem_v0 import build_suN_gens

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_A6_rapidJ_114_122")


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


def write_np_tensor_dec(path: str, T: np.ndarray, tol: float = 1e-14):
    N = T.shape[0]
    nz = np.argwhere(np.abs(T) > tol)
    entries = {(int(i), int(j), int(k)): repr(float(T[i, j, k])) for i, j, k in nz}
    tbio.write_bigexp_state_dec(path, N, entries, E=0, tau=0, prec_bits=512)
    return len(entries)


def build_114_basis_tensors(f5, R10, R20, pairs5):
    D = 114
    B_G = np.zeros((D, D, D))
    B_G[:24, :24, :24] = f5

    B_5 = np.zeros((D, D, D))
    for c in range(3):
        oc = 24 + 10 * c
        for g in range(24):
            M = -R10[g]
            B_5[g, oc:oc + 10, oc:oc + 10] = M
            B_5[oc:oc + 10, oc:oc + 10, g] = M
            B_5[oc:oc + 10, g, oc:oc + 10] = -M

    B_10 = np.zeros((D, D, D))
    for c in range(3):
        oc = 54 + 20 * c
        for g in range(24):
            M = -R20[g]
            B_10[g, oc:oc + 20, oc:oc + 20] = M
            B_10[oc:oc + 20, oc:oc + 20, g] = M
            B_10[oc:oc + 20, g, oc:oc + 20] = -M

    B51010 = build_5_10_10_tensor(pairs5)
    T_yuk = np.zeros((D, D, D))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5 = 24 + 10 * c
        o10d = 54 + 20 * d
        o10e = 54 + 20 * e
        T_yuk[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        T_yuk[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        T_yuk[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)

    return [B_G, B_5, B_10, T_yuk]


def measure_114_energies(T: np.ndarray):
    eG = float(np.sum(T[:24, :24, :24] ** 2))
    # Matter 5-rep (gauge-5-5 blocks)
    e5 = float(np.sum(T[:24, 24:54, 24:54] ** 2) + np.sum(T[24:54, 24:54, :24] ** 2) + np.sum(T[24:54, :24, 24:54] ** 2))
    # Matter 10-rep (gauge-10-10 blocks)
    e10 = float(np.sum(T[:24, 54:114, 54:114] ** 2) + np.sum(T[54:114, 54:114, :24] ** 2) + np.sum(T[54:114, :24, 54:114] ** 2))
    # Yukawa (5-10-10 blocks)
    eY = float(np.sum(T[24:54, 54:114, 54:114] ** 2) + np.sum(T[54:114, 54:114, 24:54] ** 2) + np.sum(T[54:114, 24:54, 54:114] ** 2))
    return {"eG": round(eG, 6), "e5": round(e5, 6), "e10": round(e10, 6), "eYuk": round(eY, 6)}


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()

    gens5, f5, R10, R20, pairs5 = build_su5_reps()
    basis4 = build_114_basis_tensors(f5, R10, R20, pairs5)
    norms4 = [float(np.sum(B * B)) for B in basis4]

    # ==========================================================
    # Part 1: Full 114^3 with Yukawa (h != 0)
    # ==========================================================
    v4_yuk = [-0.17, 0.31, -0.23, 0.27]
    T_114_yuk = sum(v4_yuk[i] * basis4[i] for i in range(4))
    T_114_yuk /= np.linalg.norm(T_114_yuk)
    p_114_yuk = os.path.join(OUT_BASE, "init_114_yuk.tri2")
    nz_114y = write_np_tensor_dec(p_114_yuk, T_114_yuk)
    print(f"[A6-P1] Built 114D Yukawa init (nz={nz_114y})", flush=True)

    p1_res = {"nz": nz_114y, "step1_closure": {}, "evo_k0.20_200st": {}}
    # 1-step closure leak (pure Tri)
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"114_yuk_step1_p{prec}")
        rc, _, err = run_engine([
            "--init-file", p_114_yuk, "--steps", "1", "--prec", str(prec),
            "--threads", "10", "--save-steps", "1", "--out-dir", od,
        ])
        if rc != 0:
            raise RuntimeError(err)
        T1 = load_normalized_np(os.path.join(od, "states", "state_tau_000001.tri2"))
        proj = sum((float(np.sum(T1 * basis4[i])) / norms4[i]) * basis4[i] for i in range(4))
        leak = float(np.linalg.norm(T1 - proj) / np.linalg.norm(T1))
        p1_res["step1_closure"][str(prec)] = {"leak_4var": leak, "energies": measure_114_energies(T1)}
    p1_res["step1_dist_256_512"] = proj_dist_states(
        os.path.join(OUT_BASE, "114_yuk_step1_p256", "states", "state_tau_000001.tri2"),
        os.path.join(OUT_BASE, "114_yuk_step1_p512", "states", "state_tau_000001.tri2"),
    )
    print(f"[A6-P1] 114D Yukawa 1-step leak: 256={p1_res['step1_closure']['256']['leak_4var']:.3e}, 512={p1_res['step1_closure']['512']['leak_4var']:.3e}, d={p1_res['step1_dist_256_512']}", flush=True)

    # 200-step evolution at kappa = 0.20 (--antisym --sign-align)
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"114_yuk_k0.20_200st_p{prec}")
        rc, _, err = run_engine([
            "--init-file", p_114_yuk, "--steps", "200", "--kappa", "0.20",
            "--antisym", "--sign-align", "--prec", str(prec),
            "--threads", "10", "--save-steps", "50,100,200", "--out-dir", od,
        ])
        if rc != 0:
            raise RuntimeError(err)
        snaps = {}
        for st in (50, 100, 200):
            Ts = load_normalized_np(os.path.join(od, "states", f"state_tau_{st:06d}.tri2"))
            snaps[str(st)] = measure_114_energies(Ts)
        p1_res["evo_k0.20_200st"][str(prec)] = snaps
    p1_res["evo_dist_256_512_tau200"] = proj_dist_states(
        os.path.join(OUT_BASE, "114_yuk_k0.20_200st_p256", "states", "state_tau_000200.tri2"),
        os.path.join(OUT_BASE, "114_yuk_k0.20_200st_p512", "states", "state_tau_000200.tri2"),
    )
    print(f"[A6-P1] 114D Yukawa k=0.20 tau=200: 512={p1_res['evo_k0.20_200st']['512']['200']}, d(256,512)={p1_res['evo_dist_256_512_tau200']}", flush=True)

    # ==========================================================
    # Part 2: Full 122^3 7-variable closure 1-step verification
    # ==========================================================
    gens3 = build_suN_gens(3)
    f3 = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            C = gens3[a] @ gens3[b] - gens3[b] @ gens3[a]
            for c in range(8):
                f3[a, b, c] = -2.0 * np.real(np.trace(C @ gens3[c]))

    D122 = 122
    B122_G = np.zeros((D122, D122, D122)); B122_G[:24, :24, :24] = f5
    B122_F = np.zeros((D122, D122, D122)); B122_F[24:32, 24:32, 24:32] = f3
    B122_5 = np.zeros((D122, D122, D122))
    for c in range(3):
        oc = 32 + 10 * c
        for g in range(24):
            M = -R10[g]
            B122_5[g, oc:oc + 10, oc:oc + 10] = M
            B122_5[oc:oc + 10, oc:oc + 10, g] = M
            B122_5[oc:oc + 10, g, oc:oc + 10] = -M
    B122_10 = np.zeros((D122, D122, D122))
    for c in range(3):
        oc = 62 + 20 * c
        for g in range(24):
            M = -R20[g]
            B122_10[g, oc:oc + 20, oc:oc + 20] = M
            B122_10[oc:oc + 20, oc:oc + 20, g] = M
            B122_10[oc:oc + 20, g, oc:oc + 20] = -M

    def make_family_block(gens_F, n_c):
        mats = []
        I_n = np.eye(n_c)
        for gf in gens_F:
            M = np.zeros((6 * n_c, 6 * n_c))
            for c in range(3):
                oc = 2 * n_c * c
                for d in range(3):
                    od = 2 * n_c * d
                    gr, gi = gf[c, d].real, gf[c, d].imag
                    if gr == 0.0 and gi == 0.0:
                        continue
                    blk = np.zeros((2 * n_c, 2 * n_c))
                    blk[:n_c, :n_c] = gr * I_n
                    blk[:n_c, n_c:] = -gi * I_n
                    blk[n_c:, :n_c] = gi * I_n
                    blk[n_c:, n_c:] = gr * I_n
                    M[oc:oc + 2 * n_c, od:od + 2 * n_c] = blk
            mats.append(M)
        return mats

    RF5 = make_family_block(gens3, 5)
    RF10 = make_family_block(gens3, 10)
    B122_F5 = np.zeros((D122, D122, D122))
    for a in range(8):
        M = -RF5[a]
        B122_F5[24 + a, 32:62, 32:62] = M
        B122_F5[32:62, 32:62, 24 + a] = M
        B122_F5[32:62, 24 + a, 32:62] = -M
    B122_F10 = np.zeros((D122, D122, D122))
    for a in range(8):
        M = -RF10[a]
        B122_F10[24 + a, 62:122, 62:122] = M
        B122_F10[62:122, 62:122, 24 + a] = M
        B122_F10[62:122, 24 + a, 62:122] = -M

    B51010 = build_5_10_10_tensor(pairs5)
    B122_Y = np.zeros((D122, D122, D122))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5 = 32 + 10 * c
        o10d = 62 + 20 * d
        o10e = 62 + 20 * e
        B122_Y[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        B122_Y[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        B122_Y[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)

    basis7 = [B122_G, B122_F, B122_5, B122_10, B122_F5, B122_F10, B122_Y]
    norms7 = [float(np.sum(B * B)) for B in basis7]
    v7 = [-0.17, -0.21, 0.31, -0.23, 0.19, -0.13, 0.27]
    T_122 = sum(v7[i] * basis7[i] for i in range(7))
    T_122 /= np.linalg.norm(T_122)
    p_122 = os.path.join(OUT_BASE, "init_122_7var.tri2")
    nz_122 = write_np_tensor_dec(p_122, T_122)
    print(f"[A6-P2] Built 122D 7-var init (nz={nz_122})", flush=True)

    p2_res = {"nz": nz_122, "step1": {}}
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"122_7var_step1_p{prec}")
        rc, _, err = run_engine([
            "--init-file", p_122, "--steps", "1", "--prec", str(prec),
            "--threads", "10", "--save-steps", "1", "--out-dir", od,
        ])
        if rc != 0:
            raise RuntimeError(err)
        T1 = load_normalized_np(os.path.join(od, "states", "state_tau_000001.tri2"))
        proj = sum((float(np.sum(T1 * basis7[i])) / norms7[i]) * basis7[i] for i in range(7))
        leak = float(np.linalg.norm(T1 - proj) / np.linalg.norm(T1))
        p2_res["step1"][str(prec)] = {"leak_7var": leak}
    p2_res["step1_dist_256_512"] = proj_dist_states(
        os.path.join(OUT_BASE, "122_7var_step1_p256", "states", "state_tau_000001.tri2"),
        os.path.join(OUT_BASE, "122_7var_step1_p512", "states", "state_tau_000001.tri2"),
    )
    print(f"[A6-P2] 122D 7-var 1-step leak: 256={p2_res['step1']['256']['leak_7var']:.3e}, 512={p2_res['step1']['512']['leak_7var']:.3e}, d={p2_res['step1_dist_256_512']}", flush=True)

    # ==========================================================
    # Part 3: Full 114^3 (h=0) pure-gauge collapse boundary scan
    # ==========================================================
    v4_h0 = [-0.17, 0.31, -0.23, 0.0]
    T_114_h0 = sum(v4_h0[i] * basis4[i] for i in range(3))
    T_114_h0 /= np.linalg.norm(T_114_h0)
    p_114_h0 = os.path.join(OUT_BASE, "init_114_h0.tri2")
    nz_114h0 = write_np_tensor_dec(p_114_h0, T_114_h0)

    p3_res = []
    for ks in ("0.20", "0.35", "0.50", "0.58", "0.62", "0.64"):
        rec = {"kappa": ks, "steps": 300, "runs": {}}
        for prec in (256, 512):
            od = os.path.join(OUT_BASE, f"114_h0_k{ks}_300st_p{prec}")
            rc, _, err = run_engine([
                "--init-file", p_114_h0, "--steps", "300", "--kappa", ks,
                "--antisym", "--sign-align", "--prec", str(prec),
                "--threads", "10", "--save-steps", "300", "--out-dir", od,
            ])
            if rc != 0:
                raise RuntimeError(err)
            T300 = load_normalized_np(os.path.join(od, "states", "state_tau_000300.tri2"))
            rec["runs"][str(prec)] = measure_114_energies(T300)
        rec["dist_256_512"] = proj_dist_states(
            os.path.join(OUT_BASE, f"114_h0_k{ks}_300st_p256", "states", "state_tau_000300.tri2"),
            os.path.join(OUT_BASE, f"114_h0_k{ks}_300st_p512", "states", "state_tau_000300.tri2"),
        )
        p3_res.append(rec)
        print(
            f"[A6-P3] 114D h=0 k={ks} tau=300 | 256: {rec['runs']['256']} | 512: {rec['runs']['512']} | d={rec['dist_256_512']}",
            flush=True,
        )

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "part1_114d_yukawa": p1_res,
        "part2_122d_7var": p2_res,
        "part3_114d_boundary": p3_res,
    }
    with open(os.path.join(OUT_BASE, "summary_A6_rapidJ_114_122.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done A6 in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
