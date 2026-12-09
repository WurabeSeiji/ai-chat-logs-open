#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64 の一様種が N = 8 の ε 掃引と一致するかの検算（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (a)」の N = 64 検算。
  - 初期値: O8 ⊗ (O8 + ε·E(0,1,0))。エンジン内蔵の O8xO8（i = 8A + a）に、
    外側 O8 の非ゼロ 64 マス (A1,A2,A3)（値 vA = ±1、エンジン内蔵の O8 の符号をエンジンの τ = 0 の出力から読む。
    参照表 bm_product_algebra_tables_v0.make_mult_table(8) と符号が違うマスは summary.json に記録）ごとに
    マス (8A1+0, 8A2+1, 8A3+0) へ vA·ε を足す（--seed を 64 個）。
  - ε は N = 8 の掃引（run_n8_eps_sweep_winner_20261209.py）と同じ文字列を使う。
  - 256 bit、τ = 150、毎歩保存。エンジンは無改変。

比べるもの（毎歩）:
  (1) 値そのものの比（一致の判定はこれで行う）。
      定義から T64(τ) = Tri^τ(O8) ⊗ T8(τ) で、Tri^τ(O8) は O8 の符号付き定数倍（j=0 の面だけ符号が
      奇数歩で反転）。エンジンは 2 のべきのシフトを別に持つので、
      N = 64 の成分 (8A1+a1, 8A2+a2, 8A3+a3) と N = 8 の成分 (a1,a2,a3) の比の絶対値は
      その歩の全成分で同じ定数になるはず。
      ratio_spread_log2 = log2( max|比| / min|比| ) を記録する（完全一致なら 0）。
      比べるのは N = 8 側で de >= COMPARE_FLOOR（= -100）の成分だけ（理由は COMPARE_FLOOR の注記）。
      符号は s = sign(v64)·sign(v8)·sign(O8[A1][A2][A3]) が A2 = 0 の組と A2 ≠ 0 の組のそれぞれで
      一定かを sign_consistent に記録する。
      台（非ゼロ成分の位置）が N = 8 の台 × O8 の台に一致するかを support_match に記録する。
  (2) 参考: nz, dom_C, dom_C3, max_de_C, max_de_C3（2 進指数だけの粗い読み。外側の 6^τ の 3 の因子で
      指数が 1 ずれるので、N = 8 との一致の判定には使わない）。
  pureC は内側の添字（i mod 8）がすべて {0,1} の成分。主成分は de >= -20。
  あわせて、主成分が乗る外側のマス (A1,A2,A3) の個数（outer_dom_cells、一様なら 64）を記録する。

出力: runs/n64_eps_check_vs_n8_20261209/
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import platform
import subprocess
import sys
import time

sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
REF_DIR = HERE.parents[2] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(REF_DIR))
sys.path.insert(0, str(HERE))

from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
import run_n8_eps_sweep_winner_20261209 as n8  # noqa: E402

import mpmath  # noqa: E402

sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402

RATIO_PREC = 600


def read_values(path: pathlib.Path) -> dict:
    """{(i,j,k): (mantissa mpf, binary exponent)}"""
    d = {}
    with open(path, "r", encoding="utf-8") as f:
        in_body = False
        for line in f:
            if not in_body:
                if line.startswith("FORMAT"):
                    in_body = True
                continue
            parts = line.split()
            if len(parts) < 5:
                continue
            d[(int(parts[0]), int(parts[1]), int(parts[2]))] = (tbio.hex_mant_to_mpf(parts[3]), int(parts[4]))
    return d


def compare_values(p64: pathlib.Path, p8: pathlib.Path) -> dict:
    with mpmath.workprec(RATIO_PREC):
        v8 = read_values(p8)
        v64 = read_values(p64)
        expected = set()
        for (a1, a2, a3) in v8:
            for A1 in range(8):
                for A2 in range(8):
                    for A3 in range(8):
                        if int(O8[A1][A2][A3]) != 0:
                            expected.add((8 * A1 + a1, 8 * A2 + a2, 8 * A3 + a3))
        support_match = expected == set(v64)
        lo = hi = None
        signs = {True: set(), False: set()}
        emax8 = max(e for (_m, e) in v8.values())
        n_compared = n_excluded = 0
        for (i, j, k), (m64, e64) in v64.items():
            key8 = (i % 8, j % 8, k % 8)
            if key8 not in v8:
                continue
            m8, e8 = v8[key8]
            if e8 - emax8 < COMPARE_FLOOR:
                n_excluded += 1
                continue
            n_compared += 1
            vA = int(O8[i // 8][j // 8][k // 8])
            r = mpmath.log(abs(m64 / m8), 2) + (e64 - e8)
            lo = r if lo is None or r < lo else lo
            hi = r if hi is None or r > hi else hi
            sg = (1 if m64 > 0 else -1) * (1 if m8 > 0 else -1) * (1 if vA > 0 else -1)
            signs[(j // 8) == 0].add(sg)
        spread = hi - lo
        return {
            "support_match": support_match,
            "ratio_spread_log2": float(spread),
            "ratio_log2": float(lo),
            "sign_consistent": len(signs[True]) <= 1 and len(signs[False]) <= 1,
            "n_compared": n_compared,
            "n_excluded_below_floor": n_excluded,
        }

ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n64_eps_check_vs_n8_20261209"
N8_OUT = n8.OUT

O8_REF = make_mult_table(8)


def engine_o8() -> list:
    """エンジン内蔵の O8 の符号表を、エンジン自身の τ = 0 の出力から読む（参照表と符号の取り方が違うため）。"""
    od = OUT / "engine_o8_tau0"
    sp = od / "states" / "state_tau_000000.tri2"
    if not sp.exists():
        od.mkdir(parents=True, exist_ok=True)
        subprocess.run([str(ENGINE), "--init", "O8", "--steps", "0", "--save-steps", "0", "--threads", "1",
                        "--out-dir", str(od)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    t = [[[0] * 8 for _ in range(8)] for _ in range(8)]
    for (i, j, k), (m, e) in read_values_raw(sp).items():
        t[i][j][k] = 1 if m > 0 else -1
    return t


def read_values_raw(path: pathlib.Path) -> dict:
    d = {}
    with open(path, "r", encoding="utf-8") as f:
        in_body = False
        for line in f:
            if not in_body:
                if line.startswith("FORMAT"):
                    in_body = True
                continue
            parts = line.split()
            if len(parts) < 5:
                continue
            d[(int(parts[0]), int(parts[1]), int(parts[2]))] = (-1 if parts[3].startswith("-") else 1, int(parts[4]))
    return d


OUT.mkdir(parents=True, exist_ok=True)
O8 = engine_o8()
O8_DIFF_FROM_REF = sorted(
    (a, b, c) for a in range(8) for b in range(8) for c in range(8) if int(O8_REF[a][b][c]) != O8[a][b][c]
)
# 比のばらつきの許容（log2）。256 bit の丸めが積もる分を見込んだ値。実測値は max_ratio_spread_log2 に記録する。
SPREAD_TOL = 2.0 ** -100
# 比を比べる成分の下限（N = 8 側の de = e - emax）。これより小さい成分は比べない。
# 理由: 厳密にはゼロになるマス（打ち消し）に、エンジンは丸めの残り（最大成分の 2^-200 以下）を持ち、
# その値は N = 8 と N = 64 で揃わない。比べなかった個数は n_excluded_below_floor に記録する。
COMPARE_FLOOR = -100


def read_snapshot64(path: pathlib.Path) -> dict:
    rows = []
    emax = None
    with open(path, "r", encoding="utf-8") as f:
        in_body = False
        for line in f:
            if not in_body:
                if line.startswith("FORMAT"):
                    in_body = True
                continue
            parts = line.split()
            if len(parts) < 5:
                continue
            i, j, k, e = int(parts[0]), int(parts[1]), int(parts[2]), int(parts[4])
            rows.append((i, j, k, e))
            if emax is None or e > emax:
                emax = e
    dom_C = dom_C3 = 0
    max_de_C = max_de_C3 = None
    outer = set()
    for i, j, k, e in rows:
        de = e - emax
        pureC = i % 8 < 2 and j % 8 < 2 and k % 8 < 2
        if pureC:
            if max_de_C is None or de > max_de_C:
                max_de_C = de
        else:
            if max_de_C3 is None or de > max_de_C3:
                max_de_C3 = de
        if de >= n8.DOM_THRESHOLD:
            if pureC:
                dom_C += 1
            else:
                dom_C3 += 1
            outer.add((i // 8, j // 8, k // 8))
    return {"nz": len(rows), "dom_C": dom_C, "dom_C3": dom_C3,
            "max_de_C": max_de_C, "max_de_C3": max_de_C3, "outer_dom_cells": len(outer)}


def run_one(tenths: int, prec: int, steps: int) -> dict:
    eps = n8.eps_string(tenths)
    label = f"log10eps_m{tenths:02d}_p{prec}"
    od = OUT / "per_run" / label
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init", "O8xO8"]
    for A1 in range(8):
        for A2 in range(8):
            for A3 in range(8):
                vA = int(O8[A1][A2][A3])
                if vA != 0:
                    val = eps if vA > 0 else "-" + eps
                    cmd += ["--seed", f"{8 * A1},{8 * A2 + 1},{8 * A3},{val}"]
    cmd += ["--prec", str(prec), "--steps", str(steps), "--threads", "8",
            "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(od / "stdout.txt", "w") as so, open(od / "stderr.txt", "w") as se:
        rc = subprocess.run(cmd, stdout=so, stderr=se).returncode
    wall = time.time() - t0

    ref = list(csv.DictReader(open(N8_OUT / "per_run" / label / "per_step.tsv", encoding="utf-8"), delimiter="\t"))
    mismatches = []
    max_spread = 0.0
    spread_at = {}
    outer_min = None
    last = None
    with open(od / "per_step.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\tnz\tdom_C\tdom_C3\tmax_de_C\tmax_de_C3\touter_dom_cells\tsupport_match\tsign_consistent\tratio_log2\tratio_spread_log2\tn_compared\tn_excluded_below_floor\tmatches_n8\n")
        for tau in range(steps + 1):
            sp = od / "states" / f"state_tau_{tau:06d}.tri2"
            if not sp.exists():
                mismatches.append({"tau": tau, "reason": "snapshot missing"})
                break
            m = read_snapshot64(sp)
            c = compare_values(sp, N8_OUT / "per_run" / label / "states" / f"state_tau_{tau:06d}.tri2")
            m.update(c)
            ok = c["support_match"] and c["sign_consistent"] and c["ratio_spread_log2"] < SPREAD_TOL
            if tau in (2, 10, 25, 50, 75, 100, 125, 150):
                spread_at[str(tau)] = c["ratio_spread_log2"]
            if c["ratio_spread_log2"] > max_spread:
                max_spread = c["ratio_spread_log2"]
            if not ok:
                mismatches.append({"tau": tau, "n64": m})
            outer_min = m["outer_dom_cells"] if outer_min is None else min(outer_min, m["outer_dom_cells"])
            f.write(f"{tau}\t{m['nz']}\t{m['dom_C']}\t{m['dom_C3']}\t{m['max_de_C']}\t{m['max_de_C3']}\t{m['outer_dom_cells']}\t{int(m['support_match'])}\t{int(m['sign_consistent'])}\t{m['ratio_log2']:.6f}\t{m['ratio_spread_log2']:.3e}\t{m['n_compared']}\t{m['n_excluded_below_floor']}\t{int(ok)}\n")
            last = m
    if last["dom_C3"] == 0 and last["dom_C"] > 0:
        winner = "C"
    elif last["dom_C3"] > 0:
        winner = "C3"
    else:
        winner = "other"
    n8sum = json.loads((N8_OUT / "summary.json").read_text(encoding="utf-8"))["runs"][label]
    return {
        "label": label, "log10_eps": -tenths / 10, "eps_str": eps, "prec_bits": prec, "rc": rc,
        "wall_sec": round(wall, 2), "winner_n64": winner, "winner_n8": n8sum["winner"],
        "all_steps_match_n8": len(mismatches) == 0, "n_mismatch_steps": len(mismatches),
        "first_mismatches": mismatches[:3], "outer_dom_cells_min": outer_min,
        "max_ratio_spread_log2": max_spread, "spread_tol_log2": SPREAD_TOL,
        "first_mismatch_tau": mismatches[0]["tau"] if mismatches else None,
        "spread_at_tau": spread_at,
        "final_nz": last["nz"], "final_dom_C": last["dom_C"], "final_dom_C3": last["dom_C3"],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tenths", nargs="*", type=int, default=[20, 29, 40, 24, 30, 50])
    ap.add_argument("--prec", type=int, default=256)
    ap.add_argument("--steps", type=int, default=150)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {
        "python": platform.python_version(), "platform": platform.platform(),
        "engine": ENGINE.name, "engine_sha256": n8.sha256(ENGINE),
        "script": pathlib.Path(__file__).name, "script_sha256": n8.sha256(pathlib.Path(__file__)),
        "engine_o8_cells_differing_from_ref_table": [list(x) for x in O8_DIFF_FROM_REF],
        "runs": {},
    }
    with open(OUT / "summary.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("log10_eps\teps_str\tprec_bits\twinner_n64\twinner_n8\tall_steps_match_n8\tn_mismatch_steps\tfirst_mismatch_tau\tspread_tau25\tspread_tau50\tspread_tau100\tspread_tau150\tmax_ratio_spread_log2\touter_dom_cells_min\tfinal_nz\tfinal_dom_C\tfinal_dom_C3\n")
        for t in args.tenths:
            r = run_one(t, args.prec, args.steps)
            summary["runs"][r["label"]] = r
            f.write(f"{r['log10_eps']:.1f}\t{r['eps_str']}\t{r['prec_bits']}\t{r['winner_n64']}\t{r['winner_n8']}\t{r['all_steps_match_n8']}\t{r['n_mismatch_steps']}\t{r['first_mismatch_tau']}\t{r['spread_at_tau']['25']:.3e}\t{r['spread_at_tau']['50']:.3e}\t{r['spread_at_tau']['100']:.3e}\t{r['spread_at_tau']['150']:.3e}\t{r['max_ratio_spread_log2']:.3e}\t{r['outer_dom_cells_min']}\t{r['final_nz']}\t{r['final_dom_C']}\t{r['final_dom_C3']}\n")
            f.flush()
            print(f"log10eps={r['log10_eps']:+.1f} n64={r['winner_n64']} n8={r['winner_n8']} match_all_steps={r['all_steps_match_n8']} "
                  f"mismatch={r['n_mismatch_steps']} first_mismatch_tau={r['first_mismatch_tau']} spread(25,50,100,150)={[r['spread_at_tau'][k] for k in ('25','50','100','150')]} max_spread_log2={r['max_ratio_spread_log2']:.3e} outer_min={r['outer_dom_cells_min']} nz={r['final_nz']}", flush=True)
            (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
