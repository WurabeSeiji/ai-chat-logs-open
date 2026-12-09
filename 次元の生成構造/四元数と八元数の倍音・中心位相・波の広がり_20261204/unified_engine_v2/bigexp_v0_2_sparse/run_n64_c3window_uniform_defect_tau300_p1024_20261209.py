#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64（K = 2）の対照実験: C3 の窓の中央の一様種 ＋ 1 マス欠陥、1024 bit、τ = 300（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (e-2)」（精度は相談のうえ 1024 bit）による。
N = 512 の作業 (b)（run_n512_c3window_uniform_defect_tau100_20261209.py）と同じ初期条件を、階層を 1 段減らして与える。
  - 初期値: エンジン内蔵の O8xO8（i = 8A + a）
            ＋ 一様種: 外側 O8 の非ゼロ 64 マス (A1,A2,A3)（値 vA = ±1）ごとに、マス (8A1+0, 8A2+1, 8A3+0) へ vA·ε_unif
            ＋ 1 マス欠陥: マス (0,1,0) へ ε_def = 1/10000。
    マス (0,1,0) は一様種（vA = +1）と欠陥が重なるので、--seed には和 ε_unif + ε_def を 1 個の 10 進数で与える。
  - ε_unif = 10^(-2.025) を有効 20 桁で切った有限小数（作業 (b) と同じ文字列。厳密な有理数）。
  - 1024 bit、τ = 300、毎歩保存して読み、10 歩ごとの状態だけ残す。エンジンは無改変。

参照: 作業 (e-1) の N = 8、欠陥なし、1024 bit の軌道（runs/k2_weak_mode_long_orbit_20261209/n8_orbit_p1024）。
  欠陥が無ければ N = 64 の各ブロックはこの N = 8 の状態の定数倍になる。
  内側のマスの区分（参照の τ = 100 で決める）:
    dom48   = 主成分（最大の 2 進指数から 20 以内）の 48 マス
    pureC8  = 添字がすべて {0,1} の 8 マス
    other72 = 参照で非ゼロの残り 72 マス
    zero384 = 参照の τ = 100 に現れない 384 マス

毎歩の記録（per_step.tsv）:
  nz, dom_nz, dom_C, dom_C3（主成分 = その歩の最大の log2|T| から 20 以内。pureC = 内側の添字がすべて {0,1}）
  max_de_C, max_de_C3（de = log2|T| − その歩の最大の log2|T|）
  outer_dom_cells（主成分が乗る外側のマスの個数。一様なら 64）
  outer_pr（外側のマスごとの二乗和の参加率。全成分。一様なら 64）
  w_A0, w_B1, w_B2, w_B3, w_Phi（外側のマスの型ごとの二乗和の割合。A0=(0,0,0)、B1=(0,m,m)、B2=(m,0,m)、B3=(m,m,0)、Phi=残り）
  dom48_spread_max, dom48_spread_median（dom48 の各マスについて 64 ブロックでの log2(最大/最小)。48 マスでの最大と中央値）
  dom48_n_blocks_min（dom48 のマスが存在するブロック数の最小。64 なら全ブロックにある）
  dom48_block0_vs_median_maxabs（欠陥ブロック (0,0,0) と 64 ブロックの中央値の log2 の差。48 マスでの絶対値の最大）
  pureC8_de_max, other72_de_max, zero384_de_max（N = 64 の全ブロックでの最大）
  ref_pureC8_de_max, ref_other72_de_max（参照 N = 8 の同じ τ）
|T| の log2 は 16 進の仮数の先頭 13 桁と 2 進指数から倍精度で計算する（相対 1e-15 程度の粗さ）。
出力: runs/n64_c3window_uniform_defect_tau300_p1024_20261209/

2026-12-09 追加（作業 (f-1)）: 引数 --defect-cell a1,a2,a3 と --out-name を付けると、欠陥を置く内側のマスを変えられる
（欠陥は外側ブロック (0,0,0) の内側のマス (a1,a2,a3)、大きさは同じ 1/10000）。引数なしの動作は元のまま。
"""
from __future__ import annotations

import argparse
import json
import pathlib
import platform
import subprocess
import sys
import time
from decimal import Decimal

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_n512_c3window_nonuniformity_20261209 as nu  # noqa: E402

runb = nu.runb
anti = runb.anti
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n64_c3window_uniform_defect_tau300_p1024_20261209"
REF = HERE / "runs" / "k2_weak_mode_long_orbit_20261209" / "n8_orbit_p1024" / "states"
STEPS = 300
PREC = 1024
THREADS = 10
KEEP_EVERY = 10
DOM = -20
TYPES = ["A0", "B1", "B2", "B3", "Phi"]


def typ(c) -> str:
    z = tuple(x == 0 for x in c)
    if z == (True, True, True):
        return "A0"
    if z == (True, False, False):
        return "B1"
    if z == (False, True, False):
        return "B2"
    if z == (False, False, True):
        return "B3"
    return "Phi"


def main() -> None:
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--defect-cell", default="0,1,0")
    ap.add_argument("--out-name", default=None)
    args = ap.parse_args()
    dcell = tuple(int(x) for x in args.defect_cell.split(","))
    if args.out_name:
        OUT = HERE / "runs" / args.out_name
    elif dcell != (0, 1, 0):
        raise SystemExit("--defect-cell を変えるときは --out-name を付ける")
    OUT.mkdir(parents=True, exist_ok=True)
    eps = runb.eps_unif_string()
    eps_plus_def = format(Decimal(eps) + Decimal(1) / Decimal(10000), "f")
    od = OUT / "run_p1024"
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init", "O8xO8"]
    for (A1, A2, A3), vA in sorted(anti.O8_DICT.items()):
        if (A1, A2, A3) == (0, 0, 0) and dcell == (0, 1, 0):
            assert int(vA) == 1
            val = eps_plus_def
        else:
            val = eps if int(vA) > 0 else "-" + eps
        cmd += ["--seed", f"{8 * A1},{8 * A2 + 1},{8 * A3},{val}"]
    if dcell != (0, 1, 0):
        cmd += ["--seed", f"{dcell[0]},{dcell[1]},{dcell[2]},0.0001"]
    cmd += ["--prec", str(PREC), "--steps", str(STEPS), "--threads", str(THREADS), "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")

    r100 = nu.read_log2(REF / "state_tau_000100.tri2")
    m100 = max(r100.values())
    dom48 = sorted(k for k, v in r100.items() if v - m100 >= DOM)
    pureC = sorted(k for k in r100 if max(k) < 2)
    other = sorted(k for k in r100 if k not in dom48 and k not in pureC)
    cls = {k: "dom48" for k in dom48}
    cls.update({k: "pureC8" for k in pureC})
    cls.update({k: "other72" for k in other})
    assert (len(dom48), len(pureC), len(other)) == (48, 8, 72)
    o8 = sorted(anti.O8_DICT.keys())
    oidx = {k: n for n, k in enumerate(o8)}
    otype = [typ(k) for k in o8]
    b0 = oidx[(0, 0, 0)]

    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine": ENGINE.name,
               "engine_sha256": anti.sha256(ENGINE), "script": pathlib.Path(__file__).name,
               "script_sha256": anti.sha256(pathlib.Path(__file__)), "eps_unif_str": eps, "eps_def": "1/10000",
               "seed_value_at_0_1_0": eps_plus_def if dcell == (0, 1, 0) else eps, "defect_cell": list(dcell), "prec_bits": PREC, "steps_target": STEPS, "threads": THREADS,
               "keep_every": KEEP_EVERY, "dom_threshold": DOM, "reference_n8_orbit": str(REF.relative_to(HERE))}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")

    cols = ["tau", "nz", "dom_nz", "dom_C", "dom_C3", "max_de_C", "max_de_C3", "outer_dom_cells", "outer_pr",
            "w_A0", "w_B1", "w_B2", "w_B3", "w_Phi", "dom48_spread_max", "dom48_spread_median", "dom48_n_blocks_min",
            "dom48_block0_vs_median_maxabs", "pureC8_de_max", "other72_de_max", "zero384_de_max",
            "ref_pureC8_de_max", "ref_other72_de_max"]
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("\t".join(cols) + "\n")
    rows = {}

    def fm(x):
        if x is None:
            return "NA"
        return f"{x:.6g}" if isinstance(x, float) else str(x)

    def process(tau: int) -> dict:
        sp = od / "states" / f"state_tau_{tau:06d}.tri2"
        v = nu.read_log2(sp)
        gmax = max(v.values())
        ref = nu.read_log2(REF / f"state_tau_{tau:06d}.tri2")
        rmax = max(ref.values())
        arr = {k: np.full(64, np.nan) for k in dom48}
        w_out = np.zeros(64)
        dom_C = dom_C3 = 0
        mx = {"C": None, "C3": None, "pureC8": None, "other72": None, "zero384": None}
        outer = set()
        for (i, j, k), lg in v.items():
            ok = (i // 8, j // 8, k // 8)
            ik = (i % 8, j % 8, k % 8)
            de = lg - gmax
            pc = max(ik) < 2
            key = "C" if pc else "C3"
            if mx[key] is None or de > mx[key]:
                mx[key] = de
            c = cls.get(ik, "zero384")
            if c == "dom48":
                arr[ik][oidx[ok]] = lg
            elif mx[c] is None or de > mx[c]:
                mx[c] = de
            if de >= DOM:
                outer.add(ok)
                if pc:
                    dom_C += 1
                else:
                    dom_C3 += 1
            if de > -400:
                w_out[oidx[ok]] += 2.0 ** (2 * de)
        w = w_out / w_out.sum()
        spreads, b0d, nblk = [], [], []
        for ik in dom48:
            a = arr[ik]
            n = int(np.count_nonzero(~np.isnan(a)))
            nblk.append(n)
            if n:
                spreads.append(float(np.nanmax(a) - np.nanmin(a)))
                if not np.isnan(a[b0]):
                    b0d.append(abs(float(a[b0] - np.nanmedian(a))))

        def refmax(name):
            xs = [x - rmax for k, x in ref.items() if cls.get(k) == name]
            return max(xs) if xs else None

        m = {"tau": tau, "nz": len(v), "dom_nz": dom_C + dom_C3, "dom_C": dom_C, "dom_C3": dom_C3,
             "max_de_C": mx["C"], "max_de_C3": mx["C3"], "outer_dom_cells": len(outer),
             "outer_pr": float(1.0 / (w ** 2).sum()),
             "dom48_spread_max": max(spreads) if spreads else None,
             "dom48_spread_median": float(np.median(spreads)) if spreads else None,
             "dom48_n_blocks_min": min(nblk),
             "dom48_block0_vs_median_maxabs": max(b0d) if b0d else None,
             "pureC8_de_max": mx["pureC8"], "other72_de_max": mx["other72"], "zero384_de_max": mx["zero384"],
             "ref_pureC8_de_max": refmax("pureC8"), "ref_other72_de_max": refmax("other72")}
        for t in TYPES:
            m["w_" + t] = float(sum(w[n] for n in range(64) if otype[n] == t))
        ps.write("\t".join(fm(m[c]) for c in cols) + "\n")
        ps.flush()
        if tau % 10 == 0:
            print(f"[tau={tau:3d}] nz={m['nz']} dom=(C {dom_C}, C3 {dom_C3}) outer={len(outer)} pr={m['outer_pr']:.4f} "
                  f"spread48={fm(m['dom48_spread_max'])} other72={fm(m['other72_de_max'])} zero384={fm(m['zero384_de_max'])}", flush=True)
        if tau % KEEP_EVERY != 0:
            sp.unlink()
        else:
            rows[str(tau)] = m
        return m

    t0 = time.time()
    so = open(od / "stdout.txt", "w", encoding="utf-8")
    se = open(od / "stderr.txt", "w", encoding="utf-8")
    proc = subprocess.Popen(cmd, stdout=so, stderr=se)
    traj = od / "trajectory.tsv"
    done = -1
    while True:
        running = proc.poll() is None
        cur = anti.latest_logged_tau(traj)
        upto = (cur - 1) if running else STEPS
        while done + 1 <= upto:
            if not (od / "states" / f"state_tau_{done + 1:06d}.tri2").exists():
                break
            process(done + 1)
            done += 1
        if not running:
            break
        time.sleep(1)
    so.close()
    se.close()
    ps.close()
    status = f"completed_tau{STEPS}" if (proc.returncode == 0 and done == STEPS) else f"ended_rc{proc.returncode}_last_tau{done}"
    summary.update({"status": status, "last_tau_analyzed": done, "wall_sec": round(time.time() - t0, 1), "checkpoints": rows})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={status} last_tau={done} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
