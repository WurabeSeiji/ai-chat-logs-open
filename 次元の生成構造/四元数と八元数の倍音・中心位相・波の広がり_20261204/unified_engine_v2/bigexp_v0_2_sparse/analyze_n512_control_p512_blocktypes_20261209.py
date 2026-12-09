#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の対照走行（512 bit、τ = 300、乱れなし）で、14 ブロックの状態が τ = 150 より先でどうなるかを読む（2026-12-09）。

入力: runs/n512_c3window_uniform_defect_tau300_p512_control_20261209/B1_p512/states/ の τ = 100,110,...,300。
定義は analyze_n512_c3window_resume_blocktypes_20261209.py と同じ（外側・中間の型 A0,B1,B2,B3,Phi、ブロックの型 25 通り、
主成分 = 最大の log2 から 20 以内、重み = 二乗和の割合〔倍精度〕、rest_weight = (A0,B2) と (B2,A0) の 14 ブロック以外の重み）。
読むもの:
  (1) 各 τ: 型の組ごとの主成分を持つブロック数と重み、rest_weight、10 歩ごとの比。
      14 ブロックの中での重みのばらつき（ブロックごとの重みの log2(最大/最小)）。
  (2) 256 bit の走行（作業 (b)(c-2)）の rest_weight（τ = 100〜150）との差。
  (3) rest_weight の減り方: log(rest_weight) への最小二乗で、指数 A·r^τ とべき乗 c·(τ−τ0)^(−α) を τ = 100〜300 の 21 点で比べる
      （τ0 は 0.5 刻みで走査）。あわせて、作業 (d-2) が τ = 100〜150 の 6 点で出したべき乗（τ0 = 84.0、α = 0.977 と
      そのときの c）が、τ = 200, 250, 300 の値をどれだけ言い当てたかを出す。
出力: runs/n512_c3window_uniform_defect_tau300_p512_control_20261209/blocktypes/
"""
from __future__ import annotations

import csv
import json
import math
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_n512_c3window_resume_blocks_20261209 as ab  # noqa: E402

an = ab.an
RUN = HERE / "runs" / "n512_c3window_uniform_defect_tau300_p512_control_20261209"
OUT = RUN / "blocktypes"
OLD = an.RUN / "resume_100_150" / "blocktypes"
TYPES = ("A0", "B1", "B2", "B3", "Phi")
TAUS = list(range(100, 301, 10))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    o8 = sorted(an.runb.anti.O8_DICT.keys())
    nblk = {(a, b): 0 for a in TYPES for b in TYPES}
    for c1 in o8:
        for c2 in o8:
            nblk[(ab.typ(c1), ab.typ(c2))] += 1
    rest, spread14, summary = {}, {}, {}
    with open(OUT / "blocktypes.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\touter_type\tmid_type\tn_blocks\tn_blocks_dom\tweight\tlog2_weight_per_block\n")
        for t in TAUS:
            v = an.read_log2(RUN / "B1_p512" / "states" / f"state_tau_{t:06d}.tri2")
            g = max(v.values())
            w = {k: 0.0 for k in nblk}
            dom = {k: set() for k in nblk}
            wb = {}
            for (i, j, k), lg in v.items():
                de = lg - g
                ok, mk = (i // 64, j // 64, k // 64), ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8)
                key = (ab.typ(ok), ab.typ(mk))
                if de >= -20:
                    dom[key].add((ok, mk))
                if de > -400:
                    x = 2.0 ** (2 * de)
                    w[key] += x
                    if key in (("A0", "B2"), ("B2", "A0")):
                        wb[(ok, mk)] = wb.get((ok, mk), 0.0) + x
            tot = sum(w.values())
            rec = {}
            for key in nblk:
                fr = w[key] / tot
                lw = math.log2(fr / nblk[key]) if fr > 0 else float("-inf")
                rec[f"{key[0]}x{key[1]}"] = {"n_blocks_dom": len(dom[key]), "weight": fr}
                f.write(f"{t}\t{key[0]}\t{key[1]}\t{nblk[key]}\t{len(dom[key])}\t{fr:.6e}\t{lw:.3f}\n")
            rest[t] = 1.0 - rec["A0xB2"]["weight"] - rec["B2xA0"]["weight"]
            spread14[t] = math.log2(max(wb.values()) / min(wb.values()))
            summary[str(t)] = {"dom_blocks_by_type": {k: r["n_blocks_dom"] for k, r in rec.items() if r["n_blocks_dom"] > 0},
                               "weights_top": {k: r["weight"] for k, r in rec.items() if r["weight"] > 1e-4},
                               "n_14_blocks_found": len(wb)}
            print(f"tau={t} rest={rest[t]:.6e} spread14={spread14[t]:.3e} dom={summary[str(t)]['dom_blocks_by_type']}", flush=True)

    old = {int(r["tau"]): float(r["rest_weight"]) for r in csv.DictReader(open(OLD / "rest_weight.tsv", encoding="utf-8"), delimiter="\t")}
    with open(OUT / "rest_weight.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\trest_weight_p512\tper_step_factor_last_10\tspread14_log2\trest_weight_p256\trel_diff_p512_vs_p256\n")
        for n, t in enumerate(TAUS):
            fac = "" if n == 0 else f"{(rest[t] / rest[TAUS[n - 1]]) ** 0.1:.6f}"
            o = old.get(t)
            f.write(f"{t}\t{rest[t]:.6e}\t{fac}\t{spread14[t]:.3e}\t" + (f"{o:.6e}\t{(rest[t] - o) / o:.3e}" if o else "\t") + "\n")

    x = np.array(TAUS, dtype=float)
    y = np.log(np.array([rest[t] for t in TAUS]))
    A = np.vstack([np.ones_like(x), x]).T
    ce, *_ = np.linalg.lstsq(A, y, rcond=None)
    rms_exp = float(np.sqrt(np.mean((A @ ce - y) ** 2)))
    best = None
    for t0 in np.arange(0.0, 99.5, 0.5):
        B = np.vstack([np.ones_like(x), -np.log(x - t0)]).T
        c, *_ = np.linalg.lstsq(B, y, rcond=None)
        rms = float(np.sqrt(np.mean((B @ c - y) ** 2)))
        if best is None or rms < best["rms"]:
            best = {"tau0": float(t0), "alpha": float(c[1]), "log_c": float(c[0]), "rms": rms}
    # (d-2) の 6 点の当てはめの言い当て
    d2 = json.loads((OLD / "decay_law.json").read_text(encoding="utf-8"))
    x6 = np.array([100, 110, 120, 130, 140, 150], dtype=float)
    y6 = np.log(np.array([old[int(t)] for t in x6]))
    t0, al = 84.0, None
    B6 = np.vstack([np.ones_like(x6), -np.log(x6 - t0)]).T
    c6, *_ = np.linalg.lstsq(B6, y6, rcond=None)
    pred = {str(t): {"predicted": float(np.exp(c6[0] - c6[1] * math.log(t - t0))), "actual": rest[t]} for t in (200, 250, 300)}
    for p in pred.values():
        p["actual_over_predicted"] = p["actual"] / p["predicted"]
    out = {"script": pathlib.Path(__file__).name, "rest_weight": {str(t): rest[t] for t in TAUS}, "spread14_log2": {str(t): spread14[t] for t in TAUS},
           "fit_21pts": {"exp": {"per_step_factor": float(math.exp(ce[1])), "rms": rms_exp}, "power": best},
           "d2_6pt_power_fit_refit_here": {"tau0": t0, "alpha": float(c6[1]), "log_c": float(c6[0])}, "d2_prediction_check": pred,
           "d2_decay_law_json": d2, "per_tau": summary}
    (OUT / "summary.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print("fit 21 pts:", out["fit_21pts"], flush=True)
    print("d2 prediction check:", pred, flush=True)


if __name__ == "__main__":
    main()
