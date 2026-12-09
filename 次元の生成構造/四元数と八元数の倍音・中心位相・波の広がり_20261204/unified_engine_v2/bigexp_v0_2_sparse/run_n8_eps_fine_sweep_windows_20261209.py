#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8、O8 + ε·E(0,1,0) の細かい ε 掃引と ℂ³ の窓の一覧（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (a-2)」による。
  - log10 ε = -2.50 から -1.50 まで 0.01 刻み（101 点）、256 bit、τ = 100、毎歩保存。
  - 初期値・ε の与え方（有効数字 20 桁の有限小数）・主成分と勝者・tau_lead・tau_settle の定義は
    run_n8_eps_sweep_winner_20261209.py と同じ（その関数をそのまま使う）。
  - エンジンは無改変。乱数・割り算・規格化なし。

窓の定義:
  格子点を log10 ε の大きい方から順に並べ、勝者が C3 の点が連続する区間を 1 つの窓とする。
  start / end = 窓の両端の格子点、n_points = 点数、
  width = |start - end|（格子点の間の長さ。1 点だけの窓は 0）、
  center = (start + end) / 2、gap_to_prev_center = 1 つ前（ε が大きい側）の窓の中心との差。
  刻みは 0.01 なので、窓の端は ±0.01 の範囲でしか決まらない。
  掃引範囲の端（-1.50, -2.50）に接する窓は touches_range_edge = 1 と記す（端が切れている可能性）。

出力: runs/n8_eps_fine_sweep_windows_20261209/
  summary.tsv, windows.tsv, summary.json, per_run/<label>/per_step.tsv
"""
from __future__ import annotations

import argparse
import json
import pathlib
import platform
import subprocess
import sys
import time
from decimal import Decimal, getcontext

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n8_eps_sweep_winner_20261209 as n8  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n8_eps_fine_sweep_windows_20261209"


def eps_string_h(hundredths: int) -> str:
    """log10 ε = -hundredths/100 の ε を有効数字 n8.SIG_DIGITS 桁の有限小数の文字列で返す。"""
    if hundredths % 100 == 0:
        return "0." + "0" * (hundredths // 100 - 1) + "1"
    getcontext().prec = n8.SIG_DIGITS + 10
    v = Decimal(10) ** (Decimal(-hundredths) / Decimal(100))
    q = v.quantize(Decimal(10) ** (v.adjusted() - n8.SIG_DIGITS + 1))
    return format(q, "f")


def run_one(h: int, prec: int, steps: int) -> dict:
    eps = eps_string_h(h)
    label = f"log10eps_m{h:03d}_p{prec}"
    od = OUT / "per_run" / label
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init", "O8", "--seed", f"0,1,0,{eps}", "--prec", str(prec),
           "--steps", str(steps), "--threads", "1", "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(od / "stdout.txt", "w") as so, open(od / "stderr.txt", "w") as se:
        rc = subprocess.run(cmd, stdout=so, stderr=se).returncode
    wall = time.time() - t0
    series = []
    for tau in range(steps + 1):
        sp = od / "states" / f"state_tau_{tau:06d}.tri2"
        if not sp.exists():
            break
        m = n8.read_snapshot(sp)
        m["tau"] = tau
        series.append(m)
    with open(od / "per_step.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\tnz\tdom_C\tdom_C3\tmax_de_C\tmax_de_C3\n")
        for m in series:
            f.write(f"{m['tau']}\t{m['nz']}\t{m['dom_C']}\t{m['dom_C3']}\t{m['max_de_C']}\t{m['max_de_C3']}\n")
    last = series[-1]
    keyL = (last["dom_C"], last["dom_C3"])
    tau_settle = last["tau"]
    for m in reversed(series):
        if (m["dom_C"], m["dom_C3"]) == keyL:
            tau_settle = m["tau"]
        else:
            break

    def lead(m):
        d = m["max_de_C"] - m["max_de_C3"]
        return (d > 0) - (d < 0)

    tau_lead = None
    if lead(last) != 0:
        tau_lead = last["tau"]
        for m in reversed(series):
            if lead(m) == lead(last):
                tau_lead = m["tau"]
            else:
                break
    if last["dom_C3"] == 0 and last["dom_C"] > 0:
        winner = "C"
    elif last["dom_C3"] > 0:
        winner = "C3"
    else:
        winner = "other"
    return {"label": label, "hundredths": h, "log10_eps": -h / 100, "eps_str": eps, "prec_bits": prec, "rc": rc,
            "wall_sec": round(wall, 2), "tau_last": last["tau"], "winner": winner, "tau_lead": tau_lead,
            "tau_settle": tau_settle, "final_dom_C": last["dom_C"], "final_dom_C3": last["dom_C3"],
            "final_nz": last["nz"]}


def windows(rows: list, h_lo: int, h_hi: int) -> list:
    rows = sorted(rows, key=lambda r: r["hundredths"])
    out = []
    cur = []
    for r in rows + [None]:
        if r is not None and r["winner"] == "C3":
            cur.append(r["hundredths"])
            continue
        if cur:
            s, e = cur[0], cur[-1]
            out.append({"start": -s / 100, "end": -e / 100, "n_points": len(cur), "width": round((e - s) / 100, 2),
                        "center": round(-(s + e) / 200, 3), "touches_range_edge": int(s == h_lo or e == h_hi)})
            cur = []
    for a, b in zip(out, out[1:]):
        b["gap_to_prev_center"] = round(a["center"] - b["center"], 3)
    if out:
        out[0]["gap_to_prev_center"] = None
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lo", type=int, default=150, help="log10 ε = -lo/100 から")
    ap.add_argument("--hi", type=int, default=250, help="log10 ε = -hi/100 まで")
    ap.add_argument("--prec", type=int, default=256)
    ap.add_argument("--steps", type=int, default=100)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine": ENGINE.name,
               "engine_sha256": n8.sha256(ENGINE), "script": pathlib.Path(__file__).name,
               "script_sha256": n8.sha256(pathlib.Path(__file__)), "sig_digits": n8.SIG_DIGITS,
               "dom_threshold": n8.DOM_THRESHOLD, "prec_bits": args.prec, "steps": args.steps, "runs": {}}
    rows = []
    for h in range(args.lo, args.hi + 1):
        r = run_one(h, args.prec, args.steps)
        rows.append(r)
        summary["runs"][r["label"]] = r
        print(f"log10eps={r['log10_eps']:+.2f} winner={r['winner']:3s} tau_lead={r['tau_lead']} tau_settle={r['tau_settle']} "
              f"dom=({r['final_dom_C']},{r['final_dom_C3']}) nz={r['final_nz']}", flush=True)
    win = windows(rows, args.lo, args.hi)
    summary["windows_C3"] = win
    summary["n_C3"] = sum(r["winner"] == "C3" for r in rows)
    summary["n_C"] = sum(r["winner"] == "C" for r in rows)
    summary["n_other"] = sum(r["winner"] == "other" for r in rows)
    summary["max_tau_settle"] = max(r["tau_settle"] for r in rows)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    with open(OUT / "summary.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("log10_eps\teps_str\tprec_bits\twinner\ttau_lead\ttau_settle\tfinal_dom_C\tfinal_dom_C3\tfinal_nz\ttau_last\n")
        for r in rows:
            f.write(f"{r['log10_eps']:.2f}\t{r['eps_str']}\t{r['prec_bits']}\t{r['winner']}\t{r['tau_lead']}\t{r['tau_settle']}\t"
                    f"{r['final_dom_C']}\t{r['final_dom_C3']}\t{r['final_nz']}\t{r['tau_last']}\n")
    with open(OUT / "windows.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("window\tstart_log10_eps\tend_log10_eps\tn_points\twidth\tcenter\tgap_to_prev_center\ttouches_range_edge\n")
        for n, w in enumerate(win, 1):
            f.write(f"{n}\t{w['start']:.2f}\t{w['end']:.2f}\t{w['n_points']}\t{w['width']:.2f}\t{w['center']:.3f}\t"
                    f"{w['gap_to_prev_center']}\t{w['touches_range_edge']}\n")
    print(f"C3={summary['n_C3']} C={summary['n_C']} other={summary['n_other']} max_tau_settle={summary['max_tau_settle']}")
    for n, w in enumerate(win, 1):
        print(n, w)


if __name__ == "__main__":
    main()
