#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8、O8 + ε·E(0,1,0) の ε 掃引と勝者（ℂ / ℂ³）の記録（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (a)」による。
  - 初期値: エンジン内蔵の O8 に、マス (0,1,0) へ ε を足す（--init O8 --seed 0,1,0,ε）。
  - ε の並び: log10 ε = -1.0, -1.1, ..., -5.0（0.1 刻み、41 点）。
  - 精度 256 bit（--prec で変更可）、τ = 150 まで、毎歩スナップショットを保存。

ε の与え方（申告）:
  10^(-x) は x が整数でないとき無理数なので、有効数字 SIG_DIGITS 桁に丸めた
  有限小数（＝厳密な有理数）を初期値として与える。実際に与えた文字列を eps_str として記録する。
  乱数は使わない。

エンジン（tri_bigexp_sparse_engine）は無改変。割り算・規格化は足していない。

各歩の読み方（Antigravity の run_n512_nonproduct_tau100_20261209.py と同じ基準）:
  - emax = その歩の全成分の 2 進指数の最大。de = e - emax。
  - 主成分 = de >= -20 の成分。
  - pureC = 3 つの添字がすべて {0,1} の成分。dom_C = 主成分のうち pureC の個数、
    dom_C3 = 主成分のうち pureC でない個数。
  - 勝者（τ = 最終歩）: dom_C3 == 0 かつ dom_C > 0 なら "C"、dom_C3 > 0 なら "C3"、
    それ以外は "other"。

遷移歩数の定義（2 つとも記録する）:
  - tau_first : (dom_C, dom_C3) が τ = 0 の値から初めて変わった歩。
  - tau_settle: (dom_C, dom_C3) が最終歩の値に一致し、以後最終歩まで変わらない最初の歩。
  - tau_lead  : 差 max_de_C - max_de_C3（pureC の最大成分と非 pureC の最大成分の 2 進指数の差）が
                最終歩と同じ符号（ゼロでない）になり、以後最終歩まで符号が変わらない最初の歩。
                主成分のしきい値 -20 に依らない目安。2 進指数だけで比べるので 2 倍以内の差は見えない。

出力: runs/n8_eps_sweep_winner_20261209/
  summary.tsv, summary.json, per_run/<label>/per_step.tsv, per_run/<label>/（エンジン出力）
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import platform
import subprocess
import sys
import time
from decimal import Decimal, getcontext

sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n8_eps_sweep_winner_20261209"

SIG_DIGITS = 20
DOM_THRESHOLD = -20


def sha256(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def eps_string(tenths: int) -> str:
    """log10 ε = -tenths/10 の ε を有効数字 SIG_DIGITS 桁の有限小数の文字列で返す。"""
    if tenths % 10 == 0:
        return "0." + "0" * (tenths // 10 - 1) + "1"
    getcontext().prec = SIG_DIGITS + 10
    v = Decimal(10) ** (Decimal(-tenths) / Decimal(10))
    q = v.quantize(Decimal(10) ** (v.adjusted() - SIG_DIGITS + 1))
    return format(q, "f")


def read_snapshot(path: pathlib.Path) -> dict:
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
    pair_dom = {"01": 0, "23": 0, "45": 0, "67": 0, "mixed": 0}
    for i, j, k, e in rows:
        de = e - emax
        pureC = i < 2 and j < 2 and k < 2
        if pureC:
            if max_de_C is None or de > max_de_C:
                max_de_C = de
        else:
            if max_de_C3 is None or de > max_de_C3:
                max_de_C3 = de
        if de >= DOM_THRESHOLD:
            if pureC:
                dom_C += 1
            else:
                dom_C3 += 1
            ps = {i // 2, j // 2, k // 2}
            if len(ps) == 1:
                pair_dom[["01", "23", "45", "67"][ps.pop()]] += 1
            else:
                pair_dom["mixed"] += 1
    return {
        "nz": len(rows),
        "dom_C": dom_C,
        "dom_C3": dom_C3,
        "max_de_C": max_de_C,
        "max_de_C3": max_de_C3,
        "pair_dom": pair_dom,
    }


def run_one(tenths: int, prec: int, steps: int) -> dict:
    eps = eps_string(tenths)
    label = f"log10eps_m{tenths:02d}_p{prec}"
    od = OUT / "per_run" / label
    od.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(ENGINE),
        "--init", "O8",
        "--seed", f"0,1,0,{eps}",
        "--prec", str(prec),
        "--steps", str(steps),
        "--threads", "1",
        "--save-every", "1",
        "--out-dir", str(od),
    ]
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
        m = read_snapshot(sp)
        m["tau"] = tau
        series.append(m)

    with open(od / "per_step.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\tnz\tdom_C\tdom_C3\tmax_de_C\tmax_de_C3\tdom_pair01\tdom_pair23\tdom_pair45\tdom_pair67\tdom_mixed\n")
        for m in series:
            p = m["pair_dom"]
            f.write(
                f"{m['tau']}\t{m['nz']}\t{m['dom_C']}\t{m['dom_C3']}\t{m['max_de_C']}\t{m['max_de_C3']}\t"
                f"{p['01']}\t{p['23']}\t{p['45']}\t{p['67']}\t{p['mixed']}\n"
            )

    last = series[-1]
    key0 = (series[0]["dom_C"], series[0]["dom_C3"])
    keyL = (last["dom_C"], last["dom_C3"])
    tau_first = next((m["tau"] for m in series if (m["dom_C"], m["dom_C3"]) != key0), None)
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
    return {
        "label": label,
        "log10_eps": -tenths / 10,
        "eps_str": eps,
        "prec_bits": prec,
        "rc": rc,
        "wall_sec": round(wall, 2),
        "tau_last": last["tau"],
        "winner": winner,
        "tau_first": tau_first,
        "tau_first_parity": None if tau_first is None else ("even" if tau_first % 2 == 0 else "odd"),
        "tau_settle": tau_settle,
        "tau_settle_parity": "even" if tau_settle % 2 == 0 else "odd",
        "tau_lead": tau_lead,
        "tau_lead_parity": None if tau_lead is None else ("even" if tau_lead % 2 == 0 else "odd"),
        "dom0": list(key0),
        "final_dom_C": last["dom_C"],
        "final_dom_C3": last["dom_C3"],
        "final_nz": last["nz"],
        "final_pair_dom": last["pair_dom"],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tenths", nargs="*", type=int, default=list(range(10, 51)),
                    help="log10 ε = -tenths/10 の tenths の並び（既定 10..50）")
    ap.add_argument("--prec", type=int, default=256)
    ap.add_argument("--steps", type=int, default=150)
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    sum_json = OUT / "summary.json"
    summary = json.loads(sum_json.read_text(encoding="utf-8")) if sum_json.exists() else {"runs": {}}
    summary.update({
        "python": platform.python_version(),
        "platform": platform.platform(),
        "engine": ENGINE.name,
        "engine_sha256": sha256(ENGINE),
        "script": pathlib.Path(__file__).name,
        "script_sha256": sha256(pathlib.Path(__file__)),
        "sig_digits": SIG_DIGITS,
        "dom_threshold": DOM_THRESHOLD,
    })

    for t in args.tenths:
        r = run_one(t, args.prec, args.steps)
        summary["runs"][r["label"]] = r
        print(
            f"log10eps={r['log10_eps']:+.1f} eps={r['eps_str']} prec={r['prec_bits']} winner={r['winner']:5s} "
            f"tau_first={r['tau_first']} tau_lead={r['tau_lead']}({r['tau_lead_parity']}) tau_settle={r['tau_settle']}({r['tau_settle_parity']}) "
            f"final dom_C={r['final_dom_C']} dom_C3={r['final_dom_C3']} nz={r['final_nz']} pairs={r['final_pair_dom']}",
            flush=True,
        )
        sum_json.write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")

    rows = sorted(summary["runs"].values(), key=lambda r: (-r["log10_eps"], r["prec_bits"]))
    with open(OUT / "summary.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("log10_eps\teps_str\tprec_bits\twinner\ttau_first\ttau_first_parity\ttau_lead\ttau_lead_parity\ttau_settle\ttau_settle_parity\t"
                "final_dom_C\tfinal_dom_C3\tfinal_nz\tfinal_dom_pair01\tfinal_dom_pair23\tfinal_dom_pair45\tfinal_dom_pair67\tfinal_dom_mixed\ttau_last\n")
        for r in rows:
            p = r["final_pair_dom"]
            f.write(
                f"{r['log10_eps']:.1f}\t{r['eps_str']}\t{r['prec_bits']}\t{r['winner']}\t{r['tau_first']}\t{r['tau_first_parity']}\t{r['tau_lead']}\t{r['tau_lead_parity']}\t"
                f"{r['tau_settle']}\t{r['tau_settle_parity']}\t{r['final_dom_C']}\t{r['final_dom_C3']}\t{r['final_nz']}\t"
                f"{p['01']}\t{p['23']}\t{p['45']}\t{p['67']}\t{p['mixed']}\t{r['tau_last']}\n"
            )


if __name__ == "__main__":
    main()
