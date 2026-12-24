#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""exact_10（3 次の式）を全部の組について流す。2026-12-24
前に要るもの: exact_1, run_4, exact_4 の結果。
組: 4 つの強さ × 式の種類 3（full, reading, only104）を 256 ビットで。full は 384 ビットでも。2p10 と 2p12 の full をほかの 3 走行の位相で。2p10 の full を x_0 の (1 + 2^-20) 倍で。
summary.json があるものは飛ばす。途中で止まったものは最後の控えから続ける。1 つでも失敗したら新しいものは始めない。同時に 8 個まで。
出力: 各計算の出力と、runs/exact_one_pair_20261224/logs/、log_run_third_order.txt
"""
import datetime, pathlib, subprocess, sys, time
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/exact_one_pair_20261224"; P = "exact_10_third_order_equation_every_step_against_the_runs_multiprecision_20261224.py"; RUNS = ["2p14", "2p12", "2p11", "2p10"]
ALL = [(r, 256, k, r, 0) for k in ("full", "reading", "only104") for r in RUNS] + [("2p10", 256, "full", "2p10", 20)] + [(r, 256, "full", o, 0) for r in ("2p10", "2p12") for o in RUNS if o != r] + [(r, 384, "full", r, 0) for r in RUNS]
JOBS = [(f"third_order_{k}_{r}_phases_{o}_B{B}" + (f"_x0_2m{m}" if m else ""), [P, r, str(B), k, o, str(m)]) for r, B, k, o, m in ALL]


def say(s):
    s = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S} {s}"; print(s, flush=True)
    with open(OUT / "log_run_third_order.txt", "a", encoding="utf-8") as f: f.write(s + "\n")


def main():
    (OUT / "logs").mkdir(parents=True, exist_ok=True); have = lambda n: (OUT / n / "summary.json").exists(); todo = [j for j in JOBS if not have(j[0])]; act = {}; bad = []; say(f"start, {len(todo)} of {len(JOBS)} to do")
    while todo and not bad or act:
        for n, (p, t) in list(act.items()):
            if p.poll() is not None:
                del act[n]; say(f"{n}: exit {p.returncode}, {time.time() - t:.0f} s")
                if p.returncode or not have(n): bad.append(n)
        while todo and not bad and len(act) < 8: n, a = todo.pop(0); act[n] = (subprocess.Popen([sys.executable, *a], cwd=H, stdout=open(OUT / f"logs/{n}.txt", "a"), stderr=subprocess.STDOUT), time.time()); say(f"{n}: begin")
        time.sleep(3)
    say(f"FAILED: {bad}" if bad else "ALL DONE"); sys.exit(bool(bad))


if __name__ == "__main__": main()
