#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""exact_5（一番近い粒 1 つの状態までの距離）、exact_6（発散する歩はどの入力で変わるか）、exact_7（付け替えが決まらない位相の証明）を全部流す。2026-12-24
前に要るもの: exact_1, run_4, exact_4 の結果と、予備の計算の結果（exact_6 が位相と向きを読む。coefficients.npz は Git に無いので、無ければ analysis_one_pair_second_order_every_step_… を先に流す）。
summary.json があるものは飛ばす。1 つでも失敗したら新しいものは始めない。同時に 8 個まで。
出力: 各プログラムの出力と、runs/exact_one_pair_20261224/logs/、log_run_checks.txt
"""
import datetime, pathlib, subprocess, sys, time
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/exact_one_pair_20261224"
P5, P6, P7 = "exact_5_distance_to_the_nearest_one_pair_state_multiprecision_20261224.py", "exact_6_which_input_moves_the_step_where_the_second_order_equation_diverges_20261224.py", "exact_7_phases_where_the_rule_for_the_frame_is_not_determined_rational_20261224.py"
DIST = [("2p10", 192, 5500, 5640), ("2p10", 256, 5600, 5635)]; INP = [("exact", "fixed", "exact"), ("exact", "raw", "exact"), ("exact", "scaled", "exact"), ("preliminary", "fixed", "exact"), ("preliminary", "raw", "exact"), ("exact", "fixed", "preliminary"), ("preliminary", "raw", "preliminary")]
JOBS = [("phases_where_the_frame_is_not_determined.txt", [P7])] + [(f"distance_{r}_B{B}_{a}_{z}/summary.json", [P5, r, str(B), str(a), str(z)]) for r, B, a, z in DIST] + [(f"inputs_2p10_B256_phases_{p}_x0_{x}_directions_{d}/summary.json", [P6, "2p10", "256", p, x, d]) for p, x, d in INP]


def say(s):
    s = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S} {s}"; print(s, flush=True)
    with open(OUT / "log_run_checks.txt", "a", encoding="utf-8") as f: f.write(s + "\n")


def main():
    (OUT / "logs").mkdir(parents=True, exist_ok=True); todo = [j for j in JOBS if not (OUT / j[0]).exists()]; act = {}; bad = []; say(f"start, {len(todo)} of {len(JOBS)} to do")
    while todo and not bad or act:
        for n, (p, t) in list(act.items()):
            if p.poll() is not None:
                del act[n]; say(f"{n}: exit {p.returncode}, {time.time() - t:.0f} s")
                if p.returncode or not (OUT / n).exists(): bad.append(n)
        while todo and not bad and len(act) < 8:
            n, a = todo.pop(0); act[n] = (subprocess.Popen([sys.executable, *a], cwd=H, stdout=open(OUT / f"logs/{n.split('/')[0].removesuffix('.txt')}.txt", "w"), stderr=subprocess.STDOUT), time.time()); say(f"{n}: begin")
        time.sleep(3)
    say(f"FAILED: {bad}" if bad else "ALL DONE"); sys.exit(bool(bad))


if __name__ == "__main__": main()
