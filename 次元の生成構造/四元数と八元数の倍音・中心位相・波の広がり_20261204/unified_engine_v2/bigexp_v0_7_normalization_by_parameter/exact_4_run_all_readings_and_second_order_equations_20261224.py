#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""exact_2（読出し）と exact_3（2 次の式）を、4 つの走行 × 桁 2 通りの全部について流す。2026-12-24
順: 走行 run_4 が終わった乱れから、読出し -> 同じ走行の位相での 2 次の式。B = 256 では、2p12 と 2p10 をほかの 3 走行の位相でも進める。
同時に動かす数: 走行 run_4 が残っているあいだは 2、終わったら 8。summary.json があるものは飛ばす（途中で止まった読出しは、100 歩ごとの控えから続ける。2 次の式は最初からやり直す）。1 つでも失敗したら新しいものは始めず、終わりに失敗を示す。
出力: 各プログラムの出力と、runs/exact_one_pair_20261224/log_run_all.txt、logs/
"""
import datetime, pathlib, subprocess, sys, time
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/exact_one_pair_20261224"; RUN = H / "runs/one_pair_four_strengths_every_step_20261224"; RUNS = ["2p14", "2p12", "2p11", "2p10"]
P2, P3 = "exact_2_read_the_phase_and_the_changes_of_form_from_every_state_multiprecision_20261224.py", "exact_3_second_order_equation_every_step_against_the_runs_multiprecision_20261224.py"
name_r = lambda r, B: f"read_{r}_B{B}"; name_s = lambda r, o, B: f"second_order_{r}_phases_{o}_B{B}"; have = lambda d: (OUT / d / "summary.json").exists()
JOBS = [(name_r(r, B), [P2, r, str(B)], [], r) for r in ("2p10", "2p14", "2p12", "2p11") for B in (256, 384)] + [(name_s(r, r, B), [P3, r, str(B)], [name_r(r, B)], r) for B in (256, 384) for r in RUNS] + [(name_s(r, o, 256), [P3, r, "256", o], [name_r(r, 256), name_r(o, 256)], r) for r in ("2p12", "2p10") for o in RUNS if o != r]


def say(s):
    s = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S} {s}"; print(s, flush=True)
    with open(OUT / "log_run_all.txt", "a", encoding="utf-8") as f: f.write(s + "\n")


def main():
    (OUT / "logs").mkdir(parents=True, exist_ok=True); todo = [j for j in JOBS if not have(j[0])]; act = {}; bad = []; say(f"start, {len(todo)} of {len(JOBS)} to do")
    while todo and not bad or act:
        for n, (p, t) in list(act.items()):
            if p.poll() is not None:
                del act[n]; say(f"{n}: exit {p.returncode}, {time.time() - t:.0f} s")
                if p.returncode or not have(n): bad.append(n)
        done = {r: (RUN / f"none__{r}/done.json").exists() for r in RUNS}; room = (8 if all(done.values()) else 2) - len(act)
        for j in list(todo):
            if room <= 0 or bad: break
            if done[j[3]] and all(have(x) and x not in act for x in j[2]):
                act[j[0]] = (subprocess.Popen([sys.executable, *j[1]], cwd=H, stdout=open(OUT / f"logs/{j[0]}.txt", "w"), stderr=subprocess.STDOUT), time.time()); todo.remove(j); room -= 1; say(f"{j[0]}: begin")
        time.sleep(3)
    say(f"FAILED: {bad}" if bad else "ALL DONE"); sys.exit(bool(bad))


if __name__ == "__main__":
    main()
