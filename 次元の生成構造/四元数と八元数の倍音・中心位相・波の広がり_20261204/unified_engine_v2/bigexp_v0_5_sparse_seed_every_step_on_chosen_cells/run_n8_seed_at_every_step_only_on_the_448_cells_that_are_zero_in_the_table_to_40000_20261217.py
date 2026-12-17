#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行：八元数の表（N = 8）で、表で 0 の 448 マスだけに、毎歩種を足す。512 ビット、40000 歩。2026-12-17

経緯: 論文『毎歩シード』（2026-12-16）の主張 5 は「発展を起こすのは、表で 0 のマスに入る値である」で、根拠は種を 1 回だけ置いた走行だった。
  「448 マスだけに毎歩足す走行は行っていない」と書いてあり、XSci の AI 査読（xPeerd、12/17）がこの対照が無いことを指摘した。
  木原さんの了解（12/17「進めてください」）を得て走らせる。
条件: 出発点は八元数の表（--init O8）。種を足すのは出発点で 0 のマス（448 個）だけ、毎歩（--seed-all-only-cells-zero-at-start）。
  表の 64 マスには足さない。符号 3 通り（＋ε、−ε、交互）× ε 3 通り（1/10000、1/640000、1/40960000）= 9 本。
  精度・歩数・保存する歩は、全 512 マスに毎歩足した 512 ビットの走行（v0_4 の check_n8_v0_4_vs_v0_3_stepwise_runs_20261215、表から始めた 9 本）と同じ。
  乱数・割り算・正規化は使わない。
前提: check_n8_v0_5_…_20261217.py の summary.json の all_ok が true のときだけ動く。
使い方: python3 このファイル [同時に走らせる数=5]
出力: runs/n8_seed_at_every_step_only_on_the_448_cells_that_are_zero_in_the_table_to_40000_20261217/<符号>__eps_<ε>/
  （states/ は Git に入れない）
"""
import concurrent.futures
import hashlib
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "bigexp_v0_4_sparse_seed_every_step"))
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402   (save steps and ε of the runs to compare with)

ENGINE = HERE / "tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine"
CHECK = HERE / "runs" / "check_n8_v0_5_20261217" / "summary.json"
OUT = HERE / "runs" / "n8_seed_at_every_step_only_on_the_448_cells_that_are_zero_in_the_table_to_40000_20261217"
PREC, THREADS, STEPS = 512, 2, 40000
SAVE = sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(5000, 40001, 500)))


def sha256(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def run_one(sign, en, ev):
    d = OUT / f"{sign}__eps_{en}"
    d.mkdir(parents=True)
    full = [str(ENGINE), "--init", "O8", "--seed-all-every-step", ev, "--seed-all-sign", sign,
            "--seed-all-only-cells-zero-at-start", "--steps", str(STEPS), "--save-steps", ",".join(map(str, SAVE)),
            "--prec", str(PREC), "--threads", str(THREADS), "--out-dir", str(d)]
    (d / "run_args.json").write_text(json.dumps([a.replace(str(HERE.parent), "<unified_engine_v2>") for a in full],
                                                ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
        rc = subprocess.run(full, stdout=so, stderr=se).returncode
    mp = d / "run_meta.json"
    cells = None
    if mp.exists():
        mp.write_text(mp.read_text(encoding="utf-8").replace(str(HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
        cells = json.loads(mp.read_text(encoding="utf-8")).get("seed_all_cells_that_receive_the_seed")
    return {"name": d.name, "rc": rc, "cells_that_receive_the_seed": cells, "elapsed_sec": round(time.time() - t0, 1)}


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    chk = json.loads(CHECK.read_text(encoding="utf-8"))
    assert chk["all_ok"] is True and chk["v0_5_engine_sha256"] == sha256(ENGINE), "run the check of v0_5 first"
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    OUT.mkdir(parents=True)
    jobs = [(sign, en, ev) for sign in ("plus", "minus", "alternating") for en, ev in C.EPS.items()]
    note(f"start: engine sha256={sha256(ENGINE)} jobs={len(jobs)} threads_per_job={THREADS} workers={workers}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for f in concurrent.futures.as_completed([ex.submit(run_one, *j) for j in jobs]):
            r = f.result()
            results.append(r)
            note(f"{r['name']}: rc={r['rc']} cells={r['cells_that_receive_the_seed']} {r['elapsed_sec']} s")
    results.sort(key=lambda r: r["name"])
    (OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": sha256(ENGINE), "prec": PREC, "steps": STEPS, "threads_per_job": THREADS,
         "all_completed": all(r["rc"] == 0 and r["cells_that_receive_the_seed"] == 448 for r in results), "runs": results},
        ensure_ascii=False, indent=1), encoding="utf-8")
    note("done")


if __name__ == "__main__":
    main()
