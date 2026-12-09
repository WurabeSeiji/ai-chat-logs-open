#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の作業 (b) の走行を τ = 100 の状態から τ = 150 まで延長する（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (c-2)」による。
  - 入力: runs/n512_c3window_uniform_defect_tau100_20261209/B1_p256/states/state_tau_000100.tri2
    （作業 (b) がそのまま書き出した状態。手を加えない）。
  - エンジンに --init-file で読ませ、256 bit のまま 50 歩進める。エンジンは読んだファイルの TAU から数え続ける。
    再開が通し走行と一致することは N = 64 で確かめてある（保存→読込→保存がバイト一致、再開後の軌跡と E が一致）。
  - 毎歩の指標の定義・記録の形は run_n512_c3window_uniform_defect_tau100_20261209.py と同じ。
    10 歩ごとの状態だけ残す。打ち切りはしない（τ = 150 まで走らせる）。
  - エンジンは無改変。割り算・規格化なし。

出力: runs/n512_c3window_uniform_defect_tau100_20261209/resume_100_150/
"""
from __future__ import annotations

import json
import pathlib
import platform
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n512_c3window_uniform_defect_tau100_20261209 as runb  # noqa: E402

anti = runb.anti
ENGINE = HERE / "tri_bigexp_sparse_engine"
SRC = runb.OUT / "B1_p256" / "states" / "state_tau_000100.tri2"
OUT = runb.OUT / "resume_100_150"
TAU0 = 100
NSTEPS = 50
KEEP_EVERY = 10


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    od = OUT / "B1_p256_resume"
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init-file", str(SRC), "--prec", str(runb.PREC), "--steps", str(NSTEPS),
           "--threads", str(runb.THREADS), "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine": ENGINE.name,
               "engine_sha256": anti.sha256(ENGINE), "script": pathlib.Path(__file__).name,
               "script_sha256": anti.sha256(pathlib.Path(__file__)), "source_state": str(SRC.relative_to(HERE)),
               "source_sha256": anti.sha256(SRC), "prec_bits": runb.PREC, "tau_from": TAU0, "tau_to": TAU0 + NSTEPS}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    so = open(od / "stdout.txt", "w", encoding="utf-8")
    se = open(od / "stderr.txt", "w", encoding="utf-8")
    proc = subprocess.Popen(cmd, stdout=so, stderr=se)
    traj = od / "trajectory.tsv"
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\tdom_C\tdom_C3\tmax_de_C\tmax_de_C3\tleader\touter_dom_edges\tmid_dom_edges\touter_pr\tmid_pr\t"
             "pair01\tpair23\tpair45\tpair67\n")
    ps.flush()
    done = TAU0          # τ = 100 は作業 (b) で読んである。ここでは τ = 101 から記録する。
    snaps = {}
    end = TAU0 + NSTEPS

    def process(tau: int) -> None:
        sp = od / "states" / f"state_tau_{tau:06d}.tri2"
        m = anti.analyze_snapshot_simple(sp)
        c, c3 = m["max_de_C"], m["max_de_C3"]
        if c is None or c3 is None:
            leader = "C3" if c is None else "C"
        else:
            leader = "C3" if c3 > c else ("C" if c > c3 else "tie")
        f = m["inner_pair_fracs"]
        ps.write(f"{tau}\t{m['nz']}\t{m['dom_nz']}\t{m['dom_C']}\t{m['dom_C3']}\t{c}\t{c3}\t{leader}\t"
                 f"{m['outer_dom_edges']}\t{m['mid_dom_edges']}\t{m['outer_pr']}\t{m['mid_pr']}\t"
                 f"{f['(0,1)']}\t{f['(2,3)']}\t{f['(4,5)']}\t{f['(6,7)']}\n")
        ps.flush()
        print(f"[tau={tau:3d}] nz={m['nz']} dom=(C {m['dom_C']}, C3 {m['dom_C3']}) de=(C {c}, C3 {c3}) leader={leader} "
              f"out={m['outer_dom_edges']}(pr {m['outer_pr']:.2f}) mid={m['mid_dom_edges']}(pr {m['mid_pr']:.2f}) pairs={f}", flush=True)
        if tau % KEEP_EVERY != 0:
            sp.unlink()
        else:
            snaps[str(tau)] = m

    while True:
        running = proc.poll() is None
        cur = anti.latest_logged_tau(traj)
        upto = (cur - 1) if running else end
        while done + 1 <= upto:
            sp = od / "states" / f"state_tau_{done + 1:06d}.tri2"
            if not sp.exists():
                break
            process(done + 1)
            done += 1
        if not running:
            break
        time.sleep(3)
    so.close()
    se.close()
    ps.close()
    status = "completed_tau150" if (proc.returncode == 0 and done == end) else f"ended_rc{proc.returncode}_last_tau{done}"
    summary.update({"status": status, "last_tau_analyzed": done, "wall_sec": round(time.time() - t0, 1), "checkpoints": snaps})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={status} last_tau={done} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
