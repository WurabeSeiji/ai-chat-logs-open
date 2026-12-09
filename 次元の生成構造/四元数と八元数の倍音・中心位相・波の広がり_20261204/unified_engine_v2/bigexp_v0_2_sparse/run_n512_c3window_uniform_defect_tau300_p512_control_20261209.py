#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の対照走行: C3 の窓の中央の一様種 ＋ 1 マス欠陥、512 bit、τ = 300（2026-12-09）。

目的: 作業 (b)(c-2)（256 bit、τ = 150 まで）で見た「196 ブロックに固定、重みの 99% が 14 ブロック」の状態が、
乱れを足さなくても τ = 150 より先で落ち着くかを見る。あとで乱れを載せる試験の対照と出発点（τ = 150 の状態）にもなる。
木原さんの了解（2026-12-09）による。主任代行（Web の Gemini 4 Neon）の作業 (g) の前段。

  - 初期値は作業 (b) と同じ（run_n512_c3window_uniform_defect_tau100_20261209.py の make_init と同じ有理数）:
    O8⊗O8⊗O8 ＋ 一様種 ε_unif（外側・中間の全ブロックの内側 (0,1,0) へ vA·vP·ε_unif）＋ 欠陥（マス (0,1,0) へ 1/10000）。
    初期値ファイルは 512 bit の桁で書き直す（値は同じ有理数）。
  - 512 bit、τ = 300、10 スレッド。毎歩保存して読み、10 歩ごとの状態だけ残す。打ち切りはしない。エンジンは無改変。
  - 毎歩の指標の定義は作業 (b) と同じ（Antigravity の analyze_snapshot_simple）。
  - 精度の目安: N = 8 の同じ ε_unif では 512 bit と 1024 bit が τ = 322〜335 で離れる。
    N = 64 の論文 1 の走行では 512 bit で τ ≈ 357〜360 に 3 色が 1 色に絞られる（丸めの増幅）。τ = 300 はその手前。
出力: runs/n512_c3window_uniform_defect_tau300_p512_control_20261209/
"""
from __future__ import annotations

import json
import pathlib
import platform
import subprocess
import sys
import time
from decimal import Decimal
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n512_c3window_uniform_defect_tau100_20261209 as runb  # noqa: E402

anti = runb.anti
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n512_c3window_uniform_defect_tau300_p512_control_20261209"
STEPS, PREC, THREADS, KEEP_EVERY = 300, 512, 10, 10


def make_init(path: pathlib.Path, eps_unif: Fraction) -> None:
    entries = anti.build_base_o512()
    for (A1, A2, A3), vA in anti.O8_DICT.items():
        for (P1, P2, P3), vP in anti.O8_DICT.items():
            key = (anti.idx512(A1, P1, 0), anti.idx512(A2, P2, 1), anti.idx512(A3, P3, 0))
            entries[key] = entries.get(key, Fraction(0)) + eps_unif * (vA * vP)
    entries[(0, 1, 0)] = entries.get((0, 1, 0), Fraction(0)) + runb.EPS_DEF
    anti.write_tri2_dec(path, entries, PREC)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    eps_str = runb.eps_unif_string()
    init_path = OUT / "inits" / "init_B1_p512.tri2"
    init_path.parent.mkdir(parents=True, exist_ok=True)
    if not init_path.exists():
        make_init(init_path, Fraction(Decimal(eps_str)))
    od = OUT / "B1_p512"
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init-file", str(init_path), "--prec", str(PREC), "--steps", str(STEPS),
           "--threads", str(THREADS), "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine": ENGINE.name,
               "engine_sha256": anti.sha256(ENGINE), "script": pathlib.Path(__file__).name,
               "script_sha256": anti.sha256(pathlib.Path(__file__)), "eps_unif_str": eps_str, "eps_def": str(runb.EPS_DEF),
               "prec_bits": PREC, "steps_target": STEPS, "threads": THREADS,
               "init_file": str(init_path.relative_to(HERE)), "init_sha256": anti.sha256(init_path), "keep_every": KEEP_EVERY}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")

    t0 = time.time()
    so = open(od / "stdout.txt", "w", encoding="utf-8")
    se = open(od / "stderr.txt", "w", encoding="utf-8")
    proc = subprocess.Popen(cmd, stdout=so, stderr=se)
    traj = od / "trajectory.tsv"
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\tdom_C\tdom_C3\tmax_de_C\tmax_de_C3\tleader\touter_dom_edges\tmid_dom_edges\touter_pr\tmid_pr\t"
             "pair01\tpair23\tpair45\tpair67\twall_sec\n")
    ps.flush()
    done = -1
    snaps = {}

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
                 f"{f['(0,1)']}\t{f['(2,3)']}\t{f['(4,5)']}\t{f['(6,7)']}\t{time.time() - t0:.1f}\n")
        ps.flush()
        print(f"[tau={tau:3d}] nz={m['nz']} dom=(C {m['dom_C']}, C3 {m['dom_C3']}) leader={leader} "
              f"out={m['outer_dom_edges']}(pr {m['outer_pr']:.4f}) mid={m['mid_dom_edges']}(pr {m['mid_pr']:.4f}) "
              f"pairs=({f['(2,3)']:.6f},{f['(4,5)']:.6f},{f['(6,7)']:.6f}) t={time.time() - t0:.0f}s", flush=True)
        if tau % KEEP_EVERY != 0:
            sp.unlink()
        else:
            snaps[str(tau)] = m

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
        time.sleep(3)
    so.close()
    se.close()
    ps.close()
    status = f"completed_tau{STEPS}" if (proc.returncode == 0 and done == STEPS) else f"ended_rc{proc.returncode}_last_tau{done}"
    summary.update({"status": status, "last_tau_analyzed": done, "wall_sec": round(time.time() - t0, 1), "checkpoints": snaps})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={status} last_tau={done} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
