#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512、ℂ³ の窓の中央の一様種 ＋ 1 マス欠陥の τ = 100 走行（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (b)」による。
  - 初期値: O8⊗O8⊗O8
            ＋ 一様種 ε_unif（外側・中間の O8⊗O8 の非ゼロ 4096 マスごとに、内側 (0,1,0) へ ε_unif·vA·vP）
            ＋ 1 マス欠陥 (0,1,0) へ ε_def = 1/10000。
    作り方は Antigravity の run_n512_nonproduct_tau100_20261209.py の N1（一様種 1/1000）と同じで、
    その関数（build_base_o512, write_tri2_dec, idx512, analyze_snapshot_simple）をそのまま使う。
    違いは ε_unif だけ: log10 ε_unif = -2.025（N = 8 の細かい掃引で見つけた広い ℂ³ の窓の中心）。
  - ε_unif の与え方（申告）: 10^(-2.025) は無理数なので、有効数字 20 桁に丸めた有限小数（厳密な有理数）。
    与えた文字列を summary.json の eps_unif_str に記録する。乱数なし。
  - 256 bit、τ = 100、スレッド 10。エンジンは無改変。割り算・規格化なし。

記録:
  - エンジンには毎歩保存させ（--save-every 1）、書き上がった状態を 1 歩ずつ読んで per_step.tsv に書く。
    τ が 10 の倍数でない状態ファイルは読んだあと消す（容量のため）。10 歩ごとの状態は残す。
  - 各歩の指標は analyze_snapshot_simple の定義どおり:
      主成分 = 最大の 2 進指数から 20 以内。pureC = 内側の添字がすべて {0,1}。
      dom_C / dom_C3 = 主成分のうち pureC / 非 pureC の個数。
      max_de_C / max_de_C3 = pureC / 非 pureC の最大成分の 2 進指数（最大成分からの差）。
      outer_dom_edges / mid_dom_edges = 主成分が乗る外側 / 中間のマス (A1,A2,A3) / (P1,P2,P3) の個数（O8 なら 64）。
      outer_pr / mid_pr = 外側 / 中間のマスごとの二乗和の参加率。
      leader = max_de_C3 > max_de_C なら "C3"、逆なら "C"、同じなら "tie"（2 進指数だけの比較）。

打ち切り:
  - τ >= 30 で dom_C3 == 0（非 pureC の主成分が無くなった＝N1 と同じ状態）になったら、その歩で止める。
  - それ以外は τ = 100 まで走らせる。

出力: runs/n512_c3window_uniform_defect_tau100_20261209/
"""
from __future__ import annotations

import json
import pathlib
import platform
import subprocess
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n512_nonproduct_tau100_20261209 as anti  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n512_c3window_uniform_defect_tau100_20261209"
STEPS = 100
THREADS = 10
PREC = 256
SIG_DIGITS = 20
LOG10_EPS_UNIF_MILLI = -2025          # log10 ε_unif = -2.025
EPS_DEF = Fraction(1, 10000)
KEEP_EVERY = 10
STOP_MIN_TAU = 30


def eps_unif_string() -> str:
    getcontext().prec = SIG_DIGITS + 10
    v = Decimal(10) ** (Decimal(LOG10_EPS_UNIF_MILLI) / Decimal(1000))
    q = v.quantize(Decimal(10) ** (v.adjusted() - SIG_DIGITS + 1))
    return format(q, "f")


def make_init(path: pathlib.Path, eps_unif: Fraction) -> None:
    entries = anti.build_base_o512()
    for (A1, A2, A3), vA in anti.O8_DICT.items():
        for (P1, P2, P3), vP in anti.O8_DICT.items():
            key = (anti.idx512(A1, P1, 0), anti.idx512(A2, P2, 1), anti.idx512(A3, P3, 0))
            entries[key] = entries.get(key, Fraction(0)) + eps_unif * (vA * vP)
    entries[(0, 1, 0)] = entries.get((0, 1, 0), Fraction(0)) + EPS_DEF
    anti.write_tri2_dec(path, entries, PREC)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    eps_str = eps_unif_string()
    eps_unif = Fraction(Decimal(eps_str))
    init_path = OUT / "inits" / "init_B1.tri2"
    init_path.parent.mkdir(parents=True, exist_ok=True)
    if not init_path.exists():
        make_init(init_path, eps_unif)
    od = OUT / "B1_p256"
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init-file", str(init_path), "--prec", str(PREC), "--steps", str(STEPS),
           "--threads", str(THREADS), "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    summary = {
        "python": platform.python_version(), "platform": platform.platform(),
        "engine": ENGINE.name, "engine_sha256": anti.sha256(ENGINE),
        "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
        "log10_eps_unif": LOG10_EPS_UNIF_MILLI / 1000, "eps_unif_str": eps_str, "eps_def": str(EPS_DEF),
        "prec_bits": PREC, "steps_target": STEPS, "threads": THREADS,
        "init_file": str(init_path.relative_to(HERE)), "init_sha256": anti.sha256(init_path),
        "keep_every": KEEP_EVERY, "stop_min_tau": STOP_MIN_TAU,
    }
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
    done = -1
    status = None
    snaps = {}

    def process(tau: int) -> dict:
        sp = od / "states" / f"state_tau_{tau:06d}.tri2"
        m = anti.analyze_snapshot_simple(sp)
        c, c3 = m["max_de_C"], m["max_de_C3"]
        if c is None or c3 is None:
            leader = "C3" if c is None else "C"
        else:
            leader = "C3" if c3 > c else ("C" if c > c3 else "tie")
        m["leader"] = leader
        f = m["inner_pair_fracs"]
        ps.write(f"{tau}\t{m['nz']}\t{m['dom_nz']}\t{m['dom_C']}\t{m['dom_C3']}\t{c}\t{c3}\t{leader}\t"
                 f"{m['outer_dom_edges']}\t{m['mid_dom_edges']}\t{m['outer_pr']}\t{m['mid_pr']}\t"
                 f"{f['(0,1)']}\t{f['(2,3)']}\t{f['(4,5)']}\t{f['(6,7)']}\n")
        ps.flush()
        print(f"[tau={tau:3d}] nz={m['nz']} dom=(C {m['dom_C']}, C3 {m['dom_C3']}) de=(C {c}, C3 {c3}) leader={leader} "
              f"out={m['outer_dom_edges']}(pr {m['outer_pr']:.2f}) mid={m['mid_dom_edges']}(pr {m['mid_pr']:.2f})", flush=True)
        if tau % KEEP_EVERY != 0:
            sp.unlink()
        else:
            snaps[str(tau)] = m
        return m

    while True:
        running = proc.poll() is None
        cur = anti.latest_logged_tau(traj)
        # 状態 tau のファイルは、trajectory に tau+1 が出た時点で書き終わっている（走行中）。終了後は全部読む。
        upto = (cur - 1) if running else STEPS
        while done + 1 <= upto:
            sp = od / "states" / f"state_tau_{done + 1:06d}.tri2"
            if not sp.exists():
                break
            m = process(done + 1)
            done += 1
            if running and done >= STOP_MIN_TAU and m["dom_C3"] == 0:
                status = f"stopped_early_C_won_at_tau{done}"
                proc.terminate()
                try:
                    proc.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    proc.kill()
                break
        if status is not None or not running:
            break
        time.sleep(3)
    so.close()
    se.close()
    ps.close()
    if status is None:
        status = "completed_tau100" if (proc.returncode == 0 and done == STEPS) else f"ended_rc{proc.returncode}_last_tau{done}"
    summary.update({"status": status, "last_tau_analyzed": done, "wall_sec": round(time.time() - t0, 1), "checkpoints": snaps})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={status} last_tau={done} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
