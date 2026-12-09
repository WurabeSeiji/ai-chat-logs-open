#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の「組み立てた背景」O8 ⊗ H の基準走行（何も置かない、512 bit、τ = 100）（2026-12-09）。

木原さんの案（2026-12-09）: N = 64 で外から波を置いても簡単には崩れなかった初期状態（論文 1 の背景 H）を参考に、
それを大きくした初期値を外から作り込み、何も置かずにしばらく安定して生き残るかを見る。主任代行（Web の Gemini 4 Neon）も同じ形を第 1 候補とした。
  - H は論文 1 の系列 1B の初期値ファイル（背景だけ、ε = 0）をそのまま読む:
      ../bigexp_v0_1/runs/paper1_s3_precision_v2/series_1B_strong_coupling/init_eps000.tri2
      （N = 64、非ゼロ 512 個、170 桁の 10 進数。H = O8 ⊗ M̂8 / 8、内側は a,c ∈ {2,3}、b ∈ {0,1} の 1 色 8 マス。
       M̂8 を作るときのノルム 1 への正規化は論文 1 の側で済んでいる。ここでは新しい割り算・正規化をしない。）
  - N = 512 の初期値: T(64A + i, 64B + j, 64C + k) = O8(A,B,C) · H(i,j,k)。O8 は ±1 なので、H の 10 進の文字列に符号を付けるだけで、値は厳密に同じ。
    非ゼロは 64 × 512 = 32768 個。
  - 512 bit、τ = 100、10 スレッド。エンジンは無改変。毎歩読み、20 歩ごとの状態を残す。
毎歩の記録（per_step.tsv）: Antigravity の analyze_snapshot_simple と同じ指標（nz、主成分の数、ℂ／非 ℂ、外側・中間の参加率、色の対の重み）と、
  below_dom_max_de : 主成分（最大から 2^-20 以内）でない成分の最大の高さ（log2、最大成分比）。丸めの残りや沈んだ成分の大きさ。
20 歩ごとの記録（blocks.tsv、600 bit の mpmath で値を読む）:
  spread_outer_log2 : 主成分の各マスについて、いちばん外の 64 ブロックでの |値| の log2(最大/最小)。その最大（厳密な積なら 0）。
  n_dom_inner_cells : 主成分が乗る内側のマス（i mod 8 の組）の種類の数と、その一覧。
出力: runs/n512_built_background_O8xH_baseline_20261209/
"""
from __future__ import annotations

import json
import pathlib
import platform
import subprocess
import sys
import time

import mpmath

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import run_n512_nonproduct_tau100_20261209 as anti  # noqa: E402
import tri_bigexp_io as tbio  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
H_FILE = HERE.parent / "bigexp_v0_1" / "runs" / "paper1_s3_precision_v2" / "series_1B_strong_coupling" / "init_eps000.tri2"
OUT = HERE / "runs" / "n512_built_background_O8xH_baseline_20261209"
STEPS, PREC, THREADS, KEEP_EVERY = 100, 512, 10, 20


def make_init(path: pathlib.Path) -> int:
    h = []
    with open(H_FILE, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                assert not body or line.split()[1] == "DEC"
                continue
            p = line.split()
            if len(p) == 4:
                h.append((int(p[0]), int(p[1]), int(p[2]), p[3]))
    assert len(h) == 512
    rows = []
    for (A, B, C), vA in anti.O8_DICT.items():
        for i, j, k, s in h:
            val = s if int(vA) > 0 else (s[1:] if s.startswith("-") else "-" + s)
            rows.append((64 * A + i, 64 * B + j, 64 * C + k, val))
    rows.sort()
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# TRI_BIGEXP_STATE_V1\nN 512\nPREC_BITS {PREC}\nTAU 0\nE_DEC 0\nNZ {len(rows)}\nFORMAT DEC\n")
        for i, j, k, v in rows:
            f.write(f"{i} {j} {k} {v}\n")
    return len(rows)


def block_check(sp: pathlib.Path) -> dict:
    with mpmath.workprec(700):
        vals = {}
        emax = None
        with open(sp, "r", encoding="utf-8") as f:
            body = False
            for line in f:
                if not body:
                    body = line.startswith("FORMAT")
                    continue
                p = line.split()
                if len(p) < 5 or p[3] in ("0", "-0"):
                    continue
                e = int(p[4])
                vals[(int(p[0]), int(p[1]), int(p[2]))] = (p[3], e)
                emax = e if emax is None or e > emax else emax
        groups = {}
        inner = set()
        for (i, j, k), (tok, e) in vals.items():
            if e - emax < -24:
                continue
            m = abs(tbio.hex_mant_to_mpf(tok))
            lg = mpmath.log(m, 2) + e
            groups.setdefault((i % 64, j % 64, k % 64), []).append(lg)
        gmax = max(max(v) for v in groups.values())
        spread = mpmath.mpf(0)
        ndom = 0
        for key, v in groups.items():
            if max(v) - gmax < -20:
                continue
            ndom += len(v)
            inner.add((key[0] % 8, key[1] % 8, key[2] % 8))
            s = max(v) - min(v)
            spread = s if s > spread else spread
        return {"spread_outer_log2": float(spread), "log2_of_spread": float(mpmath.log(spread, 2)) if spread > 0 else None,
                "n_dom_cells_checked": ndom, "n_dom_inner_cells": len(inner), "dom_inner_cells": sorted(inner)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    init = OUT / "inits" / "init_O8xH.tri2"
    init.parent.mkdir(parents=True, exist_ok=True)
    nz0 = make_init(init)
    od = OUT / "run_p512"
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(STEPS), "--threads", str(THREADS),
           "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "h_file": str(H_FILE.relative_to(HERE.parent)), "h_file_sha256": anti.sha256(H_FILE), "init_sha256": anti.sha256(init),
               "init_nz": nz0, "prec_bits": PREC, "steps": STEPS}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    so, se = open(od / "stdout.txt", "w", encoding="utf-8"), open(od / "stderr.txt", "w", encoding="utf-8")
    proc = subprocess.Popen(cmd, stdout=so, stderr=se)
    traj = od / "trajectory.tsv"
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\tdom_C\tdom_C3\touter_dom_edges\tmid_dom_edges\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\tbelow_dom_max_de\twall_sec\n")
    bl = open(OUT / "blocks.tsv", "w", encoding="utf-8", newline="\n")
    bl.write("tau\tspread_outer_log2\tlog2_of_spread\tn_dom_cells_checked\tn_dom_inner_cells\tdom_inner_cells\n")
    blocks = {}
    done = -1
    while True:
        running = proc.poll() is None
        cur = anti.latest_logged_tau(traj)
        upto = (cur - 1) if running else STEPS
        while done + 1 <= upto:
            t = done + 1
            sp = od / "states" / f"state_tau_{t:06d}.tri2"
            if not sp.exists():
                break
            m = anti.analyze_snapshot_simple(sp)
            emax = None
            exps = []
            with open(sp, "r", encoding="utf-8") as f:
                body = False
                for line in f:
                    if not body:
                        body = line.startswith("FORMAT")
                        continue
                    p = line.split()
                    if len(p) >= 5 and p[3] not in ("0", "-0"):
                        exps.append(int(p[4]))
            emax = max(exps)
            low = [e - emax for e in exps if e - emax < -20]
            bd = max(low) if low else None
            fr = m["inner_pair_fracs"]
            ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['dom_C']}\t{m['dom_C3']}\t{m['outer_dom_edges']}\t{m['mid_dom_edges']}\t"
                     f"{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t{bd}\t{time.time() - t0:.1f}\n")
            ps.flush()
            if t % KEEP_EVERY == 0:
                b = block_check(sp)
                blocks[str(t)] = b
                bl.write(f"{t}\t{b['spread_outer_log2']:.6e}\t{b['log2_of_spread']}\t{b['n_dom_cells_checked']}\t{b['n_dom_inner_cells']}\t{b['dom_inner_cells']}\n")
                bl.flush()
            if t % 10 == 0:
                print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} (C {m['dom_C']}, C3 {m['dom_C3']}) out_pr={m['outer_pr']} mid_pr={m['mid_pr']} "
                      f"pairs=({fr['(2,3)']},{fr['(4,5)']},{fr['(6,7)']}) below={bd} blocks={blocks.get(str(t))} t={time.time() - t0:.0f}s", flush=True)
            if t % KEEP_EVERY != 0:
                sp.unlink()
            done += 1
        if not running:
            break
        time.sleep(2)
    for h in (so, se, ps, bl):
        h.close()
    status = "completed" if (proc.returncode == 0 and done == STEPS) else f"ended_rc{proc.returncode}_last_tau{done}"
    summary.update({"status": status, "wall_sec": round(time.time() - t0, 1), "blocks": blocks})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={status} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
