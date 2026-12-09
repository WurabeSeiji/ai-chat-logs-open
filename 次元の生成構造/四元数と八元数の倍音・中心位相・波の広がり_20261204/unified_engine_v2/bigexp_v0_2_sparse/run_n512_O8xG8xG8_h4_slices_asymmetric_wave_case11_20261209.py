#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: O8 ⊗ G8 ⊗ G8 に、H4 の 4 枚のスライスで比を変えた直交する型の波を置く試験（11 件目、512 bit、τ = 0→200）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - 背景: 6 件目と同じ O8 ⊗ G8 ⊗ G8（非ゼロ 4096 個）。
  - 波: 9 件目と同じ場所（最外が H4 の 16 ブロック、中段 (2,0,2)、内側 8 マスの値を q → q+4 に足す。128 マス）。
        ただし掛ける比を、最外の第 2 添字 B（スライス）ごとに変える: B = 0: +0.25、B = 1: −0.25、B = 2: +0.125、B = 3: −0.125。10 進で厳密。
        初期の波の二乗和のスライスごとの割合は 0.4 : 0.4 : 0.1 : 0.1。
  - エンジン（無改変）で 512 bit、200 歩、10 スレッド。乱れなし（基準、ブロックの符号を取るため）と波ありを順に走らせる。
  - 読出しだけの割り算（申告）: 重みの比、参加率、64 ブロックの平均、状態全体の二乗和の平方根で割ること。角度（atan2）も読出し。
毎歩の記録（per_step.tsv）: 9 件目と同じ列。ただし ref_B の取り方が違う:
  ref_B  = 背景の値を q → q+4 に移した形（比の符号を含めない）のうち、スライス B の 32 マスを二乗和の平方根 1 にそろえたもの。
           4 枚に共通の向きの基準なので、初期値では qre_0 > 0、qre_1 < 0、qre_2 > 0、qre_3 < 0 になる。
  Jref_B, qre_B, qim_B, qabs_B, qsre_B, qsim_B, cov_B, wv_B0..wv_B7 の定義は 9 件目と同じ。
  追加の列:
  th_B (B = 0..3)   : 符号をそろえた版の角度 atan2(qsim_B, qsre_B)（ラジアン）
  dth_B (B = 1..3)  : th_B − th_0 を (−π, π] に折り返したもの（スライス B とスライス 0 の相対の角度）
  qratio_B (B = 1..3): qabs_B ÷ qabs_0
出力: runs/n512_O8xG8xG8_h4_slices_asymmetric_wave_case11_20261209/
"""
from __future__ import annotations

import decimal
import json
import math
import pathlib
import platform
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import run_n512_nonproduct_tau100_20261209 as anti  # noqa: E402
import run_n512_O8xH_local_wave_case2_20261209 as c2  # noqa: E402
import run_n512_O8xG8xG8_baseline_case6_20261209 as c6  # noqa: E402
import run_n512_O8xG8xG8_orthogonal_wave_case8_20261209 as c8  # noqa: E402
import run_n512_O8xG8xG8_h4_slices_wave_case9_20261209 as c9  # noqa: E402

OUT = HERE / "runs" / "n512_O8xG8xG8_h4_slices_asymmetric_wave_case11_20261209"
STEPS, KEEP_EVERY, THREADS, PREC, LIMIT_SEC = 200, 50, 10, 512, 100
RATIOS = {0: decimal.Decimal("0.25"), 1: decimal.Decimal("-0.25"), 2: decimal.Decimal("0.125"), 3: decimal.Decimal("-0.125")}
MID = c9.MID


def run_engine(init: pathlib.Path, od: pathlib.Path) -> tuple:
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(c2.ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(STEPS), "--threads", str(THREADS),
           "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(od / "stdout.txt", "w", encoding="utf-8") as so, open(od / "stderr.txt", "w", encoding="utf-8") as se:
        try:
            rc = subprocess.run(cmd, stdout=so, stderr=se, timeout=LIMIT_SEC).returncode
        except subprocess.TimeoutExpired:
            rc = "timeout"
    return round(time.time() - t0, 1), rc


def make_wave_init(src: pathlib.Path, dst: pathlib.Path) -> list:
    decimal.getcontext().prec = 900
    decimal.getcontext().clear_flags()
    head, rows, added = [], [], []
    h4 = set(c9.H4)
    with open(src, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                head.append(line)
                continue
            p = line.split()
            i, j, k = int(p[0]), int(p[1]), int(p[2])
            rows.append((i, j, k, p[3]))
            if (i // 64, j // 64, k // 64) in h4 and ((i % 64) // 8, (j % 64) // 8, (k % 64) // 8) == MID:
                assert j % 8 in (0, 1)
                added.append((i, j + 4, k, p[3], format(decimal.Decimal(p[3]) * RATIOS[j // 64], "f")))
    assert not decimal.getcontext().flags[decimal.Inexact], "積が丸められた"
    assert len(added) == 128, len(added)
    have = {r[:3] for r in rows}
    for i, j, k, _, s in added:
        assert (i, j, k) not in have
        rows.append((i, j, k, s))
    rows.sort(key=lambda r: r[:3])
    with open(dst, "w", encoding="utf-8", newline="\n") as g:
        for line in head:
            g.write(f"NZ {len(rows)}\n" if line.startswith("NZ ") else line)
        for i, j, k, v in rows:
            g.write(f"{i} {j} {k} {v}\n")
    return added


def wrap(x: float) -> float:
    while x > math.pi:
        x -= 2 * math.pi
    while x <= -math.pi:
        x += 2 * math.pi
    return x


EXTRA = (["dB_bg_h4"] + [f"wv_B{B}" for B in range(8)] + [f"{n}_{B}" for B in range(4) for n in ("qre", "qim", "qabs", "qsre", "qsim", "cov", "th")]
         + [f"{n}_{B}" for B in (1, 2, 3) for n in ("dth", "qratio")])
COLS = c8.COLS + EXTRA


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init_bg = OUT / "inits" / "init_O8xG8xG8.tri2"
    init_pt = OUT / "inits" / "init_O8xG8xG8_h4wave_asym.tri2"
    nz0, _ = c6.make_init(init_bg)
    added = make_wave_init(init_bg, init_pt)
    with open(OUT / "added_cells.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("i\tj\tk\tbackground_value_at_(i,j-4,k)\tadded_value\n")
        for c in added:
            f.write("\t".join(str(x) for x in c) + "\n")
    # 基準の形は背景の値（比の符号を含めない）から作る: build_refs は 5 番目の要素を使うので、背景の値を入れて渡す
    ref, jref = c9.build_refs([(i, j, k, bgv, bgv) for i, j, k, bgv, _ in added])
    h4 = set(c9.H4)
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "init_bg_sha256": anti.sha256(init_bg), "init_pt_sha256": anti.sha256(init_pt), "init_nz_bg": nz0, "init_nz_wave": nz0 + len(added),
               "prec_bits": PREC, "steps": STEPS, "slice_ratios": {str(k): str(v) for k, v in RATIOS.items()}, "mid": list(MID)}
    t0 = time.time()
    summary["wall_sec_bg"], rc1 = run_engine(init_bg, OUT / "bg_p512")
    summary["wall_sec_wave"], rc2 = run_engine(init_pt, OUT / "wave_p512")
    summary["engine_rc"] = [rc1, rc2]
    print(f"engines done bg {summary['wall_sec_bg']}s rc={rc1} wave {summary['wall_sec_wave']}s rc={rc2}", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\t" + "\t".join(COLS) + "\n")
    ob = open(OUT / "outer_blocks.tsv", "w", encoding="utf-8", newline="\n")
    ob.write("tau\touter\twave_channel_fraction\tdB_bg_fraction\n")
    prev = {}
    last = -1
    for t in range(STEPS + 1):
        sb = OUT / "bg_p512" / "states" / f"state_tau_{t:06d}.tri2"
        sp = OUT / "wave_p512" / "states" / f"state_tau_{t:06d}.tri2"
        if not (sb.exists() and sp.exists()):
            break
        m = anti.analyze_snapshot_simple(sp)
        bsign = c8.block_signs(c6.load_signed(sb))
        pt = c6.load_signed(sp)
        res, wof, dbf = c8.analyze(pt, bsign)
        res["dB_bg_h4"] = sum(v for o, v in dbf.items() if o in h4) if dbf else float("nan")
        res.update(c9.slice_readout(pt, bsign, ref, jref))
        for B in range(4):
            res[f"th_{B}"] = math.atan2(res[f"qsim_{B}"], res[f"qsre_{B}"])
        for B in (1, 2, 3):
            res[f"dth_{B}"] = wrap(res[f"th_{B}"] - res["th_0"])
            res[f"qratio_{B}"] = res[f"qabs_{B}"] / res["qabs_0"] if res["qabs_0"] > 0 else float("nan")
        for name, src in (("dB_bg_growth", "log2_dB_bg"), ("wave_growth", "log2_wave_amp")):
            ok = prev.get(src) is not None and not math.isnan(res[src])
            res[name] = 2.0 ** (res[src] - prev[src]) if ok else float("nan")
            prev[src] = None if math.isnan(res[src]) else res[src]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t"
                 + "\t".join(f"{res[c]:.9e}" if isinstance(res[c], float) else str(res[c]) for c in COLS) + "\n")
        ps.flush()
        for o in sorted(bsign):
            ob.write(f"{t}\t{o}\t{wof.get(o, 0.0):.9e}\t{dbf.get(o, 0.0):.9e}\n")
        if t % 10 == 0 or t <= 5:
            print(f"[tau={t}] nz={m['nz']} bgPR={res['bg_pr_outer']:.6f} l2dB={res['log2_dB_bg']:.3f} l2w={res['log2_wave_amp']:.4f} wPRo={res['wv_pr_outer']:.3f} "
                  + "wB=" + "/".join(f"{res[f'wv_B{B}']:.5f}" for B in range(4)) + f" B4-7={sum(res[f'wv_B{B}'] for B in range(4, 8)):.1e} "
                  + "qabs=" + "/".join(f"{res[f'qabs_{B}']:.5f}" for B in range(4)) + " dth=" + "/".join(f"{res[f'dth_{B}']:+.4f}" for B in (1, 2, 3))
                  + f" other={res['w_other']:.1e}", flush=True)
        if t % KEEP_EVERY != 0:
            sb.unlink()
            sp.unlink()
        last = t
    ps.close()
    ob.close()
    summary.update({"status": "completed" if last == STEPS else f"stopped_last_tau{last}", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={summary['status']} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
