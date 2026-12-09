#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: 9 件目と同じ初期値（O8 ⊗ G8 ⊗ G8 に H4 の 16 ブロックの直交する型の波）を τ = 0→400 まで、512 bit と 1024 bit で走らせて比べる（10 件目）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - 初期値: 9 件目の make_wave_init をそのまま使う（非ゼロ 4224 個、10 進で厳密）。
  - エンジン（無改変）で 400 歩、10 スレッド。波ありを 512 bit と 1024 bit で、乱れなし（基準）を 1024 bit で走らせる。
    基準は、その歩のブロックの符号（O8 ↔ Õ8 の交代）を取るためだけに使う。
  - 主任の指示: エンジンの合計が 2 分を超えそうなら止めて報告。1 本あたり LIMIT_SEC 秒で打ち切る。
  - 読出しだけの割り算（申告）: 重みの比、参加率、64 ブロックの平均、状態全体の二乗和の平方根で割ること。
毎歩の記録（per_step.tsv）。p512_ / p1024_ を頭につけた列は、それぞれの精度の状態から 9 件目と同じ定義で読んだもの:
  nz, dom_nz, w_wave, w_other, bg_pr_outer, bg_pr_mid, bg_off_o8_blocks, log2_dB_bg, dB_bg_pr_outer, dB_bg_h4,
  wave_amp, log2_wave_amp, wv_pr_outer, wv_pr_mid, n_wave_cells, wv_B4to7, qre_0, qim_0, qabs_0, cov_0
精度の比較の列（512 bit の状態 a と 1024 bit の状態 b を、それぞれ二乗和の平方根でそろえて引いた差 d。整数のまま計算）:
  log2_diff, diff_growth     : d の大きさ（log2）と 1 歩の比
  log2_diff_uniform          : d にその歩のブロックの符号を掛け、最外 64 ブロックで平均した部分（最外に一様な部分）の大きさ
  log2_diff_nonuniform       : d の残り（最外に一様でない部分）の大きさ。6 件目（修正版）と同じ分け方。ただし符号は基準（1024 bit）の状態から取り、
                               値の無いブロックは 0 として数える（波のチャネルは 32 ブロックにしか無いので）。
  log2_diff_bg_ch, log2_diff_wave_ch : d を背景チャネル（q ∈ {0,1}）と波のチャネル（q ∈ {4,5}）に分けた大きさ
  log2_dw_wave               : 波のチャネルの重み（全体比）の、512 bit と 1024 bit の差の絶対値（log2、整数で厳密）
  d_log2_wave_amp, d_log2_dB_bg : log2 の値どうしの差（512 − 1024）。倍精度の引き算なので 1e-9 より細かい差は読めない（表の桁数による）。
出力: runs/n512_O8xG8xG8_h4_slices_wave_tau400_p512_p1024_case10_20261209/
"""
from __future__ import annotations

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

OUT = HERE / "runs" / "n512_O8xG8xG8_h4_slices_wave_tau400_p512_p1024_case10_20261209"
STEPS, KEEP_EVERY, THREADS, LIMIT_SEC = 400, 50, 10, 100
PRECS = (512, 1024)
PCOLS = ["nz", "dom_nz", "w_wave", "w_other", "bg_pr_outer", "bg_pr_mid", "bg_off_o8_blocks", "log2_dB_bg", "dB_bg_pr_outer", "dB_bg_h4",
         "wave_amp", "log2_wave_amp", "wv_pr_outer", "wv_pr_mid", "n_wave_cells", "wv_B4to7", "qre_0", "qim_0", "qabs_0", "cov_0"]
DCOLS = ["log2_diff", "diff_growth", "log2_diff_uniform", "log2_diff_nonuniform", "log2_diff_bg_ch", "log2_diff_wave_ch", "log2_dw_wave",
         "d_log2_wave_amp", "d_log2_dB_bg"]


def run_engine(init: pathlib.Path, od: pathlib.Path, prec: int) -> tuple:
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(c2.ENGINE), "--init-file", str(init), "--prec", str(prec), "--steps", str(STEPS), "--threads", str(THREADS),
           "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(od / "stdout.txt", "w", encoding="utf-8") as so, open(od / "stderr.txt", "w", encoding="utf-8") as se:
        try:
            rc = subprocess.run(cmd, stdout=so, stderr=se, timeout=LIMIT_SEC).returncode
        except subprocess.TimeoutExpired:
            rc = "timeout"
    return round(time.time() - t0, 1), rc


def one_state(path: pathlib.Path, pt: dict, bsign: dict, ref: dict, jref: dict, h4: set) -> dict:
    m = anti.analyze_snapshot_simple(path)
    res, _, dbf = c8.analyze(pt, bsign)
    res["dB_bg_h4"] = sum(v for o, v in dbf.items() if o in h4) if dbf else float("nan")
    sl = c9.slice_readout(pt, bsign, ref, jref)
    res["wv_B4to7"] = sum(sl[f"wv_B{B}"] for B in range(4, 8))
    for n in ("qre_0", "qim_0", "qabs_0", "cov_0"):
        res[n] = sl[n]
    res["nz"], res["dom_nz"] = m["nz"], m["dom_nz"]
    return res


def precision_compare(a: dict, b: dict, bsign: dict) -> dict:
    ta, tb = sum(v * v for v in a.values()), sum(v * v for v in b.values())
    na, nb = math.isqrt(ta), math.isqrt(tb)
    den = na * nb
    num = {key: a.get(key, 0) * nb - b.get(key, 0) * na for key in set(a) | set(b)}
    tot = sum(v * v for v in num.values())
    groups, stray = {}, 0
    ech = {"bg": 0, "wave": 0}
    for (i, j, k), v in num.items():
        q = j % 8
        if q in (0, 1):
            ech["bg"] += v * v
        elif q in (4, 5):
            ech["wave"] += v * v
        o = (i // 64, j // 64, k // 64)
        if o in bsign:
            groups.setdefault((i % 64, j % 64, k % 64), []).append(v * bsign[o])
        else:
            stray += v * v
    uni = non = 0
    for vals in groups.values():
        s = sum(vals)
        uni += s * s                                  # 64 × (Σ v)²/64
        non += 64 * sum(v * v for v in vals) - s * s  # 64 × Σ (v − 平均)²（無いブロックは 0）
    non += 64 * stray
    wa = sum(v * v for (i, j, k), v in a.items() if j % 8 in (4, 5))
    wb = sum(v * v for (i, j, k), v in b.items() if j % 8 in (4, 5))
    dw = abs(wa * tb - wb * ta)
    lg = c6.log2_int_sqrt
    with c6.mpmath.workprec(300):
        l2dw = float(c6.mpmath.log(c6.mpmath.mpf(dw), 2) - c6.mpmath.log(c6.mpmath.mpf(ta), 2) - c6.mpmath.log(c6.mpmath.mpf(tb), 2)) if dw else float("nan")
    return {"log2_diff": lg(tot, den), "log2_diff_uniform": lg(uni, den) - 3.0 if uni else float("nan"),
            "log2_diff_nonuniform": lg(non, den) - 3.0 if non else float("nan"),
            "log2_diff_bg_ch": lg(ech["bg"], den), "log2_diff_wave_ch": lg(ech["wave"], den), "log2_dw_wave": l2dw}


def fmt(v) -> str:
    return f"{v:.9e}" if isinstance(v, float) else str(v)


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init_bg = OUT / "inits" / "init_O8xG8xG8.tri2"
    init_pt = OUT / "inits" / "init_O8xG8xG8_h4wave_ratio2m2.tri2"
    nz0, _ = c6.make_init(init_bg)
    added = c9.make_wave_init(init_bg, init_pt)
    ref, jref = c9.build_refs(added)
    h4 = set(c9.H4)
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "init_bg_sha256": anti.sha256(init_bg), "init_pt_sha256": anti.sha256(init_pt), "init_nz_bg": nz0, "init_nz_wave": nz0 + len(added),
               "precs": list(PRECS), "steps": STEPS, "guard_bits": c6.GUARD, "limit_sec_per_engine_run": LIMIT_SEC}
    t0 = time.time()
    runs = {"wave_p512": (init_pt, 512), "wave_p1024": (init_pt, 1024), "bg_p1024": (init_bg, 1024)}
    summary["engine"] = {}
    for name, (init, prec) in runs.items():
        sec, rc = run_engine(init, OUT / name, prec)
        summary["engine"][name] = {"wall_sec": sec, "rc": rc}
        print(f"engine {name}: {sec}s rc={rc}", flush=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\t" + "\t".join(f"p{p}_{c}" for p in PRECS for c in PCOLS) + "\t" + "\t".join(DCOLS) + "\n")
    prev = None
    last = -1
    for t in range(STEPS + 1):
        paths = {n: OUT / n / "states" / f"state_tau_{t:06d}.tri2" for n in runs}
        if not all(p.exists() for p in paths.values()):
            break
        bsign = c8.block_signs(c6.load_signed(paths["bg_p1024"]))
        st = {p: c6.load_signed(paths[f"wave_p{p}"]) for p in PRECS}
        rs = {p: one_state(paths[f"wave_p{p}"], st[p], bsign, ref, jref, h4) for p in PRECS}
        d = precision_compare(st[512], st[1024], bsign)
        ok = prev is not None and not math.isnan(d["log2_diff"])
        d["diff_growth"] = 2.0 ** (d["log2_diff"] - prev) if ok else float("nan")
        prev = None if math.isnan(d["log2_diff"]) else d["log2_diff"]
        d["d_log2_wave_amp"] = rs[512]["log2_wave_amp"] - rs[1024]["log2_wave_amp"]
        d["d_log2_dB_bg"] = rs[512]["log2_dB_bg"] - rs[1024]["log2_dB_bg"]
        ps.write(f"{t}\t" + "\t".join(fmt(rs[p][c]) for p in PRECS for c in PCOLS) + "\t" + "\t".join(fmt(d[c]) for c in DCOLS) + "\n")
        ps.flush()
        if t % 25 == 0:
            print(f"[tau={t}] " + " ".join(f"p{p}: nz={rs[p]['nz']} bgPR={rs[p]['bg_pr_outer']:.6f} l2dB={rs[p]['log2_dB_bg']:.4f} l2wave={rs[p]['log2_wave_amp']:.4f}"
                                           for p in PRECS)
                  + f" | diff={d['log2_diff']:.3f} x{d['diff_growth']:.4f} uni={d['log2_diff_uniform']:.3f} non={d['log2_diff_nonuniform']:.3f}"
                  + f" dw={d['log2_dw_wave']:.2f} t={time.time() - t0:.0f}s", flush=True)
        if t % KEEP_EVERY != 0:
            for p in paths.values():
                p.unlink()
        last = t
    ps.close()
    summary.update({"status": "completed" if last == STEPS else f"stopped_last_tau{last}", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={summary['status']} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
