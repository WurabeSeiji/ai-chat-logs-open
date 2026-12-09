#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の作業 (b) の走行について、外側・中間の非一様度と丸めの残りの大きさを読む（2026-12-09）。

主任（Web の Gemini 4 Neon）の追加指示による。入力は
runs/n512_c3window_uniform_defect_tau100_20261209/B1_p256/states/ の 10 歩ごとの状態（τ = 0,10,...,100）。

比較の基準（参照）:
  同じ ε_unif を N = 8 の O8 + ε_unif·E(0,1,0) に与え（欠陥なし）、同じ 256 bit で τ = 100 まで走らせた状態。
  欠陥が無ければ N = 512 の各ブロックはこの N = 8 の状態の定数倍になる（積の形）。
  内側のマス (a1,a2,a3) の分類はこの参照で行う:
    dom48   : 参照の τ = 100 で主成分（最大の 2 進指数から 20 以内）の 48 マス
    pureC8  : 添字がすべて {0,1} の 8 マス
    other72 : 残りの 72 マス（参照では厳密にはゼロで、丸めの残りしか無いマスを含む）

読むもの（各 τ）:
  ブロック = 外側 (A1,A2,A3) と中間 (P1,P2,P3) の組。O8 の台 64 × 64 = 4096 個。
  (1) 非一様度: 内側のマスごとに、4096 ブロックでの |T| の log2 の最大・最小・中央値をとり、
        spread = log2(最大/最小)、
        block0_vs_median = log2(|T| の欠陥ブロック (A=(0,0,0), P=(0,0,0)) / 4096 ブロックの中央値)
      を出す。dom48 の 48 マスについての最大値・中央値を nonuniformity.tsv に書く。
  (2) 丸めの残り: 内側のマスごとに、N = 512 での最大（全ブロック）の de と、参照 N = 8 の de を
      inner_levels.tsv に並べる（de = そのマスの log2|T| − その τ の全成分の最大の log2|T|）。
      other72 についての最大値を nonuniformity.tsv にも書く。
      注意: N = 512 には欠陥があるので、other72 のマスの値は丸めの残りだけでなく、
      欠陥が作った本物の成分も含む。両者はこの読みでは分けられない。
  (3) どのブロックに集まったか: 外側のマス・中間のマスごとの二乗和の割合の上位 8 個と参加率を
      block_weights.tsv に書く（主成分に限らず全成分。二乗和は倍精度で計算）。

|T| の log2 は、16 進の仮数の先頭 13 桁と 2 進指数から倍精度で計算する（相対 1e-15 程度の粗さ）。
出力: runs/n512_c3window_uniform_defect_tau100_20261209/nonuniformity/
"""
from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n512_c3window_uniform_defect_tau100_20261209 as runb  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
RUN = runb.OUT
OUT = RUN / "nonuniformity"
TAUS = list(range(0, 101, 10))
DOM = -20


def log2_abs(tok: str, e: int) -> float:
    body = tok[1:] if tok.startswith("-") else tok
    mant, exp16 = body.split("@")
    digits = mant[2:] if mant.startswith("0.") else mant.replace(".", "")
    d = digits[:13]
    return math.log2(int(d, 16)) - 4 * len(d) + 4 * int(exp16) + e


def read_log2(path: pathlib.Path) -> dict:
    out = {}
    with open(path, "r", encoding="utf-8") as f:
        in_body = False
        for line in f:
            if not in_body:
                if line.startswith("FORMAT"):
                    in_body = True
                continue
            p = line.split()
            if len(p) < 5 or p[3] == "0":
                continue
            out[(int(p[0]), int(p[1]), int(p[2]))] = log2_abs(p[3], int(p[4]))
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    eps = runb.eps_unif_string()
    ref_dir = OUT / "n8_reference"
    if not (ref_dir / "states" / "state_tau_000100.tri2").exists():
        ref_dir.mkdir(parents=True, exist_ok=True)
        cmd = [str(ENGINE), "--init", "O8", "--seed", f"0,1,0,{eps}", "--prec", str(runb.PREC), "--steps", "100",
               "--threads", "1", "--save-steps", ",".join(map(str, TAUS)), "--out-dir", str(ref_dir)]
        (ref_dir / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
        subprocess.run(cmd, stdout=open(ref_dir / "stdout.txt", "w"), stderr=open(ref_dir / "stderr.txt", "w"), check=True)

    ref = {t: read_log2(ref_dir / "states" / f"state_tau_{t:06d}.tri2") for t in TAUS}
    r100 = ref[100]
    m100 = max(r100.values())
    dom48 = sorted(k for k, v in r100.items() if v - m100 >= DOM)
    pureC = sorted(k for k in r100 if max(k) < 2)
    other = sorted(k for k in r100 if k not in dom48 and k not in pureC)
    cls = {k: "dom48" for k in dom48}
    cls.update({k: "pureC8" for k in pureC})
    cls.update({k: "other72" for k in other})

    o8 = sorted(runb.anti.O8_DICT.keys())
    oidx = {k: n for n, k in enumerate(o8)}

    f_non = open(OUT / "nonuniformity.tsv", "w", encoding="utf-8", newline="\n")
    f_non.write("tau\tn_inner_cells\tdom48_spread_max\tdom48_spread_median\tdom48_block0_vs_median_maxabs\t"
                "dom48_block0_vs_median_median\tdom48_de_max\tdom48_de_min_over_blocks\tpureC8_de_max\tother72_de_max\t"
                "ref_n8_pureC8_de_max\tref_n8_other72_de_max\touter_pr\tmid_pr\n")
    f_lev = open(OUT / "inner_levels.tsv", "w", encoding="utf-8", newline="\n")
    f_lev.write("tau\ta1\ta2\ta3\tclass\tref_n8_de\tn512_de_max\tn512_de_median\tn512_de_min\tspread\tblock0_vs_median\tn_blocks\n")
    f_blk = open(OUT / "block_weights.tsv", "w", encoding="utf-8", newline="\n")
    f_blk.write("tau\tlevel\trank\tcell\tfraction\tparticipation_ratio\n")
    summary = {"script": pathlib.Path(__file__).name, "eps_unif_str": eps, "dom_threshold": DOM,
               "n_dom48": len(dom48), "n_pureC8": len(pureC), "n_other72": len(other), "per_tau": {}}

    for t in TAUS:
        v = read_log2(RUN / "B1_p256" / "states" / f"state_tau_{t:06d}.tri2")
        gmax = max(v.values())
        rmax = max(ref[t].values())
        arr = {}
        w_out = np.zeros(64)
        w_mid = np.zeros(64)
        for (i, j, k), lg in v.items():
            ok = (i // 64, j // 64, k // 64)
            mk = ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8)
            ik = (i % 8, j % 8, k % 8)
            a = arr.get(ik)
            if a is None:
                a = arr[ik] = np.full(4096, np.nan)
            a[oidx[ok] * 64 + oidx[mk]] = lg
            if lg - gmax > -400:
                w = 2.0 ** (2 * (lg - gmax))
                w_out[oidx[ok]] += w
                w_mid[oidx[mk]] += w
        b0 = oidx[(0, 0, 0)] * 64 + oidx[(0, 0, 0)]
        rows = {}
        for ik, a in sorted(arr.items()):
            n = int(np.count_nonzero(~np.isnan(a)))
            mx, mn, md = float(np.nanmax(a)), float(np.nanmin(a)), float(np.nanmedian(a))
            rde = ref[t].get(ik)
            rows[ik] = {"de_max": mx - gmax, "de_med": md - gmax, "de_min": mn - gmax, "spread": mx - mn,
                        "b0": (float(a[b0]) - md) if not np.isnan(a[b0]) else None, "n": n,
                        "ref": None if rde is None else rde - rmax}
            r = rows[ik]
            f_lev.write(f"{t}\t{ik[0]}\t{ik[1]}\t{ik[2]}\t{cls.get(ik, 'not_in_ref')}\t"
                        f"{'' if r['ref'] is None else format(r['ref'], '.3f')}\t{r['de_max']:.3f}\t{r['de_med']:.3f}\t"
                        f"{r['de_min']:.3f}\t{r['spread']:.6g}\t{'' if r['b0'] is None else format(r['b0'], '.6g')}\t{n}\n")

        def sel(c):
            return [rows[k] for k in rows if cls.get(k) == c]

        d = sel("dom48")
        pc = sel("pureC8")
        ot = sel("other72")
        refpc = [ref[t][k] - rmax for k in pureC if k in ref[t]]
        refot = [ref[t][k] - rmax for k in other if k in ref[t]]

        def pr(w):
            s1, s2 = w.sum(), (w * w).sum()
            return float(s1 * s1 / s2) if s2 > 0 else 0.0

        rec = {
            "n_inner_cells": len(rows),
            "dom48_spread_max": max(x["spread"] for x in d) if d else None,
            "dom48_spread_median": float(np.median([x["spread"] for x in d])) if d else None,
            "dom48_block0_vs_median_maxabs": max(abs(x["b0"]) for x in d if x["b0"] is not None) if d else None,
            "dom48_block0_vs_median_median": float(np.median([x["b0"] for x in d if x["b0"] is not None])) if d else None,
            "dom48_de_max": max(x["de_max"] for x in d) if d else None,
            "dom48_de_min_over_blocks": min(x["de_min"] for x in d) if d else None,
            "pureC8_de_max": max(x["de_max"] for x in pc) if pc else None,
            "other72_de_max": max(x["de_max"] for x in ot) if ot else None,
            "ref_n8_pureC8_de_max": max(refpc) if refpc else None,
            "ref_n8_other72_de_max": max(refot) if refot else None,
            "outer_pr": pr(w_out), "mid_pr": pr(w_mid),
        }
        summary["per_tau"][str(t)] = rec

        def fm(x):
            return "" if x is None else format(x, ".6g")

        f_non.write(f"{t}\t{rec['n_inner_cells']}\t" + "\t".join(fm(rec[k]) for k in (
            "dom48_spread_max", "dom48_spread_median", "dom48_block0_vs_median_maxabs", "dom48_block0_vs_median_median",
            "dom48_de_max", "dom48_de_min_over_blocks", "pureC8_de_max", "other72_de_max",
            "ref_n8_pureC8_de_max", "ref_n8_other72_de_max", "outer_pr", "mid_pr")) + "\n")
        for name, w in (("outer", w_out), ("mid", w_mid)):
            fr = w / w.sum()
            for rank, n in enumerate(np.argsort(-fr)[:8], 1):
                f_blk.write(f"{t}\t{name}\t{rank}\t{o8[n]}\t{fr[n]:.6g}\t{pr(w):.6f}\n")
        print(f"tau={t:3d} dom48 spread max={fm(rec['dom48_spread_max'])} med={fm(rec['dom48_spread_median'])} "
              f"block0 maxabs={fm(rec['dom48_block0_vs_median_maxabs'])} other72 de_max={fm(rec['other72_de_max'])} "
              f"(ref {fm(rec['ref_n8_other72_de_max'])}) pureC de_max={fm(rec['pureC8_de_max'])} (ref {fm(rec['ref_n8_pureC8_de_max'])}) "
              f"pr out={rec['outer_pr']:.3f} mid={rec['mid_pr']:.3f}", flush=True)
    for f in (f_non, f_lev, f_blk):
        f.close()
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
