#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64：τ = 5000 の状態に種 (0,1,0) を足して、さらに 5000 歩（N = 8 と同じ組み合わせ）。2026-12-15

木原さんの指示（12/15）: 「N=64 の系で、おなじ組み合わせの実験を実行してください」
N = 8 の 2 系列（run_n8_add_seed_again_at_tau5000_all_combinations_20261215.py の 36 本、
run_n8_add_strong_seed_at_tau5000_strength_series_20261215.py の 20 本）と同じ組み合わせを N = 64 で走らせる。

背景（作り直さない・整えない。τ = 5000 の状態ファイルをそのまま読み込む）:
  noseed : runs/n8_n64_no_seed_tau5000_20261214/n64_no_seed（512 ビットでは τ = 1783 から 1 個だけが残った状態。
           N = 8 の種なしと違い、表のままではない。したがって N = 8 で行った「表に足して最初の走行を再現する」対照はここには無い）
  seed1  : ../bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512（種 1。8 個の塊が 64 個）
  seed2  : runs/n8_n64_same_form_series_tau5000_20261214/n64_form_of_n512_eps_1over640000（種 2。8 個の塊が 64 個）
足す種: 場所は (0,1,0) の 1 か所（N = 8 と同じ。区画ごとに入れる形と、全マスに入れる形は、この走行には含めない）。
  系列 again（36 本）: 背景 3 × ε 2（1/10000, 1/640000）× 大きさの取り方 3 × 符号 2
     unit: ε × 2^E（エンジンの保存単位）  maxcell: ε × いちばん大きいマスの絶対値  R: ε × R/64（τ = 0 では R = 64）
  系列 strong（20 本）: 背景 2（seed1, seed2）× 比 5（1/1000, 1/100, 1/10, 1, 10）× 符号 2。値 = 比 × いちばん大きいマスの絶対値
  申告: maxcell・R・strong は、種の値を作るときに背景の値との掛け算を 1 回入れる（状態は割らない・正規化しない）。
        R は 600 ビットに丸めた有理数（和には最大から 4096 ビット以内のマスだけ）。エンジンは 512 ビットに丸めて足す。
エンジン・Tri は変えない。乱数なし。512 ビット、10 スレッド、τ = 5000 → 10000、保存 89 歩、軌跡は毎歩。
途中で止まっても、終わった走行（run_done.json がある）は飛ばして続きから再開できる。

使い方: python3 run_n64_add_seed_at_tau5000_same_combinations_as_n8_20261215.py
出力: runs/n64_add_seed_at_tau5000_same_combinations_as_n8_20261215/<走行名>/（states/ は Git に入れない）、
      progress.txt、summary.json、seed_values.tsv
"""
import json
import subprocess
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
import run_n8_add_seed_again_at_tau5000_all_combinations_20261215 as A  # noqa: E402

OUT = A.HERE / "runs" / "n64_add_seed_at_tau5000_same_combinations_as_n8_20261215"
A.OUT = OUT
N = 64
BACKGROUNDS = {
    "noseed": A.R14N / "n64_no_seed",
    "seed1": A.HERE.parent / "bigexp_v0_1" / "runs" / "n64_bg_generation_states_to_tau5000_20261212" / "I1_prec512",
    "seed2": A.R14S / "n64_form_of_n512_eps_1over640000",
}
STRONG = {"1over1000": Fraction(1, 1000), "1over100": Fraction(1, 100), "1over10": Fraction(1, 10),
          "1": Fraction(1), "10": Fraction(10)}


def plan(scales):
    runs = []
    for bg in ("noseed", "seed1", "seed2"):
        sc = scales[bg]
        for en, eps in A.EPS.items():
            for scale in A.SCALES:
                factor = {"unit": Fraction(1), "maxcell": sc["largest_abs"], "R": sc["R_over_8"] * 8 / N}[scale]
                for sn, sg in A.SIGNS.items():
                    runs.append((f"again__bg_{bg}__eps_{en}__{scale}__{sn}", bg, sg * eps * factor,
                                 {"series": "again", "background": bg, "eps": en, "scale": scale, "sign": sn}))
    for bg in ("seed1", "seed2"):
        sc = scales[bg]
        for rn, ratio in STRONG.items():
            for sn, sg in A.SIGNS.items():
                runs.append((f"strong__bg_{bg}__ratio_{rn}__{sn}", bg, sg * ratio * sc["largest_abs"],
                             {"series": "strong", "background": bg, "ratio": rn, "sign": sn}))
    return runs


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": A.sha256(A.ENGINE),
           "N": N, "prec": A.PREC, "threads": A.THREADS, "steps": A.STEPS, "tau_start": A.TAU0, "save_steps": A.SAVE,
           "seed_cell": list(A.SEED_CELL), "backgrounds": {}, "runs": []}
    A.note(f"start: engine sha256={res['engine_sha256']}, save steps={len(A.SAVE)}")
    scales, srcs = {}, {}
    for bg, d in BACKGROUNDS.items():
        src = d / "states" / f"state_tau_{A.TAU0:06d}.tri2"
        sc = A.background_scales(src)
        scales[bg], srcs[bg] = sc, src
        res["backgrounds"][bg] = {
            "state_file": str(src.relative_to(A.HERE.parent)), "sha256": A.sha256(src), "cells": sc["cells_total"],
            "cells_in_R_sum": sc["cells_in_R_sum"], "largest_cell": list(sc["largest_cell"]),
            "largest_abs_stored_units": float(sc["largest_abs"]), "R_over_N_stored_units": float(sc["R_over_8"] * 8 / N)}
        A.note(f"background {bg}: cells={sc['cells_total']} in R sum={sc['cells_in_R_sum']} largest={sc['largest_cell']} "
               f"|largest|={float(sc['largest_abs']):.12f} R/64={float(sc['R_over_8'] * 8 / N):.12f} (stored units)")
    rows = ["run\tseed_value_stored_units_float\tseed_over_largest_cell\tseed_rational"]
    for name, bg, val, meta in plan(scales):
        d = OUT / name
        d.mkdir(parents=True, exist_ok=True)
        vs = f"{val.numerator}/{val.denominator}"
        ratio = float(abs(val) / scales[bg]["largest_abs"])
        rows.append(f"{name}\t{float(val):.17e}\t{ratio:.17e}\t{vs}")
        done = d / "run_done.json"
        if done.exists():
            res["runs"].append(json.loads(done.read_text(encoding="utf-8")))
            A.note(f"{name}: already done, skipped")
            continue
        args = [str(A.ENGINE), "--init-file", str(srcs[bg]), "--seed", f"0,1,0,{vs}", "--prec", str(A.PREC),
                "--steps", str(A.STEPS), "--threads", str(A.THREADS),
                "--save-steps", ",".join(map(str, A.SAVE)), "--out-dir", str(d)]
        (d / "run_args.json").write_text(json.dumps([a.replace(str(A.HERE.parent), "<unified_engine_v2>") for a in args],
                                                    ensure_ascii=False, indent=1), encoding="utf-8")
        t0 = time.time()
        with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
            rc = subprocess.run(args, stdout=so, stderr=se).returncode
        el = round(time.time() - t0, 1)
        if rc != 0:
            A.note(f"{name}: rc={rc}")
            raise SystemExit(f"engine failed for {name}")
        item = dict(meta, name=name, seed_value_stored_units=float(val), seed_over_largest_cell=ratio, elapsed_sec=el,
                    states_saved=len(list((d / "states").glob("state_tau_*.tri2"))),
                    trajectory_rows=sum(1 for _ in open(d / "trajectory.tsv")) - 1,
                    run_meta_path_replaced=A.sanitize_meta(d))
        done.write_text(json.dumps(item, ensure_ascii=False, indent=1), encoding="utf-8")
        res["runs"].append(item)
        A.note(f"{name}: rc=0 elapsed={el}s states={item['states_saved']} rows={item['trajectory_rows']}")
        (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
        (OUT / "seed_values.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / "seed_values.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    A.note(f"all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
