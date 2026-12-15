#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：落ち着いた 8 個の状態（τ = 5000）に、強い種を足して、さらに 5000 歩走らせる（種の強さの系列）。2026-12-15

木原さんの問い（12/15）: 「最後の 8 実数だけの状態はかなり安定なんですね、かなり強い種をおけばそれなりに発展は再現するのですか？」
同じ日の 36 本（run_n8_add_seed_again_at_tau5000_all_combinations_20261215.py）では、種が最大のマスの 1.8e-4 倍までで、
8 個の状態は動かなかった。ここでは種を強くしていく。

背景（作り直さない・整えない）: 12/14 の N = 8 種 1・種 2 の走行の τ = 5000 の状態（8 個が残った状態）。
足す種: 場所は最初と同じ (0,1,0) の 1 か所。値 = 符号 × 比 × （いちばん大きいマスの絶対値）。
  比 = 1/1000, 1/100, 1/10, 1, 10。符号 ＋ と −。背景 2 × 比 5 × 符号 2 = 20 本。
  申告: 種の値を作るときに背景の値との掛け算を 1 回入れる（状態は割らない・正規化しない）。エンジンは渡された有理数を
        512 ビットに丸めて (0,1,0) に足す（そこに残っている背景の値は最大より 10^43 ビットほど下で、和は種の値になる）。
エンジン・Tri は変えない。乱数なし。データ取得条件は同じ日の 36 本と同じ（512 ビット、τ = 5000 → 10000、保存 89 歩）。

使い方: python3 run_n8_add_strong_seed_at_tau5000_strength_series_20261215.py
出力: runs/n8_add_strong_seed_at_tau5000_strength_series_20261215/
  <走行名>/（エンジンの出力。states/ は Git に入れない）、progress.txt、summary.json、seed_values.tsv
"""
import json
import subprocess
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
import run_n8_add_seed_again_at_tau5000_all_combinations_20261215 as A  # noqa: E402

OUT = A.HERE / "runs" / "n8_add_strong_seed_at_tau5000_strength_series_20261215"
A.OUT = OUT                                   # note() の書き先
BGS = ("seed1", "seed2")
RATIOS = {"1over1000": Fraction(1, 1000), "1over100": Fraction(1, 100), "1over10": Fraction(1, 10),
          "1": Fraction(1), "10": Fraction(10)}
SIGNS = {"plus": 1, "minus": -1}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": A.sha256(A.ENGINE),
           "prec": A.PREC, "threads": A.THREADS, "steps": A.STEPS, "tau_start": A.TAU0, "save_steps": A.SAVE,
           "seed_cell": list(A.SEED_CELL), "backgrounds": {}, "runs": []}
    A.note(f"start: engine sha256={res['engine_sha256']}, save steps={len(A.SAVE)}")
    rows = ["run\tbackground\tratio\tsign\tseed_value_stored_units_float\tseed_over_largest_cell\tseed_rational"]
    for bg in BGS:
        src = A.BACKGROUNDS[bg] / "states" / f"state_tau_{A.TAU0:06d}.tri2"
        sc = A.background_scales(src)
        res["backgrounds"][bg] = {"state_file": str(src.relative_to(A.HERE)), "sha256": A.sha256(src),
                                  "largest_cell": list(sc["largest_cell"]),
                                  "largest_abs_stored_units": float(sc["largest_abs"])}
        for rn, ratio in RATIOS.items():
            for sn, sg in SIGNS.items():
                name = f"bg_{bg}__ratio_{rn}__{sn}"
                val = sg * ratio * sc["largest_abs"]
                val_str = f"{val.numerator}/{val.denominator}"
                d = OUT / name
                d.mkdir(parents=True, exist_ok=True)
                args = [str(A.ENGINE), "--init-file", str(src), "--seed", f"0,1,0,{val_str}", "--prec", str(A.PREC),
                        "--steps", str(A.STEPS), "--threads", str(A.THREADS),
                        "--save-steps", ",".join(map(str, A.SAVE)), "--out-dir", str(d)]
                (d / "run_args.json").write_text(
                    json.dumps([a.replace(str(A.HERE.parent), "<unified_engine_v2>") for a in args],
                               ensure_ascii=False, indent=1), encoding="utf-8")
                t0 = time.time()
                with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
                    rc = subprocess.run(args, stdout=so, stderr=se).returncode
                el = round(time.time() - t0, 1)
                if rc != 0:
                    A.note(f"{name}: rc={rc}")
                    raise SystemExit(f"engine failed for {name}")
                res["runs"].append({"name": name, "background": bg, "ratio": rn, "sign": sn,
                                    "seed_value_stored_units": float(val), "seed_over_largest_cell": float(ratio),
                                    "elapsed_sec": el,
                                    "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
                                    "trajectory_rows": sum(1 for _ in open(d / "trajectory.tsv")) - 1,
                                    "run_meta_path_replaced": A.sanitize_meta(d)})
                rows.append(f"{name}\t{bg}\t{rn}\t{sn}\t{float(val):.17e}\t{float(ratio):.17e}\t{val_str}")
                A.note(f"{name}: rc=0 elapsed={el}s")
                (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / "seed_values.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    A.note(f"all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
