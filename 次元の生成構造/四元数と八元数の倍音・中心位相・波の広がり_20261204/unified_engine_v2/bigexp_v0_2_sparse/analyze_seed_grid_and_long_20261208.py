#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""run_n64_seed_grid_and_long_20261208.py の走行を分析する（2026-12-08）。

使い方：
  python3 analyze_seed_grid_and_long_20261208.py grid   … runs/n64_seed_grid_20261208（256 と 512 ビットを比べる）
  python3 analyze_seed_grid_and_long_20261208.py long   … runs/n64_seed_long_20261208（1024 と 2048 ビットを比べる）
各条件・各保存歩で analyze_n64_symmetry_breaking_seeds_20261208.analyze と同じ指標を出す（値の一致 value_agree_log2、
色を持つ成分の重み、P と同じ型の重み、外側の参加率、色の参加率、粒子的な成分の重み など）。
さらに、midC の 3 色の重みの片寄り（最大 − 最小）を出す。
条件ごとに「値が一致する範囲」＝ value_agree_log2 ≤ −40 が続く最後の歩 τ_valid を決め、その範囲の中で
  色を持つ成分の最大・最後の値、片寄りの最大・最後の値、外側の参加率の最小、粒子的な成分の最大・最後の値
をまとめる。範囲の外の値は使わない（記録はする）。
出力：<run dir>/analysis_series.tsv、analysis_summary.tsv、analysis.json
"""
import importlib.util
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sb", HERE / "analyze_n64_symmetry_breaking_seeds_20261208.py")
sb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sb)


def main():
    mode = sys.argv[1]
    if mode == "grid":
        run = HERE / "runs" / "n64_seed_grid_20261208"; pa, pb = 256, 512
    elif mode == "long":
        run = HERE / "runs" / "n64_seed_long_20261208"; pa, pb = 1024, 2048
    else:
        raise SystemExit("usage: grid | long")
    conds = sorted({p.name.rsplit("_p", 1)[0] for p in run.iterdir() if p.is_dir() and "_p" in p.name})
    res = {}
    series = []
    summary = []
    for c in conds:
        da = run / f"{c}_p{pa}" / "states"; db = run / f"{c}_p{pb}" / "states"
        if not da.exists() or not db.exists():
            continue
        rows = []
        for f in sorted(db.glob("state_tau_*.tri2")):
            g = da / f.name
            if not g.exists():
                continue
            tau = int(f.stem.split("_")[-1])
            try:
                r = sb.analyze(sb.load(f), sb.load(g))   # 高い精度を基準に、低い精度と比べる
            except ZeroDivisionError:
                # 2 精度で符号と大きさ（64 ビット以内）が一致する成分が 1 つもない歩（台の一致が崩れた歩）。
                # 値が一致する範囲の外なので、記録だけ残して τ_valid の判定ではそこで打ち切る（2026-12-09 追加）
                print("no common support:", c, tau, flush=True)
                rows.append({"cond": c, "tau": tau, "value_agree_log2": 0.0, "n_real": 0, "colored": None,
                             "Plike": None, "PR_out": None, "PR_color": None, "imbalance_log2": None,
                             "particle_like": None, "outerOther": None, "color_w": ""})
                continue
            w = r["color_weights_midC"]
            vals = [w[k] for k in sorted(w)] if w else []
            imb = (max(vals) - min(vals)) if vals else 0.0
            r["color_imbalance"] = imb
            res[f"{c}_tau{tau}"] = r
            row = {"cond": c, "tau": tau, "value_agree_log2": round(r["value_agree_log2"], 1), "n_real": r["n_real"],
                   "colored": r["colored_weight"], "Plike": r["inner_class"].get("Plike", 0.0),
                   "PR_out": round(r["PR_out_all"], 3), "PR_color": round(r["PR_color_midC"], 4),
                   "imbalance_log2": round(math.log2(imb), 1) if imb > 0 else None,
                   "particle_like": r["particle_like_weight(colored_and_outerOther)"],
                   "outerOther": r["outer_class"].get("outerOther", 0.0),
                   "color_w": "/".join(f"{w[k]:.3g}" for k in sorted(w)) if w else ""}
            rows.append(row)
        rows.sort(key=lambda x: x["tau"])
        series += rows
        valid = [x for x in rows if x["value_agree_log2"] <= -40]
        tau_valid = 0
        for x in rows:
            if x["value_agree_log2"] <= -40:
                tau_valid = x["tau"]
            else:
                break
        vv = [x for x in rows if x["tau"] <= tau_valid]
        if not vv:
            continue
        last = vv[-1]
        summary.append({
            "cond": c, "tau_valid": tau_valid,
            "colored_max": max(x["colored"] for x in vv), "colored_last": last["colored"],
            "Plike_last": last["Plike"],
            "imbalance_max_log2": max((x["imbalance_log2"] for x in vv if x["imbalance_log2"] is not None), default=None),
            "imbalance_last_log2": last["imbalance_log2"],
            "PR_color_last": last["PR_color"], "PR_out_min": min(x["PR_out"] for x in vv), "PR_out_last": last["PR_out"],
            "particle_like_max": max(x["particle_like"] for x in vv), "particle_like_last": last["particle_like"],
            "outerOther_last": last["outerOther"],
            "color_w_last(pairs 1,2,3)": last["color_w"],
        })
        print(summary[-1], flush=True)
    (run / "analysis.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    for fname, data in (("analysis_series.tsv", series), ("analysis_summary.tsv", summary)):
        if data:
            with open(run / fname, "w") as f:
                hdr = list(data[0].keys())
                f.write("\t".join(hdr) + "\n")
                for r in data:
                    f.write("\t".join(str(r[h]) for h in hdr) + "\n")


if __name__ == "__main__":
    main()
