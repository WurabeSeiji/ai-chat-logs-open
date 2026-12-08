#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""run_n64_symmetry_breaking_seeds の分析結果（analysis.json）から、midC（ℂ が真ん中の脚、端の 2 本が同じ色）の
3 つの色の重みの片寄り（最大 − 最小）を、条件 C8・C4・base の各歩について出す（2026-12-08）。
色の種が小さい（C8）ときに、組み替わりの後も片寄りが育つかを見るため。2 精度の値が一致する範囲（τ ≤ 150）だけ。
出力：runs/n64_symmetry_breaking_seeds_20261208/color_imbalance.json と color_imbalance.txt
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
RUN = HERE / "runs" / "n64_symmetry_breaking_seeds_20261208"


def main():
    a = json.loads((RUN / "analysis.json").read_text(encoding="utf-8"))
    out = {}
    lines = []
    for c in ("C8", "C4", "base"):
        for t in (5, 10, 20, 30, 36, 45, 60, 100, 150):
            r = a.get(f"{c}_tau{t}")
            if not r:
                continue
            w = r["color_weights_midC"]
            vals = [w[k] for k in sorted(w)]
            dev = max(vals) - min(vals)
            rec = {"midC_color_weights": vals, "imbalance_log2": round(math.log2(dev), 1) if dev > 0 else None,
                   "colored_weight": r["colored_weight"], "value_agree_log2": r["value_agree_log2"]}
            out[f"{c}_tau{t}"] = rec
            lines.append(f"{c}\t{t}\t" + "\t".join(f"{v:.12f}" for v in vals) +
                         f"\t{rec['imbalance_log2']}\t{rec['colored_weight']:.3e}\t{rec['value_agree_log2']:.1f}")
    (RUN / "color_imbalance.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    txt = "cond\ttau\tw_color1\tw_color2\tw_color3\timbalance_log2\tcolored_weight\tvalue_agree_log2\n" + "\n".join(lines)
    (RUN / "color_imbalance.txt").write_text(txt + "\n", encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
