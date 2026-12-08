#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""縮約写像（reduced_map_n64_psi_20261208.py long）の長い走行を、統計で読む（2026-12-09）。

2 精度（1024 ビット 100,000 歩、2048 ビット 20,000 歩）は τ = 670 で個々の値が離れる（compare モードで確認、
カオス的）。そのため τ > 670 では値どうしを比べず、区間ごとの分布（中央値・10%・90% 点・最小・最大）を比べる。
対象：位相の差 dphase0_log2、Ψ の大きさ psi_log2、源の 2 項の比 src_s0_over_s1、Ψ / 位相の差 の log2 比。
区間：[0,670)、その後 1,000 歩ごと（2,000 歩までは 670–1000, 1000–2000）、20,000 歩以降は 10,000 歩ごと。
さらに、各精度で中央値の τ に対する傾き（log2 / 1,000 歩、区間の中央値の最小 2 乗）を出す。
出力：runs/reduced_map_n64_psi_20261208/long_stats_20261209.tsv、long_stats_20261209.json
"""
import csv
import json
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "runs" / "reduced_map_n64_psi_20261208"
FILES = {"p1024": "long_series_p1024_s100000.tsv", "p2048": "long_series_p2048_s20000.tsv"}
EDGES = [0, 670, 1000, 2000] + list(range(3000, 20001, 1000)) + list(range(30000, 100001, 10000))


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def q(v, p):
    s = sorted(v)
    return s[min(len(s) - 1, int(p * (len(s) - 1) + 0.5))]


def main():
    rows = []
    slopes = {}
    for name, fn in FILES.items():
        with open(OUT / fn) as h:
            data = [r for r in csv.DictReader(h, delimiter="\t")]
        mids = []
        for lo, hi in zip(EDGES[:-1], EDGES[1:]):
            blk = [r for r in data if lo <= int(r["tau"]) < hi]
            if not blk:
                continue
            row = {"prec": name, "tau_lo": lo, "tau_hi": hi, "n": len(blk)}
            for key in ("dphase0_log2", "psi_log2", "src_s0_over_s1"):
                v = [fl(r[key]) for r in blk if fl(r[key]) is not None]
                if not v:
                    continue
                row[f"{key}_med"] = round(statistics.median(v), 6)
                row[f"{key}_p10"] = round(q(v, 0.1), 6)
                row[f"{key}_p90"] = round(q(v, 0.9), 6)
                row[f"{key}_min"] = round(min(v), 6)
                row[f"{key}_max"] = round(max(v), 6)
            v = [fl(r["psi_log2"]) - fl(r["dphase0_log2"]) for r in blk
                 if fl(r["psi_log2"]) is not None and fl(r["dphase0_log2"]) is not None]
            if v:
                row["psi_minus_dphase_log2_med"] = round(statistics.median(v), 4)
            rows.append(row)
            if lo >= 670 and "dphase0_log2_med" in row:
                mids.append(((lo + hi) / 2, row["dphase0_log2_med"], row["psi_log2_med"]))
        if len(mids) >= 2:
            def slope(i):
                xs = [m[0] for m in mids]; ys = [m[i] for m in mids]
                mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
                return 1000 * sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
            slopes[name] = {"dphase0_log2_per_1000": round(slope(1), 4), "psi_log2_per_1000": round(slope(2), 4),
                            "range": [mids[0][0], mids[-1][0]]}
        # 共通の範囲 (670, 20000) だけでの傾きも出す
        sub = [m for m in mids if m[0] < 20000]
        if len(sub) >= 2:
            xs = [m[0] for m in sub]; ys = [m[1] for m in sub]
            mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
            slopes[name]["dphase0_log2_per_1000_upto20000"] = round(
                1000 * sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs), 4)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(OUT / "long_stats_20261209.tsv", "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")
    (OUT / "long_stats_20261209.json").write_text(json.dumps({"blocks": rows, "slopes": slopes}, indent=1,
                                                             ensure_ascii=False), encoding="utf-8")
    for r in rows:
        print(r["prec"], r["tau_lo"], r["tau_hi"], "dphase med", r.get("dphase0_log2_med"),
              "[", r.get("dphase0_log2_p10"), r.get("dphase0_log2_p90"), "] psi med", r.get("psi_log2_med"),
              "ratio med", r.get("src_s0_over_s1_med"), "psi-dphase", r.get("psi_minus_dphase_log2_med"), flush=True)
    print(json.dumps(slopes, indent=1), flush=True)


if __name__ == "__main__":
    main()
