#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8 だけで、ゼロの 384 マスの 1 つ (3,5,2) に欠陥を置くと内側の状態がどうなるかの確認（2026-12-09）。

作業 (f-1) の N = 64 走行で、外側は一様なまま全ブロックの内側の状態が変わったので、
それが N = 8（内側 1 段）だけで起きることかを確かめる。Claude Code（助手）の確認で、主任の指示には含まれない。
  初期値: O8 + ε_unif·E(0,1,0) + δ·E(3,5,2)。δ は 1/10000 と 1/640000（= 1/10000 の 64 分の 1）の 2 通り。
  1024 bit、τ = 300、毎歩保存。エンジンは無改変。
内側の区分（dom48, pureC8, other72, zero384）は作業 (e-2) と同じ（欠陥なしの N = 8・1024 bit・τ = 100）。
毎歩: nz、区分ごとの二乗和の割合、区分ごとの主成分（最大から 2^-20 以内）の個数、zero384 と pureC8 の最大の高さ（log2）。
出力: runs/n8_zero384_defect_check_20261209/
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n64_c3window_uniform_defect_tau300_p1024_20261209 as e2  # noqa: E402

nu = e2.nu
OUT = HERE / "runs" / "n8_zero384_defect_check_20261209"
DELTAS = {"delta_1e-4": "0.0001", "delta_1e-4_over_64": "0.0000015625"}
STEPS, PREC, DOM = 300, 1024, -20
CLASSES = ["dom48", "pureC8", "other72", "zero384"]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    eps = e2.runb.eps_unif_string()
    r100 = nu.read_log2(e2.REF / "state_tau_000100.tri2")
    m100 = max(r100.values())
    cls = {k: ("dom48" if v - m100 >= DOM else ("pureC8" if max(k) < 2 else "other72")) for k, v in r100.items()}
    summary = {"script": pathlib.Path(__file__).name, "eps_unif_str": eps, "defect_cell": [3, 5, 2], "runs": {}}
    for name, delta in DELTAS.items():
        rd = OUT / name
        if not (rd / "states" / f"state_tau_{STEPS:06d}.tri2").exists():
            rd.mkdir(parents=True, exist_ok=True)
            cmd = [str(e2.ENGINE), "--init", "O8", "--seed", f"0,1,0,{eps}", "--seed", f"3,5,2,{delta}", "--prec", str(PREC),
                   "--steps", str(STEPS), "--threads", "1", "--save-every", "1", "--out-dir", str(rd)]
            (rd / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
            subprocess.run(cmd, stdout=open(rd / "stdout.txt", "w"), stderr=open(rd / "stderr.txt", "w"), check=True)
        rows = {}
        with open(OUT / f"per_step_{name}.tsv", "w", encoding="utf-8", newline="\n") as f:
            f.write("tau\tnz\t" + "\t".join("w_" + c for c in CLASSES) + "\t" + "\t".join("n_dom_" + c for c in CLASSES) +
                    "\tzero384_de_max\tpureC8_de_max\n")
            for t in range(STEPS + 1):
                v = nu.read_log2(rd / "states" / f"state_tau_{t:06d}.tri2")
                g = max(v.values())
                w = dict.fromkeys(CLASSES, 0.0)
                n = dict.fromkeys(CLASSES, 0)
                mx = {"zero384": None, "pureC8": None}
                for k, lg in v.items():
                    c = cls.get(k, "zero384")
                    de = lg - g
                    if de > -400:
                        w[c] += 2.0 ** (2 * de)
                    if de >= DOM:
                        n[c] += 1
                    if c in mx and (mx[c] is None or de > mx[c]):
                        mx[c] = de
                tot = sum(w.values())
                f.write(f"{t}\t{len(v)}\t" + "\t".join(f"{w[c] / tot:.6g}" for c in CLASSES) + "\t" +
                        "\t".join(str(n[c]) for c in CLASSES) + f"\t{mx['zero384']}\t{mx['pureC8']}\n")
                if t % 50 == 0 or t in (10, 20, 26, 30, 40):
                    rows[str(t)] = {"nz": len(v), "w": {c: w[c] / tot for c in CLASSES}, "n_dom": dict(n),
                                    "zero384_de_max": mx["zero384"], "pureC8_de_max": mx["pureC8"]}
                    print(name, t, len(v), {c: round(w[c] / tot, 5) for c in CLASSES}, n, mx, flush=True)
        summary["runs"][name] = rows
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
