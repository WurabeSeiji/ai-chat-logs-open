#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N=512 の τ=5000 走行の段 1（τ=0〜400、v0_3 エンジン）を、12/10 の走行（v0_2 エンジン、同じ初期値）と照合する（2026-12-12）。

v0_2 の保存は 16 進 129 桁まで（最後の桁は四捨五入）なので、ファイルは一致しない。マスごとに
  値のあるマスの集合、符号、指数が同じか、
  v0_2 の桁が v0_3 の桁の先頭と何桁一致するか（不足 0 ＝ 全桁一致、不足 1 ＝ 最後の桁の丸めだけ）
を数える。計算が変わっていなければ、不足 2 以上のマスは 0 のはず。
--wait を付けると、段 1 の終了（summary.json に sec_stage1 が入る）を待ってから始める。
出力：runs/n512_uniform_thin_seed_tau5000_20261212/stage1_vs_20261210_run.tsv、stage1_vs_20261210_run.json
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "runs" / "n512_uniform_thin_seed_tau5000_20261212"
NEW = OUT / "stage1_tau0_to_400" / "states"
OLD = HERE.parent / "bigexp_v0_2_sparse" / "runs" / "n512_uniform_thin_seed_tau400_20261210" / "run_p512" / "states"


def body(p):
    d = {}
    with open(p) as f:
        for ln in f:
            if ln and ln[0].isdigit():
                i, j, k, m, e = ln.split()
                d[(int(i) * 512 + int(j)) * 512 + int(k)] = (m, e)
    return d


def compare(old, new):
    A, B = body(old), body(new)
    r = {"cells_old": len(A), "cells_new": len(B), "same_cell_set": A.keys() == B.keys(),
         "exponent_differs": 0, "sign_differs": 0, "all_old_digits_agree": 0, "only_last_digit_differs": 0,
         "more_than_last_digit_differs": 0, "new_hex_digits_max": 0}
    for key, (ma, ea) in A.items():
        if key not in B:
            continue
        mb, eb = B[key]
        if ea != eb or ma.split("@")[1] != mb.split("@")[1]:
            r["exponent_differs"] += 1
            continue
        if ma.startswith("-") != mb.startswith("-"):
            r["sign_differs"] += 1
            continue
        ha = ma.lstrip("-")[2:].split("@")[0]
        hb = mb.lstrip("-")[2:].split("@")[0]
        n = 0
        while n < min(len(ha), len(hb)) and ha[n] == hb[n]:
            n += 1
        short = len(ha) - n
        r["all_old_digits_agree" if short == 0 else ("only_last_digit_differs" if short == 1 else "more_than_last_digit_differs")] += 1
        if len(hb) > r["new_hex_digits_max"]:
            r["new_hex_digits_max"] = len(hb)
    return r


def main():
    if "--wait" in sys.argv:
        while True:
            s = OUT / "summary.json"
            if s.exists() and "sec_stage1" in json.loads(s.read_text()):
                break
            time.sleep(60)
    taus = sorted(int(p.name[10:16]) for p in OLD.glob("state_tau_*.tri2"))
    rows = []
    cols = ["tau", "cells_old", "cells_new", "same_cell_set", "exponent_differs", "sign_differs", "all_old_digits_agree",
            "only_last_digit_differs", "more_than_last_digit_differs", "new_hex_digits_max"]
    with open(OUT / "stage1_vs_20261210_run.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for t in taus:
            r = compare(OLD / f"state_tau_{t:06d}.tri2", NEW / f"state_tau_{t:06d}.tri2")
            r["tau"] = t
            rows.append(r)
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
            f.flush()
    tot = {"steps": len(rows), "all_same_cell_set": all(r["same_cell_set"] for r in rows)}
    for c in cols[4:9]:
        tot[c + "_total"] = sum(r[c] for r in rows)
    tot["new_hex_digits_max"] = max(r["new_hex_digits_max"] for r in rows)
    (OUT / "stage1_vs_20261210_run.json").write_text(json.dumps(tot, indent=1), encoding="utf-8")
    print(json.dumps(tot, indent=1))


if __name__ == "__main__":
    main()
