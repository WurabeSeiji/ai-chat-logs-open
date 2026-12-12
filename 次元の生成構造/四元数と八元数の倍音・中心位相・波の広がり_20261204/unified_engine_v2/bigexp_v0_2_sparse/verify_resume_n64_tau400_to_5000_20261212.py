#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N=64 の 5,000 歩の走行（bigexp_v0_1、12/12）の τ=400 の保存状態から、疎表現エンジン v0_2 で 4,600 歩再開し、
通しの走行が保存していた τ=450〜5000 の各状態と、16 進の何桁目まで一致するかを数える（2026-12-12）。

目的：N=512 を τ=400 の保存状態から 5,000 歩まで延ばす前に、「再開」が「通し」と同じ結果になるかを N=64 で確かめる。
初期値は保存状態そのもの。乱数・正規化なし。
"""
import json
import pathlib
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "verify_resume_n64_tau400_to_5000_20261212"
LONG = HERE.parent / "bigexp_v0_1" / "runs" / "n64_bg_generation_states_to_tau5000_20261212" / "I1_prec512" / "states"
TAUS = list(range(450, 1001, 50)) + list(range(1250, 5001, 250))


def body(p):
    d = {}
    for ln in p.read_text().splitlines():
        if ln and ln[0].isdigit():
            i, j, k, m, e = ln.split()
            d[(i, j, k)] = (m, e)
    return d


def compare(a, b):
    A, B = body(a), body(b)
    exp_diff = sign_diff = 0
    agree = []
    for key in A:
        if key not in B:
            continue
        (ma, ea), (mb, eb) = A[key], B[key]
        if ea != eb or ma.split("@")[1] != mb.split("@")[1]:
            exp_diff += 1
            continue
        if ma.startswith("-") != mb.startswith("-"):
            sign_diff += 1
            continue
        ha = ma.lstrip("-")[2:].split("@")[0]
        hb = mb.lstrip("-")[2:].split("@")[0]
        n = 0
        while n < min(len(ha), len(hb)) and ha[n] == hb[n]:
            n += 1
        agree.append(n)
    return {
        "cells_long": len(A), "cells_resumed": len(B), "same_cell_set": set(A) == set(B),
        "exponent_differs": exp_diff, "sign_differs": sign_diff,
        "agree_hex_digits_min": min(agree) if agree else None, "agree_hex_digits_max": max(agree) if agree else None,
    }


def main():
    od = OUT / "run"
    if od.exists():
        shutil.rmtree(od)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    p = subprocess.run([str(ENGINE), "--init-file", str(LONG / "state_tau_000400.tri2"), "--prec", "512", "--threads", "10",
                        "--steps", "4600", "--save-steps", ",".join(map(str, TAUS)), "--out-dir", str(od)],
                       capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)
    rows = []
    for tau in TAUS:
        r = compare(LONG / f"state_tau_{tau:06d}.tri2", od / "states" / f"state_tau_{tau:06d}.tri2")
        r["tau"] = tau
        rows.append(r)
    res = {"elapsed_sec": round(time.time() - t0, 1), "per_tau": rows}
    (OUT / "summary.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    cols = ["tau", "cells_long", "cells_resumed", "same_cell_set", "exponent_differs", "sign_differs", "agree_hex_digits_min", "agree_hex_digits_max"]
    with open(OUT / "per_tau.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(open(OUT / "per_tau.tsv").read())
    print("elapsed_sec", res["elapsed_sec"])


if __name__ == "__main__":
    main()
