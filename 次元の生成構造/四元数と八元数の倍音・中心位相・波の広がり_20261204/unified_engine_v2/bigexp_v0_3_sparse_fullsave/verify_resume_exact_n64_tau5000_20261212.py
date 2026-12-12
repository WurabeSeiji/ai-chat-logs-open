#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""保存で全ての桁を書き出す版のエンジン（bigexp_v0_3_sparse_fullsave）で、
「通し 5,000 歩」と「400 歩 ＋ τ=400 の保存状態から再開して 4,600 歩」が厳密に一致するかの確認（N=64、512 ビット、2026-12-12）。

  走行 A：O8xO8 ＋ 種 (0,1,0)=1/10000、通しで 5,000 歩。
  走行 B：同じ初期値で 400 歩。
  走行 C：走行 B の τ=400 の保存状態から 4,600 歩。
保存する歩は N=64 の 5,000 歩の走行（bigexp_v0_1、12/12）と同じ 89 個。
比べ方：
  (1) A と B（τ≦400 の 61 個）、A と C（τ≧400 の 29 個）を、保存ファイルの sha256 で丸ごと比べる。
  (2) trajectory.tsv の同じ歩の行を比べる。
  (3) 計算が旧版と変わっていないことの確認として、A の各状態を、bigexp_v0_1 の走行の同じ歩の状態と比べる。
      旧版のファイルは 16 進 129 桁まで（最後の桁は四捨五入される）なので、マスごとに
      「旧版の桁が、新版の桁の先頭と何桁一致するか」を数え、旧版の桁数との差（不足）を出す。
      不足 0 は全桁一致、不足 1 は最後の桁の丸めだけの違い。
乱数・正規化なし。
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_fullsave_engine"
OUT = HERE / "runs" / "verify_resume_exact_n64_tau5000_20261212"
OLD = HERE.parent / "bigexp_v0_1" / "runs" / "n64_bg_generation_states_to_tau5000_20261212" / "I1_prec512" / "states"
SEED = ["--init", "O8xO8", "--seed", "0,1,0,1/10000"]
COMMON = ["--prec", "512", "--threads", "10"]


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def st(d: pathlib.Path, tau: int) -> pathlib.Path:
    return d / "states" / f"state_tau_{tau:06d}.tri2"


def run(args: list[str], od: pathlib.Path) -> float:
    if od.exists():
        shutil.rmtree(od)
    t0 = time.time()
    p = subprocess.run([str(ENGINE)] + args + COMMON + ["--out-dir", str(od)], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)
    return round(time.time() - t0, 1)


def body(p: pathlib.Path) -> dict:
    d = {}
    for ln in p.read_text().splitlines():
        if ln and ln[0].isdigit():
            i, j, k, m, e = ln.split()
            d[(i, j, k)] = (m, e)
    return d


def traj(d: pathlib.Path) -> dict:
    rows = {}
    for ln in (d / "trajectory.tsv").read_text().splitlines():
        c = ln.split("\t")
        if c and c[0].isdigit():
            rows[int(c[0])] = ln
    return rows


def old_vs_new(old: pathlib.Path, new: pathlib.Path) -> dict:
    A, B = body(old), body(new)
    exp_diff = sign_diff = 0
    agree, old_len, new_len, short = [], [], [], []
    for key, (ma, ea) in A.items():
        mb, eb = B[key]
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
        old_len.append(len(ha))
        short.append(len(ha) - n)
        new_len.append(len(hb))
    return {"same_cell_set": set(A) == set(B), "exponent_differs": exp_diff, "sign_differs": sign_diff,
            "agree_hex_digits_min": min(agree),
            "cells_all_old_digits_agree": sum(1 for x in short if x == 0),
            "cells_only_last_digit_differs": sum(1 for x in short if x == 1),
            "cells_more_than_last_digit_differs": sum(1 for x in short if x > 1),
            "old_hex_digits_max": max(old_len),
            "new_hex_digits_min": min(new_len), "new_hex_digits_max": max(new_len)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    taus = sorted(int(p.name[10:16]) for p in OLD.glob("state_tau_*.tri2"))
    lo = [t for t in taus if t <= 400]
    hi = [t for t in taus if t >= 400]
    a, b, c = OUT / "A_full_5000", OUT / "B_first_400", OUT / "C_resumed_from_400"
    res: dict = {"saved_steps": len(taus), "steps_le_400": len(lo), "steps_ge_400": len(hi)}
    res["sec_A"] = run(SEED + ["--steps", "5000", "--save-steps", ",".join(map(str, taus))], a)
    res["sec_B"] = run(SEED + ["--steps", "400", "--save-steps", ",".join(map(str, lo))], b)
    res["sec_C"] = run(["--init-file", str(st(b, 400)), "--steps", "4600", "--save-steps", ",".join(map(str, hi))], c)

    ab = {t: sha256(st(a, t)) == sha256(st(b, t)) for t in lo}
    ac = {t: sha256(st(a, t)) == sha256(st(c, t)) for t in hi}
    res["A_vs_B_states_identical"] = f"{sum(ab.values())}/{len(ab)}"
    res["A_vs_C_states_identical"] = f"{sum(ac.values())}/{len(ac)}"
    res["A_vs_C_first_mismatch_tau"] = next((t for t in hi if not ac[t]), None)
    res["sha256_tau5000_A"] = sha256(st(a, 5000))
    res["sha256_tau5000_C"] = sha256(st(c, 5000))

    ta, tb, tc = traj(a), traj(b), traj(c)
    res["trajectory_A_vs_B_rows_identical"] = f"{sum(ta[t] == tb[t] for t in tb)}/{len(tb)}"
    res["trajectory_A_vs_C_rows_identical"] = f"{sum(ta[t] == tc[t] for t in tc)}/{len(tc)}"

    rows = []
    for t in taus:
        r = old_vs_new(OLD / f"state_tau_{t:06d}.tri2", st(a, t))
        r["tau"] = t
        rows.append(r)
    res["old_engine_vs_A"] = {
        "steps": len(rows),
        "all_same_cell_set": all(r["same_cell_set"] for r in rows),
        "exponent_differs_total": sum(r["exponent_differs"] for r in rows),
        "sign_differs_total": sum(r["sign_differs"] for r in rows),
        "cells_all_old_digits_agree": sum(r["cells_all_old_digits_agree"] for r in rows),
        "cells_only_last_digit_differs": sum(r["cells_only_last_digit_differs"] for r in rows),
        "cells_more_than_last_digit_differs": sum(r["cells_more_than_last_digit_differs"] for r in rows),
        "old_hex_digits_max": max(r["old_hex_digits_max"] for r in rows),
        "new_hex_digits_min": min(r["new_hex_digits_min"] for r in rows),
        "new_hex_digits_max": max(r["new_hex_digits_max"] for r in rows),
    }
    (OUT / "old_engine_vs_A_per_tau.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
