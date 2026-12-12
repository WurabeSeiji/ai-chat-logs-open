#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""疎表現エンジン v0_2 で、保存した状態から再開した走行が、通しの走行とビット単位で一致するかの確認（N=64、512 ビット）。

12/9 の確認（verify_resume_equiv_n64_20261209.py）は「一致しない」としたが、再開側で読んでいたファイルが
state_tau_000050.tri2 だった。エンジンは読み込んだファイルの TAU から数え続けるので、これは再開の出発点
（τ=50 の状態）を書き直したもので、τ=100 の状態ではない。ここでは再開側の τ=100 のファイルと比べ直す。

  確認 A：通し 100 歩 と 50 歩 ＋（τ=50 の保存状態から 50 歩）。τ=100 のファイルを丸ごと比べる。
  確認 B：N=64 の 5,000 歩の走行（bigexp_v0_1、12/12）の τ=400 の保存状態から 100 歩再開し、
          その走行が保存していた τ=450、500 の状態と比べる。
初期値は O8xO8 ＋ 種 (0,1,0)=1/10000。乱数・正規化なし。
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "verify_resume_equiv_n64_20261212"
LONG = HERE.parent / "bigexp_v0_1" / "runs" / "n64_bg_generation_states_to_tau5000_20261212" / "I1_prec512" / "states"
COMMON = ["--prec", "512", "--threads", "10"]


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(args: list[str], od: pathlib.Path) -> None:
    if od.exists():
        shutil.rmtree(od)
    p = subprocess.run([str(ENGINE)] + args + COMMON + ["--out-dir", str(od)], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)


def st(d: pathlib.Path, tau: int) -> pathlib.Path:
    return d / "states" / f"state_tau_{tau:06d}.tri2"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    res: dict = {}

    full, p1, p2 = OUT / "A_full_100", OUT / "A_part1_50", OUT / "A_part2_from50"
    seed = ["--init", "O8xO8", "--seed", "0,1,0,1/10000"]
    run(seed + ["--steps", "100", "--save-steps", "50,100"], full)
    run(seed + ["--steps", "50", "--save-steps", "50"], p1)
    run(["--init-file", str(st(p1, 50)), "--steps", "50", "--save-steps", "50,100"], p2)
    res["A"] = {
        "files_in_resumed_run": sorted(x.name for x in (p2 / "states").iterdir()),
        "tau50_full_vs_part1": sha256(st(full, 50)) == sha256(st(p1, 50)),
        "tau50_part1_vs_resaved_start": sha256(st(p1, 50)) == sha256(st(p2, 50)),
        "tau100_sha256_full": sha256(st(full, 100)),
        "tau100_sha256_resumed": sha256(st(p2, 100)),
        "tau100_exact_match": sha256(st(full, 100)) == sha256(st(p2, 100)),
    }

    b = OUT / "B_from_tau400_of_5000_run"
    run(["--init-file", str(st(LONG.parent, 400)), "--steps", "100", "--save-steps", "450,500"], b)
    res["B"] = {
        "source_state": str(st(LONG.parent, 400).relative_to(HERE.parent)),
        "tau450_exact_match": sha256(st(b, 450)) == sha256(st(LONG.parent, 450)),
        "tau500_exact_match": sha256(st(b, 500)) == sha256(st(LONG.parent, 500)),
    }
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
