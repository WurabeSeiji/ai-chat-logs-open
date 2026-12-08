#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""疎表現エンジン v0_2 におけるチェックポイント再開（50歩＋50歩）と通し100歩の一致検証（N=64, 256bit）。"""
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
OUT = HERE / "runs" / "verify_resume_equiv_n64_20261209"


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(args: list[str], od: pathlib.Path) -> str:
    if od.exists():
        shutil.rmtree(od)
    p = subprocess.run([str(ENGINE)] + args + ["--out-dir", str(od)], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)
    return p.stdout.strip()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    full_dir = OUT / "full_100"
    p1_dir = OUT / "part1_50"
    p2_dir = OUT / "part2_50_to_100"

    run(["--init", "O8xO8", "--seed", "0,1,0,1/10000", "--prec", "256", "--steps", "100", "--threads", "10", "--save-steps", "50,100"], full_dir)
    run(["--init", "O8xO8", "--seed", "0,1,0,1/10000", "--prec", "256", "--steps", "50", "--threads", "10", "--save-steps", "50"], p1_dir)
    s50 = p1_dir / "states" / "state_tau_000050.tri2"
    run(["--init-file", str(s50), "--prec", "256", "--steps", "50", "--threads", "10", "--save-steps", "50"], p2_dir)

    f100 = full_dir / "states" / "state_tau_000100.tri2"
    r100 = p2_dir / "states" / "state_tau_000050.tri2"

    # Compare body lines (excluding TAU / E_DEC header lines which are relative to start of run)
    def body_hash(p: pathlib.Path) -> tuple[str, int]:
        lines = [ln for ln in p.read_text(encoding="utf-8").splitlines() if ln and ln[0].isdigit()]
        h = hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()
        return h, len(lines)

    h_full, n_full = body_hash(f100)
    h_res, n_res = body_hash(r100)
    res = {
        "full_100_nz": n_full,
        "resumed_50_plus_50_nz": n_res,
        "body_sha256_full": h_full,
        "body_sha256_resumed": h_res,
        "exact_match": (h_full == h_res and n_full == n_res),
    }
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
