#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""種なし（I0）の走行で、成分の大きさがどこまで揃っているかを測る（2026-12-08）。

種なしでは、全成分の大きさが理論上は等しいまま進む（積表の対称性）。
しかし値は 6^(3^τ) 程度の巨大な数になり、有限の精度では丸めが入る。成分ごとに足す順番と符号が
違うので丸め方が違い、大きさにわずかなばらつきが生じる。そのばらつきを、精度と歩数ごとに測る。

各保存状態について：
  - 非零成分の仮数 m（16 進トークン、0.5 ≤ |m| < 1）と指数 e を厳密な有理数として読み、|m|·2^e の
    最大と最小を出す
  - 相対的なばらつき log2((max − min) / max)（ばらつきが 0 なら "exact"）
  - 符号の並びが初期状態と同じか（全部同じ・全部反転・混在）
対象：N = 8・64（bigexp_v0_1 の保存データ、読むだけ）と N = 512（runs/n512_background_20261208）
出力：runs/i0_rounding_spread_20261208/summary.json
"""
import json
import pathlib
from fractions import Fraction
import math

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "bigexp_v0_1" / "runs"
OUT = HERE / "runs" / "i0_rounding_spread_20261208"

RUNS = {
    "N8": OLD / "n8_control_bigexp_v0_1",
    "N8_100000": OLD / "n8_control_bigexp_100000",
    "N64": OLD / "n64_control_bigexp_500",
    "N512": HERE / "runs" / "n512_background_20261208",
}


def hex_mantissa(tok: str) -> Fraction:
    """'0.8a70...@0' 形式（GMP の 16 進、@ の後は 16 進の桁の指数）を厳密な有理数にする。"""
    neg = tok.startswith("-")
    t = tok.lstrip("-")
    body, _, ex = t.partition("@")
    ex = int(ex) if ex else 0
    ip, _, fp = body.partition(".")
    num = int((ip or "0") + fp, 16)
    val = Fraction(num, 16 ** len(fp)) * (Fraction(16) ** ex)
    return -val if neg else val


def load(path: pathlib.Path):
    vals = {}
    fmt = None
    with open(path) as f:
        for ln in f:
            s = ln.split()
            if not s:
                continue
            if s[0] == "FORMAT":
                fmt = s[1]
                continue
            if fmt is None:
                continue
            i, j, k = int(s[0]), int(s[1]), int(s[2])
            if fmt == "BIGEXP_HEX":
                vals[(i, j, k)] = (hex_mantissa(s[3]), int(s[4]))
            else:
                vals[(i, j, k)] = (Fraction(s[3]), 0)
    return vals


def analyze(path: pathlib.Path, init_signs: dict) -> dict:
    v = load(path)
    e0 = min(e for _, e in v.values())
    mags = [abs(m) * (2 ** (e - e0)) for m, e in v.values()]
    mx, mn = max(mags), min(mags)
    spread = mx - mn
    signs = {k: (1 if m > 0 else -1) for k, (m, _) in v.items()}
    same = sum(1 for k, s in signs.items() if init_signs.get(k) == s)
    opp = sum(1 for k, s in signs.items() if init_signs.get(k) == -s)
    return {
        "nz": len(v),
        "positions_equal_to_init": set(v) == set(init_signs),
        "distinct_magnitudes": len(set(mags)),
        "rel_spread_log2": "exact" if spread == 0 else round(math.log2(spread / mx), 2),
        "sign_same_as_init": same, "sign_opposite_to_init": opp,
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    for name, base in RUNS.items():
        for prec in ("256", "512"):
            rd = base / f"I0_prec{prec}" / "states"
            if not rd.exists():
                continue
            files = sorted(rd.glob("state_tau_*.tri2"))
            init = load(files[0])
            init_signs = {k: (1 if m > 0 else -1) for k, (m, _) in init.items()}
            for f in files:
                tau = int(f.stem.split("_")[-1])
                r = analyze(f, init_signs)
                res.setdefault(f"{name}_p{prec}", {})[tau] = r
                print(name, prec, tau, r, flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
