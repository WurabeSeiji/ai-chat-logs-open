#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""再開した走行と通しの走行で、同じ歩の状態ファイルが 16 進の何桁目まで一致するかを数える（2026-12-12）。
verify_resume_equiv_n64_20261212.py の出力を読むだけ。符号・指数が違うマスの数も数える。"""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "runs" / "verify_resume_equiv_n64_20261212"
LONG = HERE.parent / "bigexp_v0_1" / "runs" / "n64_bg_generation_states_to_tau5000_20261212" / "I1_prec512" / "states"


def body(p):
    d = {}
    for ln in p.read_text().splitlines():
        if ln and ln[0].isdigit():
            i, j, k, m, e = ln.split()
            d[(i, j, k)] = (m, e)
    return d


def compare(a, b):
    A, B = body(a), body(b)
    keys_same = set(A) == set(B)
    exp_diff = sign_diff = 0
    agree = []
    digits = []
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
        digits.append(max(len(ha), len(hb)))
    return {
        "cells": len(A), "same_cell_set": keys_same, "exponent_differs": exp_diff, "sign_differs": sign_diff,
        "hex_digits_written_max": max(digits), "agree_hex_digits_min": min(agree), "agree_hex_digits_max": max(agree),
        "agree_bits_min": 4 * min(agree),
    }


res = {
    "A_tau100_full_vs_resumed_from_50": compare(OUT / "A_full_100/states/state_tau_000100.tri2", OUT / "A_part2_from50/states/state_tau_000100.tri2"),
    "B_tau450_long_vs_resumed_from_400": compare(LONG / "state_tau_000450.tri2", OUT / "B_from_tau400_of_5000_run/states/state_tau_000450.tri2"),
    "B_tau500_long_vs_resumed_from_400": compare(LONG / "state_tau_000500.tri2", OUT / "B_from_tau400_of_5000_run/states/state_tau_000500.tri2"),
}
(OUT / "agreement_digits.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print(json.dumps(res, indent=1))
