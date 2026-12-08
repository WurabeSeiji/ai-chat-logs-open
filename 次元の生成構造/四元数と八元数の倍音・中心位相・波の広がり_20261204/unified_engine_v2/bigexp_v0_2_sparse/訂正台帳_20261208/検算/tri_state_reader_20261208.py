#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""訂正台帳（2026-12-08）の検算で共通に使う、保存済み状態ファイル（.tri2）と走行記録（trajectory.tsv）の読み取り。

- 状態ファイルは BIGEXP_HEX（値 = 16 進の仮数 × 16^ex × 2^e）と DEC（10 進）の 2 つの書式を読む。
- 値は「その状態の最大の |値| で割った相対値」として倍精度に直す（相対 2^-1100 より小さい成分は 0 とする）。
  各状態を自分の最大で割ってから比べる、という比べ方（分析 truerel と同じ考え方）のための読み取り。
- 新しい走行はしない。読むだけ。乱数は使わない。
"""
import math
import pathlib

import numpy as np


def _hex_log2(tok: str, e2: int):
    """GMP の 16 進トークン '[-]0.<hex>@<ex>' と 2 進の指数 e2 から (符号, 仮数の float, 整数の 2 進指数) を返す。
    値 = 符号 × 仮数 × 2^(整数の 2 進指数)、仮数は [1/16, 1)。"""
    neg = tok.startswith("-")
    body, _, ex = tok.lstrip("-").partition("@")
    ex = int(ex) if ex else 0
    ip, _, fp = body.partition(".")
    if ip not in ("", "0"):
        # 整数部がある書式（念のため）：整数部を小数部の前に足して桁位置をずらす
        fp = ip + fp
        ex += len(ip)
    lead = fp[:15] if fp else "0"
    m = int(lead, 16) / 16 ** len(lead)
    return (-1 if neg else 1), m, 4 * ex + e2


def load_state(path):
    """状態ファイルを読む。返り値：dict(meta=..., ent={(i,j,k): (sign, mant, exp2)})。DEC 書式は exp2=0, mant=|値|。"""
    path = pathlib.Path(path)
    meta = {}
    ent = {}
    fmt = None
    with open(path) as f:
        for ln in f:
            s = ln.split()
            if not s:
                continue
            if s[0] == "#":
                continue
            if fmt is None:
                if s[0] == "FORMAT":
                    fmt = s[1]
                else:
                    meta[s[0]] = s[1] if len(s) > 1 else ""
                continue
            idx = (int(s[0]), int(s[1]), int(s[2]))
            if fmt == "DEC":
                v = float(s[3])
                if v == 0.0:
                    continue
                ent[idx] = (1 if v > 0 else -1, abs(v), 0)
            else:
                sg, m, e = _hex_log2(s[3], int(s[4]))
                if m == 0.0:
                    continue
                ent[idx] = (sg, m, e)
    meta["FORMAT"] = fmt
    return {"meta": meta, "ent": ent, "path": str(path)}


def log2abs(rec):
    sg, m, e = rec
    return math.log2(m) + e


def rel_values(st):
    """各成分を状態の最大の |値| で割った相対値（float）。相対 2^-1100 より小さい成分は 0。"""
    ent = st["ent"]
    lmax = max(log2abs(r) for r in ent.values())
    out = {}
    for k, r in ent.items():
        sg, m, e = r
        d = math.log2(m) + e - lmax
        if d < -1100:
            out[k] = 0.0
        else:
            out[k] = sg * 2.0 ** d
    return out


def dense(st, N=None):
    """相対値を密な配列（N×N×N）にする。"""
    if N is None:
        N = int(st["meta"]["N"])
    arr = np.zeros((N, N, N))
    for (i, j, k), v in rel_values(st).items():
        arr[i, j, k] = v
    return arr


def compare_relative(sa, sb, bits=64):
    """2 つの状態を、それぞれ自分の最大で割ってから比べる。
    返り値：
      n_a, n_b       ：各状態の非零成分の数
      n_match_rule   ：今日の分析 truerel と同じ判定（同じ位置・同じ符号・最大との log2 の差が bits ビット以内）を満たす数
      n_union        ：どちらかに成分がある位置の数
      rel_l2_diff    ：|| a/max_a − b/max_b ||_2 / || a/max_a ||_2（倍精度で読める範囲の値の差）
      max_abs_diff   ：max | a/max_a − b/max_b |
    """
    ea, eb = sa["ent"], sb["ent"]
    la = max(log2abs(r) for r in ea.values())
    lb = max(log2abs(r) for r in eb.values())
    keys = set(ea) | set(eb)
    n_match = 0
    for k in keys:
        if k in ea and k in eb and ea[k][0] == eb[k][0]:
            if abs((log2abs(ea[k]) - la) - (log2abs(eb[k]) - lb)) <= bits:
                n_match += 1
    ra, rb = rel_values(sa), rel_values(sb)
    num = 0.0
    den = 0.0
    mx = 0.0
    for k in keys:
        x = ra.get(k, 0.0)
        y = rb.get(k, 0.0)
        num += (x - y) ** 2
        den += x * x
        mx = max(mx, abs(x - y))
    return {
        "n_a": len(ea), "n_b": len(eb), "n_union": len(keys),
        "n_match_rule": n_match,
        "rel_l2_diff": math.sqrt(num / den) if den > 0 else float("nan"),
        "max_abs_diff": mx,
    }


def load_traj(path):
    """trajectory.tsv を読む。返り値：tau -> dict（列名 -> 文字列）。"""
    rows = {}
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            s = ln.rstrip("\n").split("\t")
            if len(s) != len(head):
                continue
            d = dict(zip(head, s))
            rows[int(d["tau"])] = d
    return rows
