#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""種 (0,1,0) を足した背景（I1）の最初の数歩で、d = i⊕j⊕k = 1 の成分がどのマスに現れるかを詳しく調べる（2026-12-08）。

確かめること（保存済みの状態を読むだけ。新しい走行はしない）：
  (A) 積表の性質：O8、O8⊗O8、O8⊗O8⊗O8 の初期状態で、全成分が k = i XOR j にあり、各 (i,j) に 1 個。
  (B) 1 歩目：d=1 の成分のマスが、理論の 3 つの集合
        R1 = {(0, j)}（第 1 脚に種）、C1 = {(i, 1)}（第 2 脚に種）、D1 = {(i, i⊕1)}（第 3 脚に種）
      の和集合（3N − 2 マス）と一致するか。
  (C) 2 歩目：支えの組合せだけから見ると、1 歩目の d=1 のマス (a,b) から、行 a・列 b・対角 i⊕j = a⊕b の
      すべてのマスに d=1 の項が届く。この和集合と実際の 2 歩目の d=1 のマスを比べ、欠けているマス
      （項は届くのに和がちょうど 0 になったマス）を列挙して、その形（直積の各段の添字）を調べる。
  (D) d=1 の成分の符号と大きさの分布（τ=0,1,2,10,36,50,100）。

対象（読むだけ）：
  N = 8  ：bigexp_v0_1/runs/n8_control_bigexp_v0_1/I1_prec256
  N = 64 ：bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec256
  N = 512：runs/n512_background_20261208/I1_prec256
出力：runs/seed_support_detail_20261208/（summary.json、欠けたマスの一覧 missing_tau2_N*.tsv）
"""
import json
import math
import pathlib
from collections import Counter

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "bigexp_v0_1" / "runs"
RUNS = {
    8: OLD / "n8_control_bigexp_v0_1" / "I1_prec256",
    64: OLD / "n64_control_bigexp_500" / "I1_prec256",
    512: HERE / "runs" / "n512_background_20261208" / "I1_prec256",
}
OUT = HERE / "runs" / "seed_support_detail_20261208"


def hex_log2_abs(tok: str, e: int) -> float:
    """BIGEXP_HEX の値 m·2^e の |値| の log2（m は GMP の 16 進トークン、0.5 ≤ |m| < 1）。"""
    t = tok.lstrip("-")
    body, _, ex = t.partition("@")
    ex = int(ex) if ex else 0
    ip, _, fp = body.partition(".")
    digits = (ip or "0") + fp
    lead = digits[:14]
    val = int(lead, 16) / 16 ** (len(lead) - len(ip or "0"))
    return math.log2(val) + 4 * ex + e


def load(path: pathlib.Path):
    ent = {}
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
                neg = s[3].startswith("-")
                lg = hex_log2_abs(s[3], int(s[4]))
            else:
                v = float(eval(s[3]))  # DEC の整数・有理数
                neg = v < 0
                lg = math.log2(abs(v))
            ent[(i, j, k)] = (neg, lg)
    return ent


def digits(x: int, N: int):
    """直積の各段（8 進の桁）に分ける。最上位の段から。"""
    n = round(math.log(N, 8))
    return tuple((x >> (3 * (n - 1 - t))) & 7 for t in range(n))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    for N, rd in RUNS.items():
        r = {}
        st = {int(f.stem.split("_")[-1]): f for f in (rd / "states").glob("state_tau_*.tri2")}
        s0, s1, s2 = load(st[0]), load(st[1]), load(st[2])
        # (A)
        d0 = [(i, j, k) for (i, j, k) in s0 if (i ^ j ^ k) == 0]
        r["A_tau0_all_d0_count"] = len(d0)
        r["A_tau0_cells_with_d0"] = len({(i, j) for (i, j, k) in d0})
        r["A_tau0_d1_entries"] = sorted([list(x) for x in s0 if (x[0] ^ x[1] ^ x[2]) == 1])
        # (B)
        cells1 = {(i, j) for (i, j, k) in s1 if (i ^ j ^ k) == 1}
        R1 = {(0, j) for j in range(N)}
        C1 = {(i, 1) for i in range(N)}
        D1 = {(i, i ^ 1) for i in range(N)}
        U1 = R1 | C1 | D1
        r["B_tau1_d1_cells"] = len(cells1)
        r["B_theory_union_3N_minus_2"] = len(U1)
        r["B_equal"] = cells1 == U1
        # (C)
        reach = set()
        rows = {a for (a, b) in cells1}
        cols = {b for (a, b) in cells1}
        diags = {a ^ b for (a, b) in cells1}
        for i in range(N):
            for j in range(N):
                if i in rows or j in cols or (i ^ j) in diags:
                    reach.add((i, j))
        cells2 = {(i, j) for (i, j, k) in s2 if (i ^ j ^ k) == 1}
        missing = sorted(reach - cells2)
        r["C_reach_cells"] = len(reach)
        r["C_tau2_d1_cells"] = len(cells2)
        r["C_missing_cells"] = len(missing)
        r["C_extra_cells_not_reached"] = len(cells2 - reach)
        # 欠けたマスの形：各段の添字の組 (i の桁, j の桁) で数える
        pat = Counter()
        for (i, j) in missing:
            pat[str(list(zip(digits(i, N), digits(j, N))))] += 1
        r["C_missing_patterns_top"] = pat.most_common(12)
        # 欠けたマスの、行・列・対角での特徴
        r["C_missing_in_row0"] = sum(1 for (i, j) in missing if i == 0)
        r["C_missing_in_col1"] = sum(1 for (i, j) in missing if j == 1)
        r["C_missing_in_diag1"] = sum(1 for (i, j) in missing if (i ^ j) == 1)
        r["C_missing_i_xor_j_hist"] = Counter(i ^ j for (i, j) in missing).most_common(10)
        with open(OUT / f"missing_tau2_N{N}.tsv", "w") as f:
            f.write("i\tj\ti_digits\tj_digits\n")
            for (i, j) in missing:
                f.write(f"{i}\t{j}\t{digits(i, N)}\t{digits(j, N)}\n")
        # (D)
        dist = {}
        for tau in sorted(st):
            if tau > 100:
                continue
            s = load(st[tau])
            lg1 = [lg for (x, (neg, lg)) in s.items() if (x[0] ^ x[1] ^ x[2]) == 1]
            lg0 = [lg for (x, (neg, lg)) in s.items() if (x[0] ^ x[1] ^ x[2]) == 0]
            neg1 = sum(1 for (x, (neg, lg)) in s.items() if (x[0] ^ x[1] ^ x[2]) == 1 and neg)
            dist[tau] = {
                "d0_log2_max": round(max(lg0), 3), "d0_log2_min": round(min(lg0), 3),
                "d1_count": len(lg1),
                "d1_log2_max": round(max(lg1), 3) if lg1 else None,
                "d1_log2_min": round(min(lg1), 3) if lg1 else None,
                "d1_negative": neg1,
            }
        r["D_magnitudes"] = dist
        res[f"N{N}"] = r
        print(N, json.dumps({k: v for k, v in r.items() if k != "D_magnitudes"}, ensure_ascii=False)[:1500], flush=True)
        for tau, v in dist.items():
            print("  ", N, tau, v, flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=str), encoding="utf-8")


# ---- 追加（2026-12-08）：丸めの水準の成分を 2 精度で比べる ----
def residue_check():
    """2 歩目・10 歩目の d=1 成分のうち、最大から 200 ビット以上小さいもの（丸めの水準）を数え、256 と 512 ビットで比べる。"""
    pairs = {
        8: (OLD / "n8_control_bigexp_v0_1" / "I1_prec256", OLD / "n8_control_bigexp_v0_1" / "I1_prec512"),
        64: (OLD / "n64_control_bigexp_500" / "I1_prec256", OLD / "n64_control_bigexp_500" / "I1_prec512"),
    }
    out = {}
    for N, (a, b) in pairs.items():
        for tau in (1, 2, 10):
            row = {}
            for name, rd in (("p256", a), ("p512", b)):
                f = rd / "states" / f"state_tau_{tau:06d}.tri2"
                if not f.exists():
                    continue
                s = load(f)
                lg1 = [lg for (x, (neg, lg)) in s.items() if (x[0] ^ x[1] ^ x[2]) == 1]
                mx = max(lg1)
                tiny = [lg for lg in lg1 if lg < mx - 200]
                row[name] = {"d1_count": len(lg1), "d1_log2_max": round(mx, 3),
                             "tiny_count(<max-200bit)": len(tiny),
                             "tiny_log2_max": round(max(tiny), 3) if tiny else None,
                             "tiny_log2_min": round(min(tiny), 3) if tiny else None}
            out[f"N{N}_tau{tau}"] = row
            print(N, tau, row, flush=True)
    (OUT / "residue_check.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")


# ---- 追加（2026-12-08）：各歩の「本物の成分」を 2 精度で数える ----
def true_support():
    """256 と 512 ビットの同じ歩の状態を比べ、両精度での |値| の log2 の差が 64 ビット以内の成分を「本物」、
    それ以外（片方にしかない、または大きさが精度とともに動く＝丸めの残り）を「丸めの残り」と数える。
    d = i⊕j⊕k ごとに数える。N = 8・64（両精度の保存状態がある歩すべて）。"""
    pairs = {
        8: (OLD / "n8_control_bigexp_v0_1" / "I1_prec256", OLD / "n8_control_bigexp_v0_1" / "I1_prec512"),
        64: (OLD / "n64_control_bigexp_500" / "I1_prec256", OLD / "n64_control_bigexp_500" / "I1_prec512"),
    }
    out = {}
    for N, (a, b) in pairs.items():
        taus = sorted(int(f.stem.split("_")[-1]) for f in (a / "states").glob("state_tau_*.tri2")
                      if (b / "states" / f.name).exists())
        for tau in taus:
            if tau > 500:
                continue
            s256 = load(a / "states" / f"state_tau_{tau:06d}.tri2")
            s512 = load(b / "states" / f"state_tau_{tau:06d}.tri2")
            row = {}
            for d in (0, 1):
                keys = {x for x in set(s256) | set(s512) if (x[0] ^ x[1] ^ x[2]) == d}
                real = sum(1 for x in keys if x in s256 and x in s512
                           and abs(s256[x][1] - s512[x][1]) <= 64 and s256[x][0] == s512[x][0])
                row[f"d{d}_entries_any"] = len(keys)
                row[f"d{d}_real"] = real
                row[f"d{d}_rounding_residue"] = len(keys) - real
            out[f"N{N}_tau{tau}"] = row
            print(N, tau, row, flush=True)
    (OUT / "true_support.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")


def zero_cells():
    """N = 8・64 の τ = 10（256 と 512 ビットの倍率がそろっている範囲）で、d = 1 の側で丸めの残りになっている
    （厳密な計算ではゼロの）マスを列挙し、N = 8 については (i, j) の表として出す。"""
    out = {}
    for N, (a, b) in {8: (OLD / "n8_control_bigexp_v0_1" / "I1_prec256", OLD / "n8_control_bigexp_v0_1" / "I1_prec512"),
                      64: (OLD / "n64_control_bigexp_500" / "I1_prec256", OLD / "n64_control_bigexp_500" / "I1_prec512")}.items():
        s256 = load(a / "states" / "state_tau_000010.tri2")
        s512 = load(b / "states" / "state_tau_000010.tri2")
        zero = sorted((x[0], x[1]) for x in set(s256) | set(s512) if (x[0] ^ x[1] ^ x[2]) == 1
                      and not (x in s256 and x in s512 and abs(s256[x][1] - s512[x][1]) <= 64))
        real = sorted((x[0], x[1]) for x in s512 if (x[0] ^ x[1] ^ x[2]) == 1 and (x[0], x[1]) not in set(zero))
        out[f"N{N}"] = {"zero_cells": len(zero), "real_cells": len(real),
                        "zero_by_i_xor_j": dict(Counter(i ^ j for i, j in zero)),
                        "zero_by_i": dict(Counter(i for i, j in zero)),
                        "zero_by_j": dict(Counter(j for i, j in zero))}
        if N == 8:
            grid = [["." for _ in range(8)] for _ in range(8)]
            for i, j in zero:
                grid[i][j] = "0"
            for i, j in real:
                grid[i][j] = "x"
            out["N8_grid_rows_i_cols_j"] = ["".join(r) for r in grid]
        print(N, out[f"N{N}"], flush=True)
    if "N8_grid_rows_i_cols_j" in out:
        print("N8 d=1 cells (x = nonzero, 0 = exactly zero), rows i, cols j:")
        for r in out["N8_grid_rows_i_cols_j"]:
            print("   ", r)
    (OUT / "zero_cells_tau10.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")


def n64_rule():
    """N = 64（O8⊗O8、i = 8·i1 + i2）の τ = 10 で、d = 1 の側の非零・ゼロのマスを、外側の段 (i1, j1) と
    内側の段の対の番号 (I2, J2) = (i2 // 2, j2 // 2) の関係で分類して数える。"""
    a = OLD / "n64_control_bigexp_500" / "I1_prec256"
    b = OLD / "n64_control_bigexp_500" / "I1_prec512"
    s256 = load(a / "states" / "state_tau_000010.tri2")
    s512 = load(b / "states" / "state_tau_000010.tri2")
    real = {(x[0], x[1]) for x in s512 if (x[0] ^ x[1] ^ x[2]) == 1 and x in s256 and abs(s256[x][1] - s512[x][1]) <= 64}

    def rel(I, J):
        if I == 0 and J == 0:
            return "I=J=0"
        if I == 0:
            return "I=0,J!=0"
        if J == 0:
            return "J=0,I!=0"
        if I == J:
            return "I=J!=0"
        return "I!=J both!=0"

    def rel_full(a_, b_):
        # 外側の段は八元数の 8 単位そのもので比べる（e1 との組も見る）
        return rel(a_ // 2, b_ // 2) + (" same" if a_ == b_ else "")

    tab = Counter()
    tot = Counter()
    for i in range(64):
        for j in range(64):
            i1, i2, j1, j2 = i >> 3, i & 7, j >> 3, j & 7
            key = (rel(i2 // 2, j2 // 2), rel_full(i1, j1))
            tot[key] += 1
            if (i, j) in real:
                tab[key] += 1
    rows = []
    for key in sorted(tot):
        rows.append({"inner_pair": key[0], "outer": key[1], "cells": tot[key], "nonzero": tab[key],
                     "zero": tot[key] - tab[key]})
        print(key, "cells", tot[key], "nonzero", tab[key], flush=True)
    # 内側だけで見たとき
    inner = Counter(); inner_tot = Counter()
    for i in range(64):
        for j in range(64):
            k_ = rel((i & 7) // 2, (j & 7) // 2)
            inner_tot[k_] += 1
            inner[k_] += (i, j) in real
    print("inner only:", {k_: (inner[k_], inner_tot[k_]) for k_ in inner_tot}, flush=True)
    (OUT / "n64_rule_tau10.json").write_text(json.dumps({"table": rows,
        "inner_only": {k_: {"nonzero": inner[k_], "cells": inner_tot[k_]} for k_ in inner_tot}},
        indent=1, ensure_ascii=False), encoding="utf-8")


def n64_outer_table():
    """N = 64 の τ = 10 で、内側の対が「異なる 2 対の間」（I2 != J2、どちらも 0 でない）の 24 マスのうち、
    非零のマスの数を外側の (i1, j1) ごとに 8×8 の表にする。あわせて、非零になるマスの内側の (i2, j2) を
    外側の (i1, j1) ごとに出す。"""
    a = OLD / "n64_control_bigexp_500" / "I1_prec256"
    b = OLD / "n64_control_bigexp_500" / "I1_prec512"
    s256 = load(a / "states" / "state_tau_000010.tri2")
    s512 = load(b / "states" / "state_tau_000010.tri2")
    real = {(x[0], x[1]) for x in s512 if (x[0] ^ x[1] ^ x[2]) == 1 and x in s256 and abs(s256[x][1] - s512[x][1]) <= 64}
    table = [[0] * 8 for _ in range(8)]
    inner_sets = {}
    for i1 in range(8):
        for j1 in range(8):
            cells = []
            for i2 in range(8):
                for j2 in range(8):
                    I2, J2 = i2 // 2, j2 // 2
                    if I2 != J2 and I2 != 0 and J2 != 0 and (8 * i1 + i2, 8 * j1 + j2) in real:
                        cells.append((i2, j2))
            table[i1][j1] = len(cells)
            if cells:
                inner_sets[f"{i1},{j1}"] = cells
    print("rows i1, cols j1: number of nonzero cells among the 24 inner cross-pair cells")
    for i1 in range(8):
        print("   ", " ".join(f"{table[i1][j1]:2d}" for j1 in range(8)))
    shapes = Counter(str(v) for v in inner_sets.values())
    print("distinct inner patterns:", len(shapes))
    for k_, c in shapes.items():
        print("  pattern used by", c, "outer cells:", k_)
    (OUT / "n64_outer_table_tau10.json").write_text(json.dumps({"table_rows_i1_cols_j1": table,
        "inner_cells_by_outer": inner_sets}, indent=1, ensure_ascii=False), encoding="utf-8")


def n64_tau2_check():
    """N = 64：(1) 2 歩目の本物の d=1 のマスが、内側の対の規則（I2=0 または J2=0 または I2=J2）のマスと一致するか。
    (2) 2 歩目に和がちょうど 0 で消えた 168 マスが、10 歩目に本物か丸めの残りか。"""
    a = OLD / "n64_control_bigexp_500" / "I1_prec256"
    b = OLD / "n64_control_bigexp_500" / "I1_prec512"
    def real_cells(tau):
        s256 = load(a / "states" / f"state_tau_{tau:06d}.tri2")
        s512 = load(b / "states" / f"state_tau_{tau:06d}.tri2")
        return {(x[0], x[1]) for x in s512 if (x[0] ^ x[1] ^ x[2]) == 1 and x in s256
                and abs(s256[x][1] - s512[x][1]) <= 64}, s256
    r2, s256_2 = real_cells(2)
    inner_rule = {(i, j) for i in range(64) for j in range(64)
                  if ((i & 7) // 2 == 0 or (j & 7) // 2 == 0 or (i & 7) // 2 == (j & 7) // 2)}
    present2 = {(x[0], x[1]) for x in s256_2 if (x[0] ^ x[1] ^ x[2]) == 1}
    missing2 = {(i, j) for i in range(64) for j in range(64)} - present2
    r10, _ = real_cells(10)
    out = {"tau2_real_equals_inner_rule": r2 == inner_rule, "tau2_real": len(r2), "inner_rule": len(inner_rule),
           "tau2_missing": len(missing2), "tau2_missing_real_at_tau10": len(missing2 & r10),
           "tau2_missing_in_inner_rule": len(missing2 & inner_rule)}
    print(out, flush=True)
    (OUT / "n64_tau2_check.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def n64_cross_magnitude():
    """N = 64（512 ビット）：内側の対が異なる 2 対の間のマス（cross）の成分の大きさを、状態の最大の成分との
    log2 の差で出す（τ = 2, 10, 36, 45, 50, 60, 70, 75, 100）。あわせて 256 ビットとの一致（本物か）も見る。"""
    a = OLD / "n64_control_bigexp_500" / "I1_prec256"
    b = OLD / "n64_control_bigexp_500" / "I1_prec512"
    out = {}
    for tau in (2, 10, 36, 45, 50, 60, 70, 75, 100):
        s512 = load(b / "states" / f"state_tau_{tau:06d}.tri2")
        s256 = load(a / "states" / f"state_tau_{tau:06d}.tri2")
        top = max(lg for (neg, lg) in s512.values())
        cross = [(x, v) for x, v in s512.items() if (x[0] ^ x[1] ^ x[2]) == 1
                 and (x[0] & 7) // 2 != (x[1] & 7) // 2 and (x[0] & 7) // 2 != 0 and (x[1] & 7) // 2 != 0]
        real = [(x, v) for x, v in cross if x in s256 and abs(s256[x][1] - v[1]) <= 64]
        rel = sorted(v[1] - top for x, v in real)
        out[tau] = {"cross_present": len(cross), "cross_real": len(real),
                    "real_log2_rel_max": round(rel[-1], 2) if rel else None,
                    "real_log2_rel_min": round(rel[0], 2) if rel else None}
        print(tau, out[tau], flush=True)
    (OUT / "n64_cross_magnitude.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def n64_psi_exact():
    """N = 64（512 ビット）の内側の異なる 2 対の間の 336 マスを、16 進の仮数と指数から厳密な有理数として読み、
    (1) 外側の各マス (i1, j1) で、内側の 24 マスの値が Ψ の符号のパターン（N = 8 で求めた Ψ、成分は ±1/√24）に
        厳密に比例するか（比例係数 c(i1, j1) が 24 マスで同じか）、
    (2) c(0, j) と c(j, j) の関係（j = 1..7）、
    (3) 外側のテンソル O（O[i1, j1, i1⊕j1] = c(i1, j1)、ほかは 0）が S_out(O)_{abc} = s_b O_{cba} について
        奇（S_out O = −O）か、を厳密に調べる。τ = 10, 36, 50, 100。"""
    from fractions import Fraction
    sym_sum = json.loads((HERE / "runs" / "seed_state_invariant_subspace_20261208" / "summary.json").read_text())
    psi_sign = {(int(i), int(j), int(k)): (1 if v > 0 else -1) for i, j, k, v in sym_sum["psi_entries"]}

    def exact(tok, e):
        neg = tok.startswith("-")
        body, _, ex = tok.lstrip("-").partition("@")
        ex = int(ex) if ex else 0
        ip, _, fp = body.partition(".")
        num = int((ip or "0") + fp, 16)
        v = Fraction(num, 16 ** len(fp)) * Fraction(16) ** ex * Fraction(2) ** e
        return -v if neg else v

    b = OLD / "n64_control_bigexp_500" / "I1_prec512"
    sconj = [1] + [-1] * 7
    out = {}
    for tau in (10, 36, 50, 100):
        vals = {}
        fmt = None
        with open(b / "states" / f"state_tau_{tau:06d}.tri2") as f:
            for ln in f:
                t = ln.split()
                if not t:
                    continue
                if t[0] == "FORMAT":
                    fmt = t[1]
                    continue
                if fmt != "BIGEXP_HEX":
                    continue
                i, j, k = int(t[0]), int(t[1]), int(t[2])
                if (i & 7, j & 7, k & 7) in psi_sign:
                    vals[(i, j, k)] = exact(t[3], int(t[4]))
        # 512 ビットの丸めの差は等しいとみなす：相対差 < 2^-400
        TOL = Fraction(1, 2 ** 200)  # τ ≤ 100 では本物（状態の 2^-68 以上）と丸めの残り（2^-407 以下）の差が 340 ビットある（分析 n64noise）
        coef = {}
        proportional = True
        worst_spread = Fraction(0)
        top = max(abs(v) for v in vals.values())
        for i1 in range(8):
            for j1 in range(8):
                cs = []
                for (i2, j2, k2), sg in psi_sign.items():
                    i, j, k = 8 * i1 + i2, 8 * j1 + j2, 8 * (i1 ^ j1) + k2
                    cs.append(vals.get((i, j, k), Fraction(0)) * sg)
                big = max(abs(c) for c in cs)
                if big <= top * TOL:
                    continue
                spread = (max(cs) - min(cs)) / big
                worst_spread = max(worst_spread, spread)
                if spread > TOL:
                    proportional = False
                coef[(i1, j1)] = sum(cs) / len(cs)
        # (2)
        rel = {}
        for jj in range(1, 8):
            a_, b_ = coef.get((0, jj)), coef.get((jj, jj))
            rel[jj] = None if (a_ is None or b_ is None) else round(float(a_ / b_), 15)
        # (3) S_out の奇偶
        O = {(i1, j1, i1 ^ j1): c for (i1, j1), c in coef.items() if c is not None}
        SO = {}
        for (a_, b_, c_), v in O.items():
            SO[(c_, b_, a_)] = sconj[b_] * v
        scale = max(abs(v) for v in O.values())
        odd = all(abs(SO.get(key, 0) + O.get(key, 0)) <= scale * TOL for key in set(O) | set(SO))
        even = all(abs(SO.get(key, 0) - O.get(key, 0)) <= scale * TOL for key in set(O) | set(SO))
        out[tau] = {"outer_cells_with_psi": sorted([list(k_) for k_ in coef]),
                    "exactly_proportional_to_psi_in_each_outer_cell": proportional,
                    "c(0,j)/c(j,j) for j=1..7": rel,
                    "worst_relative_spread_log2": (None if worst_spread == 0 else
                                                   round(math.log2(float(worst_spread)) if worst_spread > Fraction(1, 2**1000) else -1000, 1)),
                    "all_c_equal_magnitude_within_tol": max(abs(c) for c in coef.values()) - min(abs(c) for c in coef.values()) <= scale * TOL,
                    "signs_of_c": {f"{k_[0]},{k_[1]}": (1 if c > 0 else -1) for k_, c in sorted(coef.items())},
                    "S_out_odd": odd, "S_out_even": even,
                    "c_over_top_log2": round(math.log2(float(abs(coef[(0, 1)]) / top)), 2) if (0, 1) in coef else None}
        print(tau, out[tau], flush=True)
    (OUT / "n64_psi_exact.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")


def n64_tau100_noise():
    """N = 64 の τ = 50, 100 で、内側の異なる 2 対の間のマスを「外側の 14 マス」と「それ以外の外側」に分け、
    それぞれの |値| の最大（状態の最大との log2 の差）を 256 と 512 ビットで比べる。
    丸めの残りなら精度とともに小さくなり、本物なら精度によらない。"""
    out = {}
    for prec in (256, 512):
        rd = OLD / "n64_control_bigexp_500" / f"I1_prec{prec}" / "states"
        for tau in (36, 50, 100):
            s_ = load(rd / f"state_tau_{tau:06d}.tri2")
            top = max(lg for (neg, lg) in s_.values())
            fourteen, rest = [], []
            for (i, j, k), (neg, lg) in s_.items():
                if (i ^ j ^ k) != 1:
                    continue
                I2, J2 = (i & 7) // 2, (j & 7) // 2
                if I2 == J2 or I2 == 0 or J2 == 0:
                    continue
                i1, j1 = i >> 3, j >> 3
                (fourteen if ((i1 == 0 and j1 != 0) or (i1 == j1 and i1 != 0)) else rest).append(lg - top)
            out[f"p{prec}_tau{tau}"] = {"fourteen_max": round(max(fourteen), 1) if fourteen else None,
                                        "fourteen_min": round(min(fourteen), 1) if fourteen else None,
                                        "rest_max": round(max(rest), 1) if rest else None, "rest_count": len(rest)}
            print(prec, tau, out[f"p{prec}_tau{tau}"], flush=True)
    (OUT / "n64_tau100_noise.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def o1_count():
    """N = 64 と N = 8 の I1（256・512 ビット）の保存状態で、状態の最大から 20 ビット以内（大きさが O(1)）の成分を数え、
    内側の 3 本の脚の対の型（IJK、I = 添字の内側 // 2）ごとに分ける。整合性確認（群 1）で付録の命令として行った
    数え上げを、保存したプログラムとしてやり直すもの。"""
    out = {}
    for N, base in ((8, OLD / "n8_control_bigexp_v0_1"), (64, OLD / "n64_control_bigexp_500")):
        for prec in (256, 512):
            rd = base / f"I1_prec{prec}" / "states"
            for f in sorted(rd.glob("state_tau_*.tri2")):
                tau = int(f.stem.split("_")[-1])
                if tau > 500:
                    continue
                s_ = load(f)
                top = max(lg for (neg, lg) in s_.values())
                big = [(x, v) for x, v in s_.items() if v[1] >= top - 20]
                pat = Counter(f"{(x[0] & 7) // 2}{(x[1] & 7) // 2}{(x[2] & 7) // 2}" for x, v in big)
                out[f"N{N}_p{prec}_tau{tau}"] = {"O1_count": len(big), "pattern": dict(pat.most_common(8))}
                print(N, prec, tau, len(big), dict(pat.most_common(6)), flush=True)
    (OUT / "o1_count.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def group1_appendix():
    """整合性確認（群 1、No.52〜59）の付録で端末から実行した読み取りを、そのままの数え方で保存したプログラムとしてやり直す。
    - N = 64 の I1（512・256 ビット）、τ = 50, 100, 150, 200, 400 で、2 進の指数が −40 より大きい成分を数え、内側の型を
      midC（真ん中の脚が ℂ、外側の 2 本が同じ色の対）、Re・Im(Psi)（3 本が違う色の対で d = 0 / 1）、other に分ける。外側の
      マス (i//8, j//8, k//8) の数も出す。
    - N = 8 は同じ分類を i, j, k そのものに当てる。
    - あわせて、N = 64 の τ = 36（両精度）の成分の 2 進の指数の分布を出す（群 1 が引いた 6,656 などの確認）。
    出力：runs/seed_support_detail_20261208/group1_appendix.json"""
    import re as _re
    out = {}

    def classify(a, b, c):
        pa, pb, pc = a // 2, b // 2, c // 2
        if pb == 0 and pa > 0 and pa == pc:
            return "midC"
        if min(pa, pb, pc) > 0 and len({pa, pb, pc}) == 3:
            return "Re" if (a ^ b ^ c) == 0 else "Im(Psi)"
        return "other"

    def scan_file(path, N):
        tot = 0; outer = set(); cls = Counter()
        with open(path) as f:
            for ln in f:
                t = ln.split()
                if len(t) != 5 or not t[0].isdigit():
                    continue
                if int(t[4]) <= -40:
                    continue
                i, j, k = int(t[0]), int(t[1]), int(t[2]); tot += 1
                if N == 64:
                    a, b, c = i % 8, j % 8, k % 8; outer.add((i // 8, j // 8, k // 8))
                else:
                    a, b, c = i, j, k
                cls[classify(a, b, c)] += 1
        return {"total": tot, "outer_cells": len(outer), "classes": dict(cls)}

    for N, base in ((64, OLD / "n64_control_bigexp_500"), (8, OLD / "n8_control_bigexp_v0_1")):
        for p in ("I1_prec512", "I1_prec256"):
            for tau in (50, 100, 150, 200, 400):
                f = base / p / "states" / f"state_tau_{tau:06d}.tri2"
                if not f.exists():
                    continue
                r = scan_file(f, N)
                out[f"N{N}_{p}_tau{tau}"] = r
                print(N, p, tau, r, flush=True)
    for p in ("I1_prec512", "I1_prec256"):
        hist = Counter()
        with open(OLD / "n64_control_bigexp_500" / p / "states" / "state_tau_000036.tri2") as f:
            for ln in f:
                t = ln.split()
                if len(t) == 5 and t[0].isdigit():
                    e = int(t[4])
                    for th in (-15, -19, -20, -40):
                        if e > th:
                            hist[f"e>{th}"] += 1
                    if e <= -40:
                        hist["e<=-40"] += 1
        out[f"N64_{p}_tau36_exponent_hist"] = dict(hist)
        print(p, "tau36 exponent histogram", dict(hist), flush=True)
    (OUT / "group1_appendix.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def true_support_relative():
    """true_support の比べ方を直したもの（2026-12-08）。true_support は |値| の log2 をそのまま比べたので、2 精度の
    倍率 k_tri が 1 ずれただけで全成分が不一致になる（N = 64 の I1 では τ = 164 から）。ここでは各状態を自分の最大の
    |値| で割ってから比べる（log2 の差を「状態の最大との差」にそろえる）。判定：同じ位置に成分があり、符号が同じで、
    最大との log2 の差が 2 精度で 64 ビット以内なら本物。N = 8・64 の保存状態のすべての歩。
    出力：runs/seed_support_detail_20261208/true_support_relative.json"""
    pairs = {
        8: (OLD / "n8_control_bigexp_v0_1" / "I1_prec256", OLD / "n8_control_bigexp_v0_1" / "I1_prec512"),
        64: (OLD / "n64_control_bigexp_500" / "I1_prec256", OLD / "n64_control_bigexp_500" / "I1_prec512"),
    }
    out = {}
    for N, (a, b) in pairs.items():
        taus = sorted(int(f.stem.split("_")[-1]) for f in (a / "states").glob("state_tau_*.tri2")
                      if (b / "states" / f.name).exists())
        for tau in taus:
            if tau > 100000:
                continue
            s256 = load(a / "states" / f"state_tau_{tau:06d}.tri2")
            s512 = load(b / "states" / f"state_tau_{tau:06d}.tri2")
            t256 = max(lg for (neg, lg) in s256.values())
            t512 = max(lg for (neg, lg) in s512.values())
            row = {}
            for d in (0, 1):
                keys = {x for x in set(s256) | set(s512) if (x[0] ^ x[1] ^ x[2]) == d}
                real = sum(1 for x in keys if x in s256 and x in s512 and s256[x][0] == s512[x][0]
                           and abs((s256[x][1] - t256) - (s512[x][1] - t512)) <= 64)
                row[f"d{d}_real"] = real
                row[f"d{d}_not_matching"] = len(keys) - real
            out[f"N{N}_tau{tau}"] = row
            print(N, tau, row, flush=True)
    (OUT / "true_support_relative.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    import sys
    mode = sys.argv[1] if len(sys.argv) > 1 else "main"
    {"main": main, "residue": residue_check, "true": true_support, "zeros": zero_cells, "n64rule": n64_rule, "n64outer": n64_outer_table, "n64tau2": n64_tau2_check, "n64cross": n64_cross_magnitude, "n64psi": n64_psi_exact, "n64noise": n64_tau100_noise, "o1": o1_count, "group1": group1_appendix, "truerel": true_support_relative}[mode]()
