#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
候補 2 補足検算：
1. 216 変種全体で「3 因子同軸・左右同転置サンドイッチ（sL=sC=sR かつ tL=tR）」を全列挙し、
   O を結晶として残す 10 変種との関係（必要十分条件）を厳密に確定する。
2. 4 変種（Gen-class 2: 対称サンドイッチ型）と 6 変種（Gen-class 1: Tri 型）の
   代数的定義・出力脚置換関係・O_8 での 1 ステップ写像の挙動・リー代数での固有値を厳密確認する。
"""
from collections import Counter

import numpy as np

from cmp_ops_216_sandwich_classification_v0 import (
    act_z2_input_swap,
    fmt_view,
    sandwich_views,
)
from cmp_ops_common_v0 import TRI_FAMILY_SPEC, cd_table, op_einsum, su2_f, su3_f, triangle_family
from cmp_ops_prepub_checks_v0 import canonical
from cmp_ops_steps123_v0 import crystal_period

OUT = "results/cmp_ops_216_sandwich_theorem_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    fam = sorted({canonical(s) for s in triangle_family()})
    assert len(fam) == 216
    tables = [(nm, cd_table(N)) for nm, N in [("R", 1), ("C", 2), ("H", 4), ("O", 8), ("S", 16)]]
    pats = {}
    for s in fam:
        op = op_einsum(s)
        pats[s] = " ".join(
            f"{nm}:" + {"1": "X1", "2": "X2", "~": "~"}.get(crystal_period(op, T)[0], "0")
            for nm, T in tables
        )
    o_keep = sorted(s for s in fam if ("O:X1" in pats[s] or "O:X2" in pats[s]))
    all_views = {s: sandwich_views(s) for s in fam}

    # 1. 「sL == sC == sR かつ tL == tR」（同軸・左右同転置サンドイッチ）を全列挙
    same3_lr = {}
    same3_lr_01 = {}   # 軸 s in {0, 1} (Clifford L/R 軸) のみ
    for s in fam:
        hits = []
        hits01 = []
        for pk in ("z", "x", "y"):
            v = all_views[s][pk]
            sL, sC, sR = v["axes"]
            tL, tC, tR = v["trans"]
            if sL == sC == sR and tL == tR:
                hits.append((pk, sL, tL, tC, v["out_axis"], v["out_trans"]))
                if sL in (0, 1):
                    hits01.append((pk, sL, tL, tC, v["out_axis"], v["out_trans"]))
        if hits:
            same3_lr[s] = hits
        if hits01:
            same3_lr_01[s] = hits01

    log("=" * 96)
    log("1. Exact test: same-axis symmetric-flank sandwich (sL = sC = sR, tL = tR)")
    log("=" * 96)
    log(f"   Count with s in {{0,1,2}}: {len(same3_lr)}")
    log(f"   Count with s in {{0,1}} (Clifford L/R axes): {len(same3_lr_01)}")
    log(f"   Set equality (s in {{0,1}}) == o_keep (10 variants): {set(same3_lr_01.keys()) == set(o_keep)}")
    log(f"   Missing from s in {{0,1}}: {sorted(set(o_keep) - set(same3_lr_01.keys()))}")
    log(f"   Extra in s in {{0,1}}:     {sorted(set(same3_lr_01.keys()) - set(o_keep))}")

    log("\n   All variants with sL=sC=sR and tL=tR (s in {0,1,2}):")
    for s in sorted(same3_lr.keys()):
        in_o = "O-CRYSTAL" if s in o_keep else "no"
        hstr = "; ".join(
            f"p={pk} s={ax} ({'T' if tL else 'N'},{'T' if tC else 'N'},{'T' if tL else 'N'})->out={oa}{'T' if ot else 'N'}"
            for pk, ax, tL, tC, oa, ot in same3_lr[s]
        )
        log(f"     {s:18s} [{in_o:9s}] {pats[s]:26s} | {hstr}")

    # 2. s in {0, 1} で extra が出た場合、なぜ O が崩れるのかを詳細に確認する
    extra01 = sorted(set(same3_lr_01.keys()) - set(o_keep))
    if extra01:
        log("\n" + "=" * 96)
        log(f"2. Detailed inspection of extra variants in (s in {{0,1}}, tL=tR): count={len(extra01)}")
        log("=" * 96)
        T_O = cd_table(8)
        for s in extra01:
            op = op_einsum(s)
            U1 = op(T_O)
            U2 = op(U1)
            r1 = sorted({round(float(x), 6) for x in (U1[T_O != 0] / T_O[T_O != 0])})
            leak1 = float(np.max(np.abs(U1[T_O == 0])))
            r2 = sorted({round(float(x), 6) for x in (U2[T_O != 0] / T_O[T_O != 0])})
            leak2 = float(np.max(np.abs(U2[T_O == 0])))
            log(f"   {s:18s}  {pats[s]}")
            log(f"     1-step ratios on supp(O): {r1}, leak={leak1:.1e}")
            log(f"     2-step ratios on supp(O): {r2}, leak={leak2:.1e}")
            for pk, ax, tL, tC, oa, ot in same3_lr_01[s]:
                log(f"     view p={pk}: s={ax}, tL=tR={tL}, tC={tC}, out_axis={oa}, out_trans={ot}")

    # 3. なぜ extra が 2 ステップ目で崩れ、10 変種だけが 2 ステップ目も閉じるのか？
    #    1 ステップ後の符号変化（実単位反転）は、テンソル T に対して
    #    「どの軸の 0 番スライスが反転するか」を決める。
    #    軸 s の 0 番スライスだけが反転したテンソル T' に対して、
    #    M'^(s)_0 = -M^(s)_0, M'^(s)_a = +M^(s)_a となるが、
    #    別の軸 s' != s から見ると、M'^(s')_p は「行または列の 0 番目だけ符号反転（つまり J を掛ける）」
    #    になる！
    #    具体的に：
    #      T_new = (軸 out_axis の 0 番だけ符号反転) or (全成分同符号)
    #    チェックしよう：10 変種 vs extra01 について、1 ステップ後の符号パターン T1 / T_O が
    #    「どの軸の 0 番スライス反転か」を全部表示する！
    log("\n" + "=" * 96)
    log("3. 1-step sign pattern on O (which entries flip sign after 1 step?)")
    log("=" * 96)
    T_O = cd_table(8)
    for s in sorted(same3_lr_01.keys()):
        U1 = op_einsum(s)(T_O)
        # U1 / T_O on nonzero entries (should be ±6)
        sgn = np.zeros((8, 8, 8), dtype=int)
        sgn[T_O != 0] = np.round(U1[T_O != 0] / (6.0 * T_O[T_O != 0])).astype(int)
        # 軸 a の 0 番だけ符号反転したパターンと比較
        # P_all_minus: 全部 -1
        # P_axis(a): 軸 a == 0 が -1、それ以外 +1
        # P_axis_neg(a): 軸 a == 0 が +1、それ以外 -1
        def match_sign(sgn_arr):
            nz = (T_O != 0)
            if np.all(sgn_arr[nz] == 1):
                return "ALL(+1)"
            if np.all(sgn_arr[nz] == -1):
                return "ALL(-1)"
            for a in range(3):
                m = np.ones((8, 8, 8), dtype=int)
                if a == 0:
                    m[0, :, :] = -1
                elif a == 1:
                    m[:, 0, :] = -1
                else:
                    m[:, :, 0] = -1
                if np.all(sgn_arr[nz] == m[nz]):
                    return f"flip_axis{a}_0(-1)"
                if np.all(sgn_arr[nz] == -m[nz]):
                    return f"flip_axis{a}_0(+1, rest -1)"
            return "OTHER"
        ms = match_sign(sgn)
        in_o = "O-CRYSTAL" if s in o_keep else "BREAKS_2nd"
        views_s = [(pk, ax, oa, ot, tL, tC) for pk, ax, tL, tC, oa, ot in same3_lr_01[s]]
        log(f"   {s:18s} [{in_o:10s}] 1-step={ms:24s} views(p,s,out,ot,tL,tC)={views_s}")

    # 4. 完全な必要十分条件（10 = 10）の検証と周期予言の一致確認
    #    条件 (C): ある和の変数 p in {x, y, z} に対して、
    #      (i)  sL == sC == sR == s in {0, 1} かつ tL == tR  （Clifford L/R 軸の同軸・左右同転置サンドイッチ）
    #      (ii) out_axis in {0, 1}                            （出力も Clifford L/R 軸）
    #      (iii) もし out_axis != s なら tC != out_trans      （軸入替時は反自己同型転置が一致）
    #    周期予言:
    #      s == out_axis かつ tC != out_trans  -> 周期 1 (X1)
    #      それ以外                             -> 周期 2 (X2)
    log("\n" + "=" * 96)
    log("4. Exact if-and-only-if theorem verification (216 -> 18 -> 14 -> 10 = O-keeping variants)")
    log("=" * 96)
    cond_hits = {}
    for s in fam:
        preds = set()
        details = []
        for pk in ("z", "x", "y"):
            v = all_views[s][pk]
            sL, sC, sR = v["axes"]
            tL, tC, tR = v["trans"]
            oa, ot = v["out_axis"], v["out_trans"]
            if sL == sC == sR and sL in (0, 1) and tL == tR and oa in (0, 1):
                if oa == sL or (tC != ot):
                    pred = "X1" if (oa == sL and tC != ot) else "X2"
                    preds.add(pred)
                    details.append((pk, sL, oa, tL, tC, ot, pred))
        if details:
            assert len(preds) == 1, (s, preds)
            cond_hits[s] = (next(iter(preds)), details)

    assert set(cond_hits.keys()) == set(o_keep), (
        set(cond_hits.keys()) ^ set(o_keep)
    )
    period_match = True
    for s in o_keep:
        pred_p = cond_hits[s][0]
        actual_p = "X1" if "O:X1" in pats[s] else "X2"
        if pred_p != actual_p:
            period_match = False
    assert period_match
    log(f"   Condition (C) count: {len(cond_hits)} / 216")
    log(f"   Exact set equality with O-keeping 10 variants: True (missing=0, extra=0)")
    log(f"   Exact period prediction (3 x X1, 7 x X2) on all 10 variants: {period_match}")

    # 5. リー代数（SU(2), SU(3)）での固有値を 10 変種で比較
    log("\n" + "=" * 96)
    log("5. Lie algebra eigenvalues (SU(2), SU(3)) for the 10 O-keeping variants")
    log("=" * 96)
    f2, f3 = su2_f(), su3_f()
    for s in o_keep:
        op = op_einsum(s)
        P2, P3 = op(f2), op(f3)
        lam2 = float(np.vdot(P2, f2) / np.vdot(f2, f2))
        res2 = float(np.linalg.norm(P2 - lam2 * f2) / np.linalg.norm(P2))
        lam3 = float(np.vdot(P3, f3) / np.vdot(f3, f3))
        res3 = float(np.linalg.norm(P3 - lam3 * f3) / np.linalg.norm(P3))
        pred_p = cond_hits[s][0]
        log(f"   {s:18s}  pred={pred_p}  SU(2): lam={lam2:+.4f} (res={res2:.1e})  SU(3): lam={lam3:+.4f} (res={res3:.1e})  {pats[s]}")

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"\nSaved to {OUT}")


if __name__ == "__main__":
    main()
