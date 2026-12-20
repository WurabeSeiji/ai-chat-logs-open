#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：2×2×2 の 8 マスから 2 マスを選ぶ 28 通りの対を複素数（実部 a、虚部 b）として読み、位相を 45° 単位の整数 m で出す。2026-12-20

配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1)（各マス 1/2、周期 2）に Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk を 0〜2 回掛けた状態で、
向きつきの対 (a, b) 56 通りの位相 m（a+ib の偏角 = 45°×m、m は 1,3,5,7）と、1 回の Tri で m に掛かる数 h（m' ≡ h·m mod 8）を出す。
マスが符号を変えるか変えないかで 8 マスを 2 組に分け、対の種類ごとに h を数える。
値は厳密な有理数。位相は符号の組から決める（(+,+)=1、(−,+)=3、(−,−)=5、(+,−)=7）。割り算も乱数も使わない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import itertools, pathlib
from fractions import Fraction
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
CELLS = list(itertools.product((1, 2), repeat=3))
A0 = dict(zip(CELLS, [Fraction(s, 2) for s in (1, 1, 1, -1, -1, -1, 1, -1)]))
PH = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}


def tri(a):
    return {(x, y, z): sum(a[(x, u, v)] * a[(v, y, w)] * a[(w, u, z)] for u, v, w in itertools.product((1, 2), repeat=3)) for x, y, z in a}


def sgn(v):
    return 1 if v > 0 else -1


def main():
    s = [A0, tri(A0)]; s.append(tri(s[1]))
    name = lambda c: "T" + "".join(map(str, c))
    txt = ["cells (order T111 ... T222) after 0, 1, 2 applications of Tri:"]
    txt += [f"   Tri^{n}: " + "  ".join(f"{str(a[c]):>4s}" for c in CELLS) for n, a in enumerate(s)]
    flip = [c for c in CELLS if sgn(s[0][c]) != sgn(s[1][c])]
    keep = [c for c in CELLS if c not in flip]
    txt += ["", "cells whose sign changes under one Tri (F): " + " ".join(map(name, flip)) + "   first index == third index: " + str([c[0] == c[2] for c in flip]),
            "cells whose sign does not change (U):       " + " ".join(map(name, keep)) + "   first index == third index: " + str([c[0] == c[2] for c in keep]), "",
            "ordered pairs (a = real part, b = imaginary part): phase m in units of 45 degrees at Tri^0, Tri^1, Tri^2, and h with m1 = h*m0 mod 8",
            "   a     b     kind   m0 m1 m2   h"]
    count, mult = {}, {}
    for a, b in itertools.permutations(CELLS, 2):
        m = [PH[(sgn(x[a]), sgn(x[b]))] for x in s]
        h = [k for k in (1, 3, 5, 7) if (k * m[0]) % 8 == m[1]][0]
        assert (h * m[1]) % 8 == m[2] and m[2] == m[0]
        kind = ("F" if a in flip else "U") + "-" + ("F" if b in flip else "U")
        count.setdefault((kind, h), 0); count[(kind, h)] += 1
        mult.setdefault(m[0], 0); mult[m[0]] += 1
        txt.append(f"   {name(a)}  {name(b)}  {kind}    {m[0]}  {m[1]}  {m[2]}    {h}")
    txt += ["", "number of ordered pairs by kind (real part - imaginary part) and multiplier h:"]
    txt += [f"   {k}  h = {h}: {n}" for (k, h), n in sorted(count.items())]
    txt += ["", "number of ordered pairs by phase m at Tri^0: " + str(dict(sorted(mult.items()))),
            "unordered pairs: U-U " + str(len(keep) * (len(keep) - 1) // 2) + ", F-F " + str(len(flip) * (len(flip) - 1) // 2) + ", F-U " + str(len(flip) * len(keep)) + ", total " + str(len(CELLS) * (len(CELLS) - 1) // 2),
            "products of the multipliers mod 8: " + str({(x, y): (x * y) % 8 for x in (1, 3, 5, 7) for y in (1, 3, 5, 7) if x <= y})]
    OUT.write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt[:8] + txt[-10:]))


if __name__ == "__main__":
    main()
