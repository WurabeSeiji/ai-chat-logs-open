#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""探索：3×3×3 の符号配列（各マス ±1、2^27 通り）のうち、Tri の像が再び符号配列（定数倍）になるものを全部数える。2026-12-18

Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk （p,q,r ∈ {0,1,2}）。整数の厳密計算。乱数・割り算・正規化なし。
2×2×2 のときの「安定な周期 2 の配列」（256 通りのうち 8 個）と同じ問いを 3×3×3 で立てる。
  条件 A：Tri(T) の 27 マスが全部 0 でなく、絶対値が全部同じ（像が符号配列の定数倍）。
  2×2×2 で課した「成分の和が 0」は 27 マスでは成り立たない（奇数個）ので課さない。
Tri(−T) = −Tri(T) なので T[0][0][0] = +1 の 2^26 通りだけ回し、数は 2 倍して書く。
条件 A を満たした配列は、像の符号配列をたどって、周期（何歩で元の符号配列に戻るか）と毎歩の倍率を書く。
各配列と、たどり着いた先の符号配列について、3 つのベクトルの積の形 u⊗v⊗w（T_ijk = u_i v_j w_k、成分 ±1）かどうかを
  T_ijk T_000 T_000 = T_i00 T_0j0 T_00k（符号配列では積の形と同値）で判定して書く。
あわせて、全配列について「Tri(T) の絶対値の種類の数」の度数を書く（符号配列にどれだけ近いかの分布）。
出力: results/<このファイル名>.txt と .tsv（条件 A を満たした配列の一覧）
使い方: python3 このファイル [並列数=8]
"""
import collections
import concurrent.futures
import pathlib
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
CHUNK_BITS = 16
N_CHUNKS = 1 << (26 - CHUNK_BITS)
BITS = np.arange(27, dtype=np.int64)


def arrays_from_codes(codes):
    """code の第 b ビット（b = 9i+3j+k）が 1 なら −1、0 なら +1。"""
    s = 1 - 2 * ((codes[:, None] >> BITS[None, :]) & 1)
    return s.astype(np.int32).reshape(-1, 3, 3, 3)


def tri_batch(T):
    A = np.einsum("bipq,bqjr->bipjr", T, T)
    return np.einsum("bipjr,brpk->bijk", A, T)


def tri_one(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def chunk(c):
    codes = (np.arange(1 << CHUNK_BITS, dtype=np.int64) + (c << CHUNK_BITS)) << 1   # ビット 0 は 0（T[0][0][0] = +1）
    T = arrays_from_codes(codes)
    F = np.abs(tri_batch(T).reshape(-1, 27))
    F.sort(axis=1)
    kinds = 1 + (np.diff(F, axis=1) != 0).sum(axis=1)
    hist = np.bincount(kinds, minlength=28)
    ok = (kinds == 1) & (F[:, 0] != 0)
    zero_image = int(((kinds == 1) & (F[:, 0] == 0)).sum())
    return hist, [int(x) for x in codes[ok]], zero_image


def code_of(S):
    return int(sum((1 << b) for b, v in enumerate(S.reshape(27)) if v < 0))


def is_product_form(code):
    T = arrays_from_codes(np.array([code], dtype=np.int64))[0]
    return all(int(T[i][j][k]) * int(T[0][0][0]) ** 2 == int(T[i][0][0]) * int(T[0][j][0]) * int(T[0][0][k])
               for i in range(3) for j in range(3) for k in range(3))


def follow(code, limit=64):
    """像の符号配列をたどる。戻り値：(周期 または None, 倍率の列, たどった code の列)"""
    seen, mults = [code], []
    T = arrays_from_codes(np.array([code], dtype=np.int64))[0].astype(object)
    for _ in range(limit):
        F = tri_one(T)
        a = {abs(int(v)) for v in F.reshape(27)}
        if len(a) != 1 or 0 in a:
            return None, mults, seen
        m = a.pop()
        mults.append(m)
        S = np.array([[[1 if int(F[i][j][k]) > 0 else -1 for k in range(3)] for j in range(3)] for i in range(3)])
        c = code_of(S)
        if c in seen:
            return len(seen) - seen.index(c), mults, seen + [c]
        seen.append(c)
        T = S.astype(object)
    return None, mults, seen


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    t0 = time.time()
    hist = np.zeros(28, dtype=np.int64)
    found, zero_image = [], 0
    with concurrent.futures.ProcessPoolExecutor(workers) as ex:
        for n, (h, f, z) in enumerate(ex.map(chunk, range(N_CHUNKS), chunksize=4)):
            hist += h
            found += f
            zero_image += z
            if n % 128 == 127:
                print(f"{n + 1}/{N_CHUNKS} chunks  found {len(found)}  {time.time() - t0:.0f} s", flush=True)
    txt = ["3x3x3 sign arrays: 2^27 = %d in all; computed the 2^26 with T[0][0][0] = +1 (Tri(-T) = -Tri(T)); counts below are for all 2^27" % (1 << 27),
           "", "number of distinct |values| among the 27 cells of Tri(T) : number of arrays"]
    for k in range(1, 28):
        if hist[k]:
            txt.append(f"  {k:2d} : {2 * int(hist[k])}")
    txt += ["", f"arrays with Tri(T) = 0 on all 27 cells: {2 * zero_image}",
            f"arrays satisfying condition A (image is a nonzero constant times a sign array): {2 * len(found)}", ""]
    rows, per = [], collections.Counter()
    for c in sorted(found):
        period, mults, seen = follow(c)
        s = arrays_from_codes(np.array([c], dtype=np.int64))[0].reshape(27)
        back_to_self = period is not None and seen[-1] == c
        pf, pf_end = is_product_form(c), is_product_form(seen[-1])
        per[(period, tuple(mults[:4]), back_to_self, pf, pf_end)] += 1
        rows.append((c, "".join("+" if v > 0 else "-" for v in s), int(s.sum()), period, back_to_self, pf, pf_end,
                     " ".join(map(str, mults)), " ".join(map(str, seen))))
    txt.append("classification of the arrays satisfying A (counts for T[0][0][0] = +1; the other half is the negatives):")
    txt.append("  (period of the chain of sign arrays or None if the chain leaves condition A, first multipliers, chain returns to the starting array, the array is a product u(x)v(x)w, the end of the chain is a product) : count")
    for k, v in sorted(per.items(), key=str):
        txt.append(f"  {k} : {v}")
    txt.append("")
    txt.append(f"elapsed {time.time() - t0:.0f} s, workers {workers}")
    OUT.parent.mkdir(exist_ok=True)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("code\tsigns_in_order_9i_plus_3j_plus_k\tsum_of_entries\tperiod\tchain_returns_to_start\tis_product_form\tend_of_chain_is_product_form\tmultipliers\tchain_of_codes\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
