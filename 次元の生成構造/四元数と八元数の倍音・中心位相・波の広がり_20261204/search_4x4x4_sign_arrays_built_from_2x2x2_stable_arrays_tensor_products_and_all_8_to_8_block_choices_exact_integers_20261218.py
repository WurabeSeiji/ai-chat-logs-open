#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""探索：4×4×4 の符号配列のうち、2×2×2 の安定な配列から組んだものの Tri での振る舞い。整数の厳密計算。2026-12-18

Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk （p,q,r ∈ {0,1,2,3}）。乱数・割り算・正規化なし。
4×4×4 の符号配列は 2^64 通りで全数は回せない。ここで調べるのは次の 2 つ。
  第 1 部（直積）：2×2×2 の配列 A（外側）と B（内側）の直積 T[2I+a][2J+b][2K+c] = A[I][J][K]·B[a][b][c]。
     A、B はそれぞれ「安定な周期 2 の配列 8 個」か「積の形 u⊗v⊗w の符号配列 16 個」。4 通りの組み合わせを全部。
  第 2 部（区画ごとに選ぶ族）：2×2×2 の区画 8 個（I,J,K ∈ {0,1}）のそれぞれに安定な配列 8 個のどれかを置く。
     8^8 = 16,777,216 通りを全部。Tri(−T) = −Tri(T) と「配列 n の符号反転は配列 9−n」から、区画 (0,0,0) を
     配列 1〜4 に限った 4·8^7 通りを回し、数は 2 倍して書く。
     直積 A⊗B（全区画が同じ B の ±）に分解できるものと、できないもの（2 種類以上の配列の組を使う）を分けて数える。
条件 A：Tri(T) の 64 マスが全部 0 でなく絶対値が全部同じ（像が符号配列の定数倍）。
条件 A を満たした配列は像の符号配列をたどり、周期と毎歩の倍率、周期 2 のときは符号の替わるマスの数を書く。
出力: results/<このファイル名>.txt、_tensor_products.tsv、_block_family.tsv
使い方: python3 このファイル [並列数=8]
"""
import collections
import concurrent.futures
import itertools
import pathlib
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
R2 = range(2)


def tri2(T):
    return [[[sum(T[i][p][q] * T[q][j][r] * T[r][p][k] for p in R2 for q in R2 for r in R2)
              for k in R2] for j in R2] for i in R2]


def stable_period_2_arrays():
    """『基点』の論文と同じ定義（12/16 の走行プログラムと同じ式）。"""
    found = []
    for s in itertools.product((1, -1), repeat=8):
        T = [[[s[4 * i + 2 * j + k] for k in R2] for j in R2] for i in R2]
        f1 = [v for a in tri2(T) for b in a for v in b]
        if len(set(abs(v) for v in f1)) != 1 or f1[0] == 0 or sum(s) != 0:
            continue
        if "".join("x" if (x > 0) != (y > 0) else "." for x, y in zip(s, f1)) == ".x.xx.x.":
            found.append(s)
    return found


def product_form_arrays():
    out = set()
    for u in itertools.product((1, -1), repeat=2):
        for v in itertools.product((1, -1), repeat=2):
            for w in itertools.product((1, -1), repeat=2):
                out.add(tuple(u[i] * v[j] * w[k] for i in R2 for j in R2 for k in R2))
    return sorted(out, reverse=True)


STABLE = stable_period_2_arrays()
PRODUCT = product_form_arrays()
STABLE_NP = np.array(STABLE, dtype=np.int32).reshape(8, 2, 2, 2)


def tri_batch(T):
    A = np.einsum("bipq,bqjr->bipjr", T, T)
    return np.einsum("bipjr,brpk->bijk", A, T)


def tri_one(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def tensor(A, B):
    A = np.array(A, dtype=np.int64).reshape(2, 2, 2)
    B = np.array(B, dtype=np.int64).reshape(2, 2, 2)
    return np.einsum("IJK,abc->IaJbKc", A, B).reshape(4, 4, 4)


def follow(T, limit=64):
    """像の符号配列をたどる。戻り値：(周期 または None, 鎖が出発の配列に戻るか, 倍率の列, 1 歩目に符号の替わるマスの数 または None)"""
    T = np.array(T, dtype=object)
    seen, mults, flips = [tuple(int(v) for v in T.reshape(-1))], [], None
    for step in range(limit):
        F = tri_one(T)
        a = {abs(int(v)) for v in F.reshape(-1)}
        if len(a) != 1 or 0 in a:
            return None, False, mults, flips
        mults.append(a.pop())
        S = tuple(1 if int(v) > 0 else -1 for v in F.reshape(-1))
        if step == 0:
            flips = sum(1 for x, y in zip(seen[0], S) if x != y)
        if S in seen:
            return len(seen) - seen.index(S), S == seen[0], mults, flips
        seen.append(S)
        T = np.array(S, dtype=object).reshape(T.shape)
    return None, False, mults, flips


def blocks_to_array(choice):
    """choice: (B, 8) の整数（区画 4I+2J+K に置く安定な配列の番号 0〜7）→ (B,4,4,4)"""
    X = STABLE_NP[choice]                                  # (B, 8, 2,2,2) = [b, IJK, a, b, c]
    X = X.reshape(-1, 2, 2, 2, 2, 2, 2)                    # [b, I, J, K, a, bb, c]
    return X.transpose(0, 1, 4, 2, 5, 3, 6).reshape(-1, 4, 4, 4)


CHUNK = 1 << 15
TOTAL = 4 * 8 ** 7


def chunk(c):
    codes = np.arange(c * CHUNK, min((c + 1) * CHUNK, TOTAL), dtype=np.int64)
    digits = np.stack([(codes // 8 ** d) % 8 for d in range(7)], axis=1)      # 区画 1〜7
    first = (codes // 8 ** 7)[:, None]                                         # 区画 0：0〜3（配列 1〜4）
    choice = np.concatenate([first, digits], axis=1)
    F = np.abs(tri_batch(blocks_to_array(choice)).reshape(-1, 64))
    F.sort(axis=1)
    kinds = 1 + (np.diff(F, axis=1) != 0).sum(axis=1)
    ok = (kinds == 1) & (F[:, 0] != 0)
    return np.bincount(kinds, minlength=65), choice[ok].tolist(), int(((kinds == 1) & (F[:, 0] == 0)).sum())


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    t0 = time.time()
    txt = ["2x2x2 stable period-2 arrays (order of stable_period_2_arrays()):"]
    txt += [f"  {n + 1}: {s}" for n, s in enumerate(STABLE)]
    txt += [f"2x2x2 product-form sign arrays: {len(PRODUCT)}", "",
            "PART 1  tensor products  T[2I+a][2J+b][2K+c] = A[I][J][K] * B[a][b][c]",
            "  (kind of A, kind of B) -> (condition A holds, period, chain returns to start, multipliers, cells whose sign changes at step 1 of 64) : number of pairs (A, B)"]
    rows1 = []
    for ka, LA in (("stable", STABLE), ("product", PRODUCT)):
        for kb, LB in (("stable", STABLE), ("product", PRODUCT)):
            cnt = collections.Counter()
            for na, A in enumerate(LA):
                for nb, B in enumerate(LB):
                    period, back, mults, flips = follow(tensor(A, B))
                    key = (period is not None, period, back, tuple(mults[:3]), flips)
                    cnt[key] += 1
                    rows1.append((ka, na + 1, kb, nb + 1, period, back, " ".join(map(str, mults)), flips))
            for k, v in sorted(cnt.items(), key=str):
                txt.append(f"  ({ka}, {kb}) -> {k} : {v}")
    # 積の形で Tri が 0 になる場合（u·w = 0）は follow が条件 A 不成立として返す。その内訳を書く
    zero = sum(1 for B in PRODUCT if not np.any(tri_one(np.array(B, dtype=object).reshape(2, 2, 2))))
    txt += [f"  2x2x2 product-form arrays with Tri = 0 (u.w = 0): {zero} of {len(PRODUCT)}", ""]

    hist = np.zeros(65, dtype=np.int64)
    found, zero_image = [], 0
    n_chunks = (TOTAL + CHUNK - 1) // CHUNK
    with concurrent.futures.ProcessPoolExecutor(workers) as ex:
        for n, (h, f, z) in enumerate(ex.map(chunk, range(n_chunks), chunksize=2)):
            hist += h
            found += f
            zero_image += z
            if n % 32 == 31:
                print(f"{n + 1}/{n_chunks} chunks  found {len(found)}  {time.time() - t0:.0f} s", flush=True)
    txt += ["PART 2  one of the 8 stable arrays in each of the 8 blocks: 8^8 = %d in all; computed the 4*8^7 with block (0,0,0) in arrays 1-4; counts are for all 8^8" % (8 ** 8),
            "  number of distinct |values| among the 64 cells of Tri(T) : number of arrays"]
    for k in range(1, 65):
        if hist[k]:
            txt.append(f"    {k:2d} : {2 * int(hist[k])}")
    txt += [f"  arrays with Tri(T) = 0 on all 64 cells: {2 * zero_image}",
            f"  arrays satisfying condition A: {2 * len(found)}",
            "  classification (counts for block (0,0,0) in arrays 1-4; the other half is the negatives):",
            "    (all blocks are +- one array = tensor product, number of +-pairs of stable arrays used, period, chain returns to start, multipliers, cells whose sign changes at step 1) : count"]
    cnt, rows2 = collections.Counter(), []
    for ch in found:
        T = blocks_to_array(np.array([ch], dtype=np.int64))[0]
        period, back, mults, flips = follow(T)
        pairs = len({min(c, 7 - c) for c in ch})
        key = (pairs == 1, pairs, period, back, tuple(mults[:3]), flips)
        cnt[key] += 1
        rows2.append((" ".join(str(c + 1) for c in ch), pairs == 1, pairs, period, back, " ".join(map(str, mults)), flips))
    for k, v in sorted(cnt.items(), key=str):
        txt.append(f"    {k} : {v}")
    txt += ["", f"elapsed {time.time() - t0:.0f} s, workers {workers}"]
    OUT.parent.mkdir(exist_ok=True)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    with open(str(OUT) + "_tensor_products.tsv", "w", encoding="utf-8") as f:
        f.write("kind_of_A\tA\tkind_of_B\tB\tperiod\tchain_returns_to_start\tmultipliers\tcells_whose_sign_changes_at_step_1\n")
        for r in rows1:
            f.write("\t".join(str(x) for x in r) + "\n")
    with open(str(OUT) + "_block_family.tsv", "w", encoding="utf-8") as f:
        f.write("stable_array_number_in_blocks_000_001_010_011_100_101_110_111\tis_tensor_product\tpairs_of_stable_arrays_used\tperiod\tchain_returns_to_start\tmultipliers\tcells_whose_sign_changes_at_step_1\n")
        for r in rows2:
            f.write("\t".join(str(x) for x in r) + "\n")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
