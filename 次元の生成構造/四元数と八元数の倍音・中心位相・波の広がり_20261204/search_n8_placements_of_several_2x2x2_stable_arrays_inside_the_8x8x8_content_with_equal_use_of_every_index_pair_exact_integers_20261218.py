#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""探索：8×8×8 の中身に、安定な 2×2×2 の配列を複数置く置き方（N = 8、整数の厳密計算）。2026-12-18

木原さんの指示（12/18）：「8×8×8の中身xに2×2×2を複数置くパターンを探してください」「これってN8で実験できますよ？」
『基点』の状態は「全マス 1 の区画の並び ⊗ 8×8×8 の中身 x」の直積なので、中身 x だけを N = 8 で調べればよい。

置き方：内側の添字 0〜7 を 4 つの対 {0,1}、{2,3}、{4,5}、{6,7}（番号 0〜3）に分ける。
  (a, b, c)（i の対、j の対、k の対）の 64 か所のうち、選んだ場所の 8 マスに配列 1 = (+1,+1,+1,-1,-1,-1,+1,-1) を置く。
  x = C ⊗ (配列 1)、C は 4×4×4 の 0/1 の配列。『基点』の論文の置き方は C が 1 か所だけ（(3,0,3)、(2,0,2)、(1,0,1)）。
条件 1（軸の均等）：i の対・j の対・k の対のどれも、ちょうど m 個の配列に使われる（C の 3 方向の面の和が全部 m）。
条件 2（静的）：Tri(C) = λ C、λ ≠ 0。Tri(C ⊗ X) = Tri(C) ⊗ Tri(X) なので、このとき x は配列 1 単独と同じ周期 2 で、
  0 でないマスの位置は動かず、大きさは全部同じ。
分類：static（条件 2）、moves（Tri(C) が別の位置の 0/1 配列の定数倍）、zero（Tri(C) = 0）、other（大きさが不揃いになる）。
範囲：m ごとに、条件 1 を満たす置き方を全部数え、LIMIT 個以下なら全部について Tri(C) を計算する。
  static のものは、対の並べ替え（i と k に同じ並べ替え、j に別の並べ替え：24 × 24 通り）で移り合うものを 1 つにまとめて数え、
  代表を 8×8×8 の水準で直接 Tri にかけて確かめる（同じマス・同じ大きさ・Tri(配列 1) の符号・2 歩で元の定数倍）。
乱数・割り算・正規化なし。
出力: results/<このファイル名>.txt と .tsv（static の代表の一覧）
使い方: python3 このファイル [m の上限=4] [全数で計算する置き方の数の上限=60000000]
"""
import collections
import itertools
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
ARRAY1 = np.array((1, 1, 1, -1, -1, -1, 1, -1), dtype=np.int64).reshape(2, 2, 2)
LIMIT = 60_000_000
PERMS = list(itertools.permutations(range(4)))


def tri_batch(C):
    A = np.einsum("bipq,bqjr->bipjr", C, C)
    return np.einsum("bipjr,brpk->bijk", A, C)


def tri_one(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def slices(m):
    """1 枚の面（a を固定した 4×4、行が j の対、列が k の対）に m 個置く全ての選び方。ビット 4b+c。"""
    out = []
    for comb in itertools.combinations(range(16), m):
        code = sum(1 << x for x in comb)
        bv = tuple(sum(1 for x in comb if x // 4 == b) for b in range(4))
        cv = tuple(sum(1 for x in comb if x % 4 == c) for c in range(4))
        out.append((code, bv, cv))
    return out


def uniform_tensors(m):
    """条件 1 を満たす C を、面 2 枚ずつの組み合わせを突き合わせて全部作る。戻り値：個数と、(4 枚の面の code) の生成器。"""
    S = slices(m)
    half = collections.defaultdict(list)
    for (c1, b1, k1), (c2, b2, k2) in itertools.product(S, S):
        half[(tuple(x + y for x, y in zip(b1, b2)), tuple(x + y for x, y in zip(k1, k2)))].append((c1, c2))
    total = 0
    pairs = list(half.items())
    # 各 j の対を使う配列は全部で m 個（a の 4 枚の面にわたる和）。同じく k の対も m 個。
    out_pairs = []
    for (bv, cv), L in pairs:
        nb, nc = tuple(m - x for x in bv), tuple(m - x for x in cv)
        if min(nb) < 0 or min(nc) < 0:
            continue
        R = half.get((nb, nc))
        if R:
            total += len(L) * len(R)
            out_pairs.append((L, R))

    def gen():
        for L, R in out_pairs:
            for c1, c2 in L:
                for c3, c4 in R:
                    yield (c1, c2, c3, c4)
    return total, gen


def codes_to_C(codes):
    codes = np.asarray(codes, dtype=np.int64)                       # (B, 4)
    bits = (codes[:, :, None] >> np.arange(16)[None, None, :]) & 1   # (B, a, 4b+c)
    return bits.reshape(-1, 4, 4, 4)


def classify(C):
    F = tri_batch(C)
    mx = F.reshape(len(C), -1).max(axis=1)
    mn = F.reshape(len(C), -1).min(axis=1)
    zero = (mx == 0) & (mn == 0)
    static = (~zero) & (F == mx[:, None, None, None] * C).all(axis=(1, 2, 3))
    flat = (F == 0) | (F == mx[:, None, None, None])
    moves = (~zero) & (~static) & flat.all(axis=(1, 2, 3)) & (mn >= 0)
    return zero, static, moves, mx


def canonical(C):
    best = None
    for s in PERMS:
        Cs = C[np.ix_(s, range(4), s)]
        for p in PERMS:
            key = Cs[:, p, :].tobytes()
            if best is None or key < best:
                best = key
    return best


def check_8(C):
    T = np.einsum("abc,xyz->axbycz", C, ARRAY1).reshape(8, 8, 8).astype(object)
    F = tri_one(T)
    mags = {abs(int(v)) for v, t in zip(F.reshape(-1), T.reshape(-1)) if t != 0}
    same = all((int(f) != 0) == (int(t) != 0) for f, t in zip(F.reshape(-1), T.reshape(-1)))
    X1 = tri_one(ARRAY1.astype(object))
    W = np.einsum("abc,xyz->axbycz", C, np.sign(X1.astype(np.int64))).reshape(8, 8, 8)
    sgn = same and len(mags) == 1 and all(int(f) == mags.copy().pop() * int(w) for f, w in zip(F.reshape(-1), W.reshape(-1)))
    G = tri_one(W.astype(object))
    g = {abs(int(v)) for v in G.reshape(-1) if int(v) != 0}
    back = len(g) == 1 and all(int(v) == g.copy().pop() * int(t) for v, t in zip(G.reshape(-1), T.reshape(-1)))
    return same, (mags.pop() if len(mags) == 1 else None), sgn, back


def main():
    m_max = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    global LIMIT
    LIMIT = int(sys.argv[2]) if len(sys.argv) > 2 else LIMIT
    txt = ["8x8x8 content, pairs {0,1},{2,3},{4,5},{6,7}; array 1 placed on the chosen (i-pair, j-pair, k-pair); every pair of every axis used by exactly m arrays",
           "m | arrays | cells of 512 | placements with equal use | computed | static (Tri(C) = lambda C) | moves to another 0/1 pattern | Tri = 0 | other | static up to relabeling of pairs | lambda values of the static ones"]
    rows = []
    for m in range(1, m_max + 1):
        total, gen = uniform_tensors(m)
        if total > LIMIT:
            txt.append(f"{m} | {4 * m} | {32 * m} | {total} | not computed (more than {LIMIT})")
            print(txt[-1], flush=True)
            continue
        n_static = n_moves = n_zero = 0
        lam = collections.Counter()
        reps = {}
        buf = []

        def flush():
            nonlocal n_static, n_moves, n_zero
            C = codes_to_C(buf)
            zero, static, moves, mx = classify(C)
            n_zero += int(zero.sum())
            n_moves += int(moves.sum())
            n_static += int(static.sum())
            for idx in np.nonzero(static)[0]:
                lam[int(mx[idx])] += 1
                key = canonical(C[idx])
                if key not in reps:
                    reps[key] = (C[idx].copy(), int(mx[idx]), 0)
                c, l, n = reps[key]
                reps[key] = (c, l, n + 1)
            buf.clear()

        for codes in gen():
            buf.append(codes)
            if len(buf) >= 200000:
                flush()
        if buf:
            flush()
        txt.append(f"{m} | {4 * m} | {32 * m} | {total} | all | {n_static} | {n_moves} | {n_zero} | {total - n_static - n_moves - n_zero} | {len(reps)} | {dict(sorted(lam.items()))}")
        print(txt[-1], flush=True)
        for key, (C, l, n) in sorted(reps.items(), key=lambda kv: (kv[1][1], kv[0])):
            same, mult, sgn, back = check_8(C)
            places = " ".join(f"{a}{b}{c}" for a, b, c in zip(*np.nonzero(C)))
            rows.append((m, 4 * m, l, n, same, mult, sgn, back, places))
            txt.append(f"    lambda {l}, {n} placements in this class, 8x8x8 check: same cells {same}, multiplier {mult}, sign of Tri(array 1) {sgn}, back after 2 steps {back} | places (i-pair j-pair k-pair): {places}")
    OUT.parent.mkdir(exist_ok=True)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("m\tarrays\tlambda\tplacements_in_the_class\tcheck_8_same_cells\tcheck_8_multiplier\tcheck_8_sign_is_tri_of_array_1\tcheck_8_back_after_2_steps\tplaces_i_pair_j_pair_k_pair\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print("\n".join(t for t in txt if t.startswith("    ")))


if __name__ == "__main__":
    main()
