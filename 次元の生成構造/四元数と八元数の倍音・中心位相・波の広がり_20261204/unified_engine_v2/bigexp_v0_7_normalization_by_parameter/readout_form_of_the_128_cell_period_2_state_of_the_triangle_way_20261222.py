#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：三角形ごとの正規化で、種 1 つの八元数の表から残った 128 マスの状態の中身。2026-12-22
対象: past_37_runs_triangle の N = 8 のうち、最後の状態の特異値の数が 4,4,4 のもの全部。状態は変えない（仮数 13 桁の倍精度で読む）。
  history : 保存した歩ごとの、マスの数・特異値の数・最後の状態（偶奇が同じほう）との角
  support : 128 マスの (i, j, k) の決まり。i^j^k（2 進の排他的論理和）の値の集合と、行 i ごとの (j,k) の数
  product : log2|T_ijk| = a_i + b_j + c_k と書けるか（最小二乗の残りの最大）。0 なら大きさは 3 本のベクトルの積
  signs   : 大きさを全部 1 にした符号だけの配列の特異値（最大を 1 とする）
出力: runs/past_37_runs_triangle_20261222/readout_form_of_the_128_cell_state.txt
"""
import csv, importlib
import numpy as np
R = importlib.import_module("readout_37_past_runs_none_against_triangle_what_form_is_left_20261222"); OUT = R.RUN.OUT; out = []


def parts(T, tol=1e-9):
    s = [np.linalg.svd(np.moveaxis(T, x, 0).reshape(len(T), -1), compute_uv=False) for x in range(3)]; return ",".join(str(int((w > tol * w[0]).sum())) for w in s), s


def quaternion_sign(a, b):
    """q_a q_b = s q_{a^b}、番号 0,1,2,3 = 1,i,j,k（i=1, j=2, k=3）"""
    if a == 0 or b == 0:
        return 1
    return -1 if a == b else (1 if (a, b) in ((1, 2), (2, 3), (3, 1)) else -1)


def solvable(I, bits):
    """a_i + b_j + c_k = bits (mod 2) が解けるか"""
    rows = [(1 << int(i)) | (1 << (8 + int(j))) | (1 << (16 + int(k))) | (int(b) << 24) for (i, j, k), b in zip(I, bits)]; piv = {}
    for v in rows:
        while v & 0xFFFFFF:
            h = (v & 0xFFFFFF).bit_length() - 1
            if h not in piv:
                piv[h] = v; break
            v ^= piv[h]
        else:
            if v:
                return False
    return True


def table_of(I, T, x):
    g = sorted({min(i, i ^ x) for i in range(8)}); b0 = g[1]; b1 = next(v for v in g if v not in (0, b0)); lab = {0: 0, b0: 1, b1: 2, min(b0 ^ b1, b0 ^ b1 ^ x): 3}; q = [lab[min(int(i), int(i) ^ x)] for i in range(8)]
    neg = np.array([T[tuple(c)] < 0 for c in I]); assert all(q[i] ^ q[j] ^ q[k] == 0 for i, j, k in I)
    return solvable(I, neg ^ np.array([quaternion_sign(q[i], q[j]) < 0 for i, j, _ in I])), solvable(I, neg)


for r in csv.DictReader(open(OUT / "readout_none_against_triangle.tsv"), delimiter="\t"):
    if r["N"] != "8" or r["triangle_parts"] != "4,4,4":
        continue
    d = OUT / r["run"]; ts = sorted(int(p.stem[-6:]) for p in (d / "states").glob("*.tri2")); e = ts[-1]; T, I, L = R.st(d, e); U = R.st(d, e - 1)[0]; out.append(f"\n{r['run']}")
    h, last = [], None
    for t in ts:
        X, Ix, _ = R.st(d, t); a = R.ang(X, T if (e - t) % 2 == 0 else U, False); p = parts(X)[0]; k = (len(Ix), p, "same as the last" if a < 1e-6 else "other")
        if k != last:
            h.append(f"{t}: {k[0]} cells, {k[1]}, {k[2]}"); last = k
    out.append("  history  " + " | ".join(h))
    x = sorted({int(i ^ j ^ k) for i, j, k in I}); out.append(f"  support  xor values {x}; (j,k) pairs in each i: {np.bincount(I[:, 0], minlength=8).tolist()}; every (i,j) has {sorted(set(np.bincount(I[:, 0] * 8 + I[:, 1], minlength=64).tolist()))} cells")
    A = np.zeros((len(I), 24)); A[np.arange(len(I)), I[:, 0]] = 1; A[np.arange(len(I)), 8 + I[:, 1]] = 1; A[np.arange(len(I)), 16 + I[:, 2]] = 1
    c = np.linalg.lstsq(A, L, rcond=None)[0]; out.append(f"  product  largest rest of log2|T| = a_i + b_j + c_k: {abs(A @ c - L).max():.2e}; a {np.round(c[:8] - c[:8].mean(), 3).tolist()}")
    for nm, Y in (("last", T), ("one before", U)):
        a, b = table_of(I, Y, x[-1]); out.append(f"  table    {nm}: quaternion table times a_i b_j c_k: {a}; all-plus table times a_i b_j c_k: {b}")
    S = np.sign(T); out.append("  signs    " + "; ".join("ijk"[n] + " " + np.round(w / w[0], 6).tolist().__str__() for n, w in enumerate(parts(S)[1]))); out.append(f"  one step later: same cells {bool(((T != 0) == (U != 0)).all())}, cells with the opposite sign {int((np.sign(T) != np.sign(U)).sum())}, |T| same within {abs(abs(T) / np.linalg.norm(T) - abs(U) / np.linalg.norm(U)).max():.1e}")
print("\n".join(out)); (OUT / "readout_form_of_the_128_cell_state.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
