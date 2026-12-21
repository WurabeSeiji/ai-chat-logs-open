# -*- coding: utf-8 -*-
"""
基点の論文 3.2 節の確認（v1.2 への Reviewer3 の指摘 5）。整数の厳密計算。

2×2×2 の符号配列 256 通りの全てについて、スライス (M_p)_{ik} = T_{ipk} から
S = M_0 + M_1, D = M_0 - M_1 を作り、次を調べる。
 (1) S^2 = ±4I, D^2 = ∓4I（符号が互いに逆）, SD = -DS を満たす配列の数。
 (2) その配列で Tri(S) と Tri(D)（Tri は札について線形なので、混ぜた札での値）が +4 倍になる側 E_plus。
 (3) E_plus/2 が ±diag(1,-1) であるか。
 (4) Tri(T)_j = 4 * (E_plus/2) M_j (E_plus/2)^{-1} が成り立つか（一般の式）。
 (5) Tri(T)_{ijk} = 4 a_i a_k T_{ijk}, a = (1,-1) が成り立つか。
 (6) 元の札では Tri(M)_0 = ±4 M_1, Tri(M)_1 = ±4 M_0（札の入れ替え）になっているか。
乱数は使わない。
"""
import itertools
import numpy as np

def tri(T):
    # Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk
    return np.einsum('ipq,qjr,rpk->ijk', T, T, T)

I2 = np.eye(2, dtype=np.int64)
a = np.array([1, -1], dtype=np.int64)
rows = []
for bits in itertools.product([1, -1], repeat=8):
    T = np.array(bits, dtype=np.int64).reshape(2, 2, 2)
    M0, M1 = T[:, 0, :], T[:, 1, :]
    S, D = M0 + M1, M0 - M1
    S2, D2 = S @ S, D @ D
    ok = False
    for e in (1, -1):
        if np.array_equal(S2, 4 * e * I2) and np.array_equal(D2, -4 * e * I2) and np.array_equal(S @ D, -(D @ S)):
            ok = True
            eps = e
    if not ok:
        continue
    X = tri(T)
    # 混ぜた札での Tri：札について線形なので Tri_S = X_0 + X_1, Tri_D = X_0 - X_1
    XS, XD = X[:, 0, :] + X[:, 1, :], X[:, 0, :] - X[:, 1, :]
    cS = 4 if np.array_equal(XS, 4 * S) else (-4 if np.array_equal(XS, -4 * S) else None)
    cD = 4 if np.array_equal(XD, 4 * D) else (-4 if np.array_equal(XD, -4 * D) else None)
    Eplus = S if cS == 4 else D           # 2 倍したまま（成分は 0, ±2）
    # (E/2)^{-1} = E/2（(E/2)^2 = +I の側）。4*(E/2) M (E/2) = E M E
    is_plus_side_square_plus = np.array_equal(Eplus @ Eplus, 4 * I2)
    conj = np.stack([Eplus @ M0 @ Eplus, Eplus @ M1 @ Eplus], axis=1)      # = 4 (E/2) M_j (E/2)^{-1}
    general_ok = np.array_equal(X, conj)
    diag_ok = np.array_equal(Eplus, 2 * np.diag(a)) or np.array_equal(Eplus, -2 * np.diag(a))
    basis_form_ok = np.array_equal(X, 4 * np.einsum('i,k,ijk->ijk', a, a, T))
    swap = None
    for s in (1, -1):
        if np.array_equal(X[:, 0, :], 4 * s * M1) and np.array_equal(X[:, 1, :], 4 * s * M0):
            swap = s
    rows.append((bits, eps, cS, cD, 'S' if cS == 4 else 'D', is_plus_side_square_plus, diag_ok, general_ok, basis_form_ok, swap,
                 (Eplus // 2).tolist()))

print("256 通りのうち、S^2=±4I, D^2=∓4I, SD=-DS を満たす配列の数:", len(rows))
print("配列(T_000..T_111) | S^2の符号 | Tri(S)/S | Tri(D)/D | +4 の側 | その2乗=+4I | E_plus/2=±diag(1,-1) | Tri=4(E/2)M(E/2)^-1 | Tri=4 a_i a_k T | 元の札: Tri(M)_0=4s M_1, Tri(M)_1=4s M_0 の s | E_plus/2")
for r in rows:
    print(r[0], '|', r[1], '|', r[2], '|', r[3], '|', r[4], '|', r[5], '|', r[6], '|', r[7], '|', r[8], '|', r[9], '|', r[10])
print("全ての配列で E_plus/2 = ±diag(1,-1):", all(r[6] for r in rows))
print("全ての配列で Tri(T)_j = 4 (E_plus/2) M_j (E_plus/2)^{-1}:", all(r[7] for r in rows))
print("全ての配列で Tri(T)_ijk = 4 a_i a_k T_ijk:", all(r[8] for r in rows))
print("全ての配列で元の札では 2 枚の入れ替え（符号 s つき）:", all(r[9] is not None for r in rows))

# 反例（Reviewer3 の例）：S^2 = 4I, D^2 = -4I, SD = -DS だが、Tri はマスの位置を動かす
M0 = np.array([[0, 2], [0, 0]], dtype=np.int64); M1 = np.array([[0, 0], [2, 0]], dtype=np.int64)
T = np.stack([M0, M1], axis=1)
S, D = M0 + M1, M0 - M1
X = tri(T)
print("反例 M_0=[[0,2],[0,0]], M_1=[[0,0],[2,0]]: S^2 =", (S @ S).tolist(), " D^2 =", (D @ D).tolist(), " SD=-DS:", np.array_equal(S @ D, -(D @ S)))
print("  Tri(M)_0 =", X[:, 0, :].tolist(), " Tri(M)_1 =", X[:, 1, :].tolist())
print("  Tri = c a_i a_k T の形か（c は任意の整数、a=(1,-1)）:", any(np.array_equal(X, c * np.einsum('i,k,ijk->ijk', a, a, T)) for c in range(-64, 65)))
print("  Tri(T)_j = (E_plus) M_j (E_plus)^{-1} の定数倍か（E_plus = S, S^2 = 4I なので S M_j S = 4 (S/2) M_j (S/2)^{-1}）:",
      np.array_equal(X, np.stack([S @ M0 @ S, S @ M1 @ S], axis=1)) or np.array_equal(X, 2 * np.stack([S @ M0 @ S, S @ M1 @ S], axis=1)), " S =", S.tolist())
