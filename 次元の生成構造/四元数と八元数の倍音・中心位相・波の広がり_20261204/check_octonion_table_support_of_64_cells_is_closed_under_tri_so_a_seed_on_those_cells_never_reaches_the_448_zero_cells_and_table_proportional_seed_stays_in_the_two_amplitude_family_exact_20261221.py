# -*- coding: utf-8 -*-
"""
毎歩の種の論文 v1.2 への Reviewer3 の指摘 10 の確認。整数の厳密計算。乱数は使わない。

(1) 八元数の積表 O_8 の 0 でない 64 マスの集合 S について、
    (i,p,q), (q,j,r), (r,p,k) が 3 つとも S にあるような全ての組で (i,j,k) が S にあるかを、全数で調べる。
    成り立てば、S の上にだけ値を持つどんな配列 T についても Tri(T) は S の上にだけ値を持つ
    （Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk の各項は、3 つの因子が全て 0 でないときだけ 0 でない）。
    したがって、表の 64 マスだけに足す種は、表で 0 の 448 マスに値を入れない。
(2) 3 つの異なる配列でも同じ（Tri(X,Y,Z) の台が S に入る）ことは (1) と同じ条件である。
(3) 表に比例する種について：12/16 の計算（check_tri_on_octonion_table_split_by_sign_of_tri_and_thin_table_seed_...）が
    示した 2 つの振幅の族 alpha*A + beta*B（A は Tri = +6×表 の 56 マス、B は −6×表 の 8 マス）が Tri で閉じること、
    表 = A + B がこの族にあることを、ここでも確かめる。表に比例する種を毎歩足しても、状態はこの 2 次元の族を出ない。
(4) 参考：S の上の一般の配列の例（マスごとに異なる整数 1..64 を表の符号つきで置いたもの）で Tri の台が S に入ることを直接計算する。
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "三次元正方配列の積と自己無撞着_20261127"))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

N = 8
T = make_mult_table(N)
S = {(i, j, k) for i in range(N) for j in range(N) for k in range(N) if T[i][j][k] != 0}
print("表の 0 でないマスの数:", len(S), " 値の集合:", sorted({T[i][j][k] for (i, j, k) in S}))

# (1) 全数
n_terms = 0
bad = 0
by_ip = {}
for (i, p, q) in S:
    by_ip.setdefault(q, []).append((i, p))
by_q = {}
for (q, j, r) in S:
    by_q.setdefault(q, []).append((j, r))
by_rp = {}
for (r, p, k) in S:
    by_rp.setdefault((r, p), []).append(k)
for q in range(N):
    for (i, p) in by_ip.get(q, []):
        for (j, r) in by_q.get(q, []):
            for k in by_rp.get((r, p), []):
                n_terms += 1
                if (i, j, k) not in S:
                    bad += 1
print("(1) 3 因子とも S にある項の数:", n_terms, " そのうち (i,j,k) が S に無いもの:", bad)
print("    => S の上の配列の Tri は S の上にだけ値を持つ:", bad == 0)

def tri3(X, Y, Z):
    R = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for p in range(N):
            for q in range(N):
                x = X[i][p][q]
                if x == 0:
                    continue
                for j in range(N):
                    for r in range(N):
                        y = Y[q][j][r]
                        if y == 0:
                            continue
                        for k in range(N):
                            z = Z[r][p][k]
                            if z:
                                R[i][j][k] += x * y * z
    return R

# (3) 2 つの振幅の族
R = tri3(T, T, T)
A = [[[T[i][j][k] if R[i][j][k] == 6 * T[i][j][k] else 0 for k in range(N)] for j in range(N)] for i in range(N)]
B = [[[T[i][j][k] - A[i][j][k] for k in range(N)] for j in range(N)] for i in range(N)]
nA = sum(1 for i in range(N) for j in range(N) for k in range(N) if A[i][j][k])
nB = sum(1 for i in range(N) for j in range(N) for k in range(N) if B[i][j][k])
print("(3) A のマス:", nA, " B のマス:", nB, " 表 = A + B")
closed = True
for (al, be) in [(1, 1), (1, -1), (2, 3), (-5, 7), (3, 0), (0, 4)]:
    X = [[[al * A[i][j][k] + be * B[i][j][k] for k in range(N)] for j in range(N)] for i in range(N)]
    Y = tri3(X, X, X)
    # Y = a2*A + b2*B か
    a2 = None; b2 = None; ok = True
    for i in range(N):
        for j in range(N):
            for k in range(N):
                if A[i][j][k]:
                    v = Y[i][j][k] // A[i][j][k]
                    if Y[i][j][k] != v * A[i][j][k] or (a2 is not None and v != a2): ok = False
                    a2 = v
                elif B[i][j][k]:
                    v = Y[i][j][k] // B[i][j][k]
                    if Y[i][j][k] != v * B[i][j][k] or (b2 is not None and v != b2): ok = False
                    b2 = v
                elif Y[i][j][k] != 0:
                    ok = False
    pred_a = 5 * al ** 3 + al * be ** 2
    pred_b = -7 * al ** 2 * be + be ** 3
    print(f"    (alpha, beta) = ({al}, {be}) -> ({a2}, {b2})  族の中: {ok}  式 (5a^3 + ab^2, -7a^2 b + b^3) = ({pred_a}, {pred_b})  一致: {a2 == pred_a and b2 == pred_b}")
    closed = closed and ok and a2 == pred_a and b2 == pred_b
print("    => 族 alpha*A + beta*B は Tri で閉じる（試した 6 組で）:", closed)
print("    表に比例する種 c*(A + B) を足すと (alpha, beta) -> (alpha + c, beta + c) で、族の中にとどまる。")

# (4) 例
vals = {}
n = 0
for (i, j, k) in sorted(S):
    n += 1
    vals[(i, j, k)] = n * T[i][j][k]
X = [[[vals.get((i, j, k), 0) for k in range(N)] for j in range(N)] for i in range(N)]
Y = tri3(X, X, X)
outside = sum(1 for i in range(N) for j in range(N) for k in range(N) if Y[i][j][k] != 0 and (i, j, k) not in S)
inside = sum(1 for (i, j, k) in S if Y[i][j][k] != 0)
print("(4) 64 マスに ±1..±64 を置いた配列の Tri：S の外で 0 でないマス", outside, " S の中で 0 でないマス", inside)
