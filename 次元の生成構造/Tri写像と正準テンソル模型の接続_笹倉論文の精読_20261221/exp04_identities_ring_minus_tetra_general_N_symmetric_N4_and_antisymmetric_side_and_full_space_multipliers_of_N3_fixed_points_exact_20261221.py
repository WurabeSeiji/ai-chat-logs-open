#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""実験 4（2026-12-21）：恒等式の一般の N への確認、反対称の側、N = 3 の固定点の全空間での倍率

[A] 完全対称な P（N = 4、独立成分 20 個）で、実験 1 の恒等式を記号の厳密計算で確かめる。
    (1) Σ_{a,b} Tr[M^a, M^b]^2 = 2 (tetra - ring)、M^(a)_bc = P_abc
    (2) grad tetra = 4 Tri(P)、grad ring = 4 Sym(P·K)、K_ab = P_acd P_bcd
    一般の N の証明は論文に手で書く（添字の数え方）。このプログラムは N = 4 での独立な確認である。
[B] 完全反対称な P（Λ^3、N = 4, 5, 6）で、Σ Tr[M^a, M^b]^2 を tetra と ring で表す係数を求める
    （Σ Tr[M^a,M^b]^2 - (α tetra + β ring) が多項式として 0 になる α, β を、係数比較の連立一次方程式で厳密に求める）。
[C] 実験 2 で求めた N = 3 の固定点（S3 不変部分空間の中の点）について、完全対称なテンソルの全空間（10 次元）での
    DTri の固有値 / lam（規格化した写像 F の倍率。動径方向の 3 を含む）。部分空間の中では反発の向きが無かった点が、
    全空間では鞍かどうかを見る。
乱数・浮動小数点・規格化は使わない（倍率の計算で lam で割るのは F の定義そのもの）。
出力：results/<このファイル名>.txt
"""
import hashlib, itertools, pathlib, time
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
LOG = []


def say(s=""):
    print(s, flush=True); LOG.append(s)


def sym_tensor(N, name):
    idx = list(itertools.combinations_with_replacement(range(N), 3))
    v = {i: sp.Symbol(f"{name}{''.join(map(str, i))}") for i in idx}
    P = [[[v[tuple(sorted((a, b, c)))] for c in range(N)] for b in range(N)] for a in range(N)]
    return P, [v[i] for i in idx], idx


def asym_tensor(N, name):
    idx = list(itertools.combinations(range(N), 3))
    v = {i: sp.Symbol(f"{name}{''.join(map(str, i))}") for i in idx}
    P = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in idx:
        for perm in itertools.permutations(range(3)):
            key = tuple(i[p] for p in perm)
            sign = sp.combinatorics.Permutation(list(perm)).signature()
            P[key[0]][key[1]][key[2]] = sign * v[i]
    return P, [v[i] for i in idx], idx


def tri(P, N):
    return [[[sp.expand(sum(P[i][p][q] * P[q][j][r] * P[r][p][k] for p in range(N) for q in range(N) for r in range(N)))
              for k in range(N)] for j in range(N)] for i in range(N)]


def Kmat(P, N):
    return [[sp.expand(sum(P[a][c][d] * P[b][c][d] for c in range(N) for d in range(N))) for b in range(N)] for a in range(N)]


def ring(P, N):
    K = Kmat(P, N)
    return sp.expand(sum(K[a][b] * K[b][a] for a in range(N) for b in range(N)))


def tetra(P, N, T=None):
    T = T or tri(P, N)
    return sp.expand(sum(P[i][j][k] * T[i][j][k] for i in range(N) for j in range(N) for k in range(N)))


def comm_sum(P, N):
    M = [sp.Matrix(N, N, lambda b, c: P[a][b][c]) for a in range(N)]
    return sp.expand(sum(((M[a] * M[b] - M[b] * M[a]) ** 2).trace() for a in range(N) for b in range(N)))


t0 = time.time()
say("実験 4：恒等式の一般の N への確認、反対称の側、N = 3 の固定点の全空間での倍率")
say(f"sympy {sp.__version__}")
say("=" * 78)

# ---------------------------------------------------------------- [A]
N = 4
P, vars_, idx = sym_tensor(N, "p")
T = tri(P, N)
te, ri, cs = tetra(P, N, T), ring(P, N), comm_sum(P, N)
say(f"[A] 完全対称、N = {N}（独立成分 {len(vars_)} 個）")
say(f"    (1) Σ Tr[M^a,M^b]^2 - 2(tetra - ring) = 0 : {sp.expand(cs - 2 * (te - ri)) == 0}")
# 勾配：独立成分 v（多重度 m = 置換の数）について d f / d v = m * (grad f)_{代表の添字}
K = Kmat(P, N)
PK = [[[sum(P[i][j][l] * K[l][k] for l in range(N)) for k in range(N)] for j in range(N)] for i in range(N)]
ok_t, ok_r = True, True
for v, i in zip(vars_, idx):
    m = len(set(itertools.permutations(i)))
    a, b, c = i
    symPK = sp.Rational(1, 6) * sum(PK[x][y][z] for x, y, z in itertools.permutations((a, b, c)))
    ok_t = ok_t and sp.expand(sp.diff(te, v) - m * 4 * T[a][b][c]) == 0
    ok_r = ok_r and sp.expand(sp.diff(ri, v) - m * 4 * symPK) == 0
say(f"    (2) grad tetra = 4 Tri(P) : {ok_t}")
say(f"        grad ring  = 4 Sym(P·K) : {ok_r}")
sym_ok = all(sp.expand(T[a][b][c] - T[x][y][z]) == 0 for a, b, c in itertools.product(range(N), repeat=3)
             for x, y, z in [(b, a, c), (a, c, b)])
say(f"    Tri(P) は完全対称 : {sym_ok}")

# ---------------------------------------------------------------- [B]
say("")
say("[B] 完全反対称（Λ^3）で、Σ Tr[M^a,M^b]^2 = α tetra + β ring となる α, β")
al, be = sp.symbols("alpha beta")
for N in (4, 5, 6):
    P, vars_, idx = asym_tensor(N, "q")
    te, ri, cs = tetra(P, N), ring(P, N), comm_sum(P, N)
    poly = sp.Poly(sp.expand(cs - al * te - be * ri), *vars_)
    sol = sp.solve(poly.coeffs(), [al, be], dict=True)
    say(f"    N = {N}（独立成分 {len(vars_)} 個）: 解 = {sol}")
    Tq = tri(P, N)
    asym_ok = all(sp.expand(Tq[a][b][c] + Tq[b][a][c]) == 0 and sp.expand(Tq[a][b][c] + Tq[a][c][b]) == 0
                  for a, b, c in itertools.product(range(N), repeat=3))
    say(f"        Tri(P) は完全反対称 : {asym_ok}、tetra = <P, Tri(P)> : {sp.expand(te - sum(P[i][j][k] * Tq[i][j][k] for i in range(N) for j in range(N) for k in range(N))) == 0}")

# ---------------------------------------------------------------- [C]
say("")
say("[C] N = 3 の固定点（S3 不変部分空間の点）の、完全対称なテンソルの全空間（10 次元）での倍率 = DTri の固有値 / lam")
N = 3
P, vars_, idx = sym_tensor(N, "p")
T = tri(P, N)
# 独立成分の座標で DTri を表す：v_i の像は Tri の代表成分 T[i]。正規直交でない座標だが、固有値は座標によらない。
J = sp.Matrix([[sp.diff(T[a][b][c], v) for v in vars_] for (a, b, c) in idx])
points = {
    "(1,1,1)：1 点（v = (1,1,1)）": (1, 1, 1),
    "(1,0,0)：同じ重みの 3 点（標準基底）": (1, 0, 0),
    "(1,2/5,-4/5)：B = 0 の 3 点目": (1, sp.Rational(2, 5), sp.Rational(-4, 5)),
    "(1,-1/2,-1/8)：B ≠ 0": (1, sp.Rational(-1, 2), sp.Rational(-1, 8)),
    "(0,0,1)：B ≠ 0": (0, 0, 1),
}
for name, (u1, u2, u3) in points.items():
    sub = {}
    for v, (a, b, c) in zip(vars_, idx):
        k = len({a, b, c})
        sub[v] = u1 if k == 1 else (u2 if k == 2 else u3)
    a0 = next((a, b, c) for (a, b, c), v in zip(idx, vars_) if sub[v] != 0)
    lamv = sp.nsimplify(T[a0[0]][a0[1]][a0[2]].subs(sub) / sub[vars_[idx.index(a0)]])
    fixed = all(sp.expand(T[a][b][c].subs(sub) - lamv * sub[v]) == 0 for (a, b, c), v in zip(idx, vars_))
    m = sp.symbols("m")
    cp = sp.factor((J.subs(sub) - m * lamv * sp.eye(len(vars_))).det())
    say(f"    {name}: Tri(P) = lam P : {fixed}, lam = {lamv}")
    say(f"        det(DTri - m lam I) = {cp}")

sha = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
say("")
say("program sha256: " + sha)
say(time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s")
OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
