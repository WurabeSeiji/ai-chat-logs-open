#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""実験 7（2026-12-22）：v1.1 への AI 査読（XSci の v2 への 3 本）の指摘の確認

[A] 指摘（AI Review by XSci）：N = 3 の S3 不変部分空間の固定点は、O(3) の残りの対称性で同一視していない。
    鏡映 H = I - (2/3) v v^T（v = (1,1,1)）は直交行列で、全ての座標の置換と可換なので、S3 不変部分空間を自身に写す。
    H が部分空間に引き起こす 3×3 の行列を求め、実験 2 の 7 個の解（射影的）がどう写り合うか、
    [NSS14] の 4 つの面 L1〜L4 がどう写るか、M(v) = α I + β v v^T の係数 (α, β) がどう写るかを確かめる。
    あわせて、O(3) で不変な量 λ/‖P‖^2 と B/‖P‖^4 を全ての解について求める（論文の表に載せる）。
[B] N = 2 の 5 つの固定点が O(2) で何種類か。正 8 角形の二面体群（45° ごとの回転と鏡映、成分は √2/2 を含む厳密な数）
    の像として、ゲージ P_112 = 0 の 5 点がどう写り合うかを調べる。
[C] 指摘（AI Review by XSci、v1.1 の 7.4 節の不完全な点）：同じ重みの 3 点の配位の全空間での倍率 1 の向き 6 本のうち、
    回転でない 3 本は何か。重み 1 の点の集まり P = Σ_{s∈S} e_s^3 での DTri(P)/λ を、完全対称なテンソルの座標
    p_w（w は添字の昇順の組）の基底の上で厳密に求め、どの座標が倍率 3・1・0 をもつかを読む。
    N = 3 の |S| = 3 と、N = 4 の |S| = 1, 2, 3, 4。論文には一般の N の手での証明を書く。
[D] ランク 1 の配位 P = e_1^3 の全空間での倍率（N = 2, 3, 4）。0 と 1（回転の向き N-1 本）と動径の 3 だけであること。
    N = 2 では、同じ重みの 2 点の配位の全空間（4 次元）での倍率も求める。
[E] 指摘（Reviewer3）：仮説 7.3（対称性で動かない部分空間の中で反発しない固定点は B = 0 の上）は N = 3 で既に破れる。
    (i) P = (0,0,1)（P_123 だけ）は、符号の反転 diag(-1,-1,1), diag(1,-1,-1) と巡回置換が生成する群 A4 で動かず、
        A4 で動かない完全対称なテンソルの空間は 1 次元であること（接方向が無い）。
    (ii) τ(u1,u2,u3) = (-u1, u3, -u2) で動かない部分空間が {P_122 = -P_133 = a, P_123 = b} の 2 次元で、
        Tri = (a^2 + b^2) P となること、この族が e_1 のまわりの回転の軌道であること（倍率 1 は回転の向き）。
乱数・規格化は使わない（倍率の計算で λ で割るのは F の定義そのもの）。浮動小数点は、[A] で 3 次式の族の点（エ）の
値を確認のために数値 30 桁で表示するところだけ（値そのものは終結式で求めた有理数係数の多項式の根として出す）。
出力：results/<このファイル名>.txt
"""
import hashlib, itertools, pathlib, time
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
LOG = []


def say(s=""):
    print(s, flush=True); LOG.append(s)


def zeros(N):
    return [[[sp.Integer(0)] * N for _ in range(N)] for _ in range(N)]


def sandwich(A, B, C, N):
    """Σ_pqr A_ipq B_qjr C_rpk"""
    return [[[sp.expand(sum(A[i][p][q] * B[q][j][r] * C[r][p][k] for p in range(N) for q in range(N) for r in range(N)))
              for k in range(N)] for j in range(N)] for i in range(N)]


def tri(P, N):
    return sandwich(P, P, P, N)


def act(O, P, N):
    """(O·P)_ijk = O_ia O_jb O_kc P_abc"""
    return [[[sp.expand(sum(O[i, a] * O[j, b] * O[k, c] * P[a][b][c]
                            for a in range(N) for b in range(N) for c in range(N)))
              for k in range(N)] for j in range(N)] for i in range(N)]


def norm2(P, N):
    return sp.expand(sum(P[i][j][k] ** 2 for i in range(N) for j in range(N) for k in range(N)))


def B_of(P, N):
    """B = ring - tetra"""
    K = [[sum(P[a][c][d] * P[b][c][d] for c in range(N) for d in range(N)) for b in range(N)] for a in range(N)]
    ring = sum(K[a][b] * K[b][a] for a in range(N) for b in range(N))
    T = tri(P, N)
    tetra = sum(P[i][j][k] * T[i][j][k] for i in range(N) for j in range(N) for k in range(N))
    return sp.expand(ring - tetra)


def sym_basis(N):
    idx = list(itertools.combinations_with_replacement(range(N), 3))
    basis = []
    for w in idx:
        E = zeros(N)
        for perm in set(itertools.permutations(w)):
            E[perm[0]][perm[1]][perm[2]] = sp.Integer(1)
        basis.append(E)
    return idx, basis


def jac_on_sym(P, N, lam):
    """完全対称なテンソルの座標 p_w の上の DTri(P)/λ（行：像の座標、列：基底）"""
    idx, basis = sym_basis(N)
    cols = []
    for E in basis:
        D = [sandwich(E, P, P, N), sandwich(P, E, P, N), sandwich(P, P, E, N)]
        img = [sp.nsimplify(sum(Dm[w[0]][w[1]][w[2]] for Dm in D) / lam) for w in idx]
        cols.append(img)
    return idx, sp.Matrix(cols).T


# ------------------------------------------------------------------ N = 3 の S3 不変部分空間
x1, x2, x3 = sp.symbols("x1 x2 x3")


def P_of(a1, a2, a3):
    P = zeros(3)
    for a, b, c in itertools.product(range(3), repeat=3):
        k = len({a, b, c})
        P[a][b][c] = sp.sympify(a1 if k == 1 else (a2 if k == 2 else a3))
    return P


def coords(P):
    return (P[0][0][0], P[0][1][1], P[0][1][2])


t0 = time.time()
say("実験 7：v1.1 への AI 査読（XSci の v2 への 3 本）の指摘の確認")
say(f"sympy {sp.__version__}")
say("=" * 78)

# ---------------------------------------------------------------- [A]
say("[A] 鏡映 H = I - (2/3) v v^T による S3 不変部分空間の点の同一視")
v = sp.Matrix([1, 1, 1])
H = sp.eye(3) - sp.Rational(2, 3) * v * v.T
say(f"    H = {H.tolist()}")
say(f"    H^T H = I : {H.T * H == sp.eye(3)}、det H = {H.det()}、H v = {list(H * v)}")
perm_mats = [sp.Matrix(3, 3, lambda i, j: 1 if g[j] == i else 0) for g in itertools.permutations(range(3))]
say(f"    全ての置換行列と可換 : {all(H * Pm == Pm * H for Pm in perm_mats)}")
Psym = P_of(x1, x2, x3)
HP = act(H, Psym, 3)
# 像が S3 不変部分空間にあるか（同じ型の成分が等しいか）
inside = all(sp.expand(HP[a][b][c] - P_of(*coords(HP))[a][b][c]) == 0
             for a, b, c in itertools.product(range(3), repeat=3))
AH = sp.Matrix([[sp.diff(e, s) for s in (x1, x2, x3)] for e in coords(HP)])
say(f"    H・P は S3 不変部分空間にある : {inside}")
say(f"    部分空間の座標 (x1,x2,x3) の上の H の行列 A_H = {AH.tolist()}、A_H^2 = I : {AH * AH == sp.eye(3)}")

t = sp.symbols("t")
q = 244 * t**3 + 339 * t**2 + 129 * t + 17
pts = [("(1,1,1)", (1, 1, 1)), ("(1,0,0)", (1, 0, 0)), ("(1,2/5,-4/5)", (1, sp.Rational(2, 5), sp.Rational(-4, 5))),
       ("(1,-1/2,-1/8)", (1, sp.Rational(-1, 2), sp.Rational(-1, 8))), ("(0,0,1)", (0, 0, 1)),
       ("(1,(2t+1)/3,t)", (1, (2 * t + 1) / 3, t)), ("(1,-1/2,1)", (1, sp.Rational(-1, 2), 1))]


def red(e):
    e = sp.together(sp.expand(e))
    n, d = sp.fraction(e)
    return sp.rem(sp.expand(n), q, t) if n.has(t) else sp.expand(n)


def proj_eq(p, r):
    return all(red(p[i] * r[j] - p[j] * r[i]) == 0 for i in range(3) for j in range(3))


say("    7 個の解の H による像（射影的に、どの解に写るか）：")
for nm, p in pts:
    img = tuple(sp.expand(sum(AH[i, j] * p[j] for j in range(3))) for i in range(3))
    hit = [nm2 for nm2, r in pts if proj_eq(img, r)]
    say(f"        {nm} → {tuple(sp.factor(c) for c in img)}  = {hit}")
planes = {"L1": -x1 + 3 * x2 - 2 * x3, "L2": x1 + 6 * x2 + 2 * x3, "L3": 2 * x2 + x3, "L4": -x1 + x3}
sub = {x1: AH[0, :].dot([x1, x2, x3]), x2: AH[1, :].dot([x1, x2, x3]), x3: AH[2, :].dot([x1, x2, x3])}
say("    面の H による引き戻し L_i(A_H x)（L_i の何倍か）：")
for nm, e in planes.items():
    pulled = sp.expand(e.subs(sub, simultaneous=True))
    ratio = sp.simplify(pulled / e)
    say(f"        {nm}: L(A_H x) = {pulled}  → {nm} の {ratio} 倍" if ratio.is_number else f"        {nm}: L(A_H x) = {pulled}（{nm} の定数倍でない）")
# M(v) = α I + β v v^T の係数
alpha, beta = x1 - x3, 2 * x2 + x3
say(f"    M(v) の係数 (α, β) = (x1 - x3, 2 x2 + x3) の H による像：(α', β') = "
    f"({sp.expand(alpha.subs(sub, simultaneous=True))}, {sp.expand(beta.subs(sub, simultaneous=True))})")

say("    O(3) で不変な量（‖P‖^2 = 3 x1^2 + 18 x2^2 + 6 x3^2 を確かめてから使う）：")
say(f"        ‖P‖^2 = {sp.factor(norm2(Psym, 3))}")
for nm, p in pts:
    if p[0] != 1 or not any(isinstance(c, sp.Expr) and c.has(t) for c in p):
        P = P_of(*p)
        n2 = norm2(P, 3); B = B_of(P, 3); T = tri(P, 3)
        lam = sp.nsimplify(sum(T[i][j][k] * P[i][j][k] for i, j, k in itertools.product(range(3), repeat=3)) / n2)
        say(f"        {nm}: ‖P‖^2 = {n2}, λ/‖P‖^2 = {sp.nsimplify(lam / n2)}, B = {B}, B/‖P‖^4 = {sp.nsimplify(B / n2**2)}")
    else:
        P = P_of(*p)
        n2 = sp.expand(norm2(P, 3)); B = sp.expand(B_of(P, 3)); T = tri(P, 3)
        lam = sp.expand(T[0][0][0])                       # x1 = 1 なので λ = Tri の (0,0,0) 成分
        # λ/‖P‖^2 と B/‖P‖^4 を、実根 t の上の値として：分子 - r·分母 を q で割った余りが 0 になる r の多項式を終結式で求める
        r = sp.symbols("r")
        f1 = sp.factor(sp.resultant(red(lam - r * n2), q, t))
        f2 = sp.factor(sp.resultant(red(B - r * n2**2), q, t))
        say(f"        {nm}: λ/‖P‖^2 の満たす多項式 {f1}")
        say(f"                       B/‖P‖^4 の満たす多項式 {f2}")
        tr = [z for z in sp.Poly(q, t).nroots(n=30) if abs(sp.im(z)) < 1e-25][0]
        tr = sp.re(tr)
        say(f"                       実根 t = {sp.N(tr, 15)} の上の値：λ/‖P‖^2 = {sp.N((lam / n2).subs(t, tr), 15)}, "
            f"B/‖P‖^4 = {sp.N((B / n2**2).subs(t, tr), 15)}（確認のための数値 30 桁）")
say(f"    q の判別式 = {sp.discriminant(q, t)}（負なら実根は 1 個）")

# ---------------------------------------------------------------- [B]
say("")
say("[B] N = 2 の固定点（ゲージ P_112 = 0）の O(2) での同一視")
s2 = sp.sqrt(2) / 2
rots = []
for k in range(8):
    c, s = [(1, 0), (s2, s2), (0, 1), (-s2, s2), (-1, 0), (-s2, -s2), (0, -1), (s2, -s2)][k]
    R = sp.Matrix([[c, -s], [s, c]])
    rots.append((f"回転 {45 * k}°", R))
    rots.append((f"回転 {45 * k}° と鏡映 diag(1,-1)", R * sp.diag(1, -1)))


def P2(a, x, y):
    P = zeros(2)
    P[0][0][0] = sp.sympify(a); P[1][1][1] = sp.sympify(y)
    for perm in set(itertools.permutations((0, 1, 1))):
        P[perm[0]][perm[1]][perm[2]] = sp.sympify(x)
    return P


pts2 = [("(1,0,0)", (1, 0, 0)), ("(0,0,1)", (0, 0, 1)), ("(1,0,1)", (1, 0, 1)), ("(-1,0,1)", (-1, 0, 1)), ("(1,1,0)", (1, 1, 0))]


def vec2(P):
    return [P[0][0][0], P[0][0][1], P[0][1][1], P[1][1][1]]


def proj_eq_vec(a, b):
    return all(sp.simplify(a[i] * b[j] - a[j] * b[i]) == 0 for i in range(len(a)) for j in range(len(a)))


for nm, p in pts2:
    P = P2(*p)
    T = tri(P, 2); n2 = norm2(P, 2)
    lam = sp.nsimplify(sum(T[i][j][k] * P[i][j][k] for i, j, k in itertools.product(range(2), repeat=3)) / n2)
    images = []
    for gnm, R in rots:
        img = vec2(act(R, P, 2))
        for nm2, p2 in pts2:
            if nm2 != nm and proj_eq_vec(img, vec2(P2(*p2))) and nm2 not in [h for h, _ in images]:
                images.append((nm2, gnm))
    say(f"    {nm}: λ/‖P‖^2 = {sp.nsimplify(lam / n2)}, B = {B_of(P, 2)}、写り合う点 : {images}")

# ---------------------------------------------------------------- [C][D]
say("")
say("[C][D] 重み 1 の点の集まり P = Σ_{s∈S} e_s^3 の、完全対称なテンソルの全空間での DTri(P)/λ（λ = 1）")


def frame_point(N, S):
    P = zeros(N)
    for s in S:
        P[s][s][s] = sp.Integer(1)
    return P


for N, S in [(2, (0,)), (2, (0, 1)), (3, (0,)), (3, (0, 1, 2)), (4, (0,)), (4, (0, 1)), (4, (0, 1, 2)), (4, (0, 1, 2, 3))]:
    P = frame_point(N, S)
    T = tri(P, N)
    lam = T[S[0]][S[0]][S[0]]
    fixed = all(sp.expand(T[i][j][k] - lam * P[i][j][k]) == 0 for i, j, k in itertools.product(range(N), repeat=3))
    idx, J = jac_on_sym(P, N, lam)
    diag = J.is_diagonal()
    groups = {}
    for n_, w in enumerate(idx):
        groups.setdefault(J[n_, n_], []).append(w)
    say(f"    N = {N}, S = {S}: Tri(P) = λP : {fixed}, λ = {lam}, DTri/λ はこの基底で対角 : {diag}")
    for val in sorted(groups, reverse=True):
        ws = groups[val]
        say(f"        倍率 {val}（{len(ws)} 本）: " + ", ".join("p_" + "".join(str(i + 1) for i in w) for w in ws))
    cp = sp.factor(J.charpoly(sp.Symbol("m")).as_expr())
    say(f"        特性多項式 det(m I - DTri/λ) = {cp}")

# 回転の向きが倍率 1 の座標 p_iss の張る空間のどこにあるか（N = 3, S = 全部）
say("    N = 3、同じ重みの 3 点：回転の生成子 X_ab = e_a e_b^T - e_b e_a^T による δP = d/dθ (exp(θX)·P) の座標")
P = frame_point(3, (0, 1, 2))
idx, _ = sym_basis(3)
for a_, b_ in [(0, 1), (0, 2), (1, 2)]:
    X = sp.zeros(3); X[a_, b_] = 1; X[b_, a_] = -1
    th = sp.symbols("th")
    R = sp.eye(3) + th * X                       # 1 次まで（微分だけを見る）
    dP = [[[sp.diff(e, th).subs(th, 0) for e in row] for row in mat] for mat in act(R, P, 3)]
    co = {"p_" + "".join(str(i + 1) for i in w): dP[w[0]][w[1]][w[2]] for w in idx if dP[w[0]][w[1]][w[2]] != 0}
    say(f"        X_{a_ + 1}{b_ + 1}: {co}")
say("        → 回転は p_iss の反対称な組合せ（e_s を e_i に、e_i を e_s に逆向きに傾ける）。残りの 3 本は対称な組合せ"
    "（直交性を崩す傾け）である。")

# ---------------------------------------------------------------- [E]
say("")
say("[E] Reviewer3 の反例：N = 3 の対称性の部分空間")
idx, basis = sym_basis(3)
pv = sp.symbols("q0:%d" % len(idx))
Pgen = zeros(3)
for c_, E in zip(pv, basis):
    for i, j, k in itertools.product(range(3), repeat=3):
        Pgen[i][j][k] += c_ * E[i][j][k]


def invariant_subspace(gens):
    eqs = []
    for g in gens:
        gP = act(g, Pgen, 3)
        eqs += [sp.expand(gP[w[0]][w[1]][w[2]] - Pgen[w[0]][w[1]][w[2]]) for w in idx]
    sol = sp.linsolve(eqs, pv)
    return list(sol)[0]


cyc = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
A4 = [sp.diag(-1, -1, 1), sp.diag(1, -1, -1), cyc]
solA4 = invariant_subspace(A4)
free = sorted(set().union(*[sp.sympify(e).free_symbols for e in solA4]), key=str)
say(f"    (i) A4（diag(-1,-1,1), diag(1,-1,-1), 巡回置換が生成）で動かない完全対称なテンソル："
    + ", ".join(f"p_{''.join(str(i + 1) for i in w)} = {e}" for w, e in zip(idx, solA4) if e != 0)
    + f"（自由な変数 {len(free)} 個）")
P = P_of(0, 0, 1)
T = tri(P, 3)
say(f"        P = (0,0,1)：Tri(P) = P/1 の比 λ = {T[0][1][2]}, ‖P‖^2 = {norm2(P, 3)}, B = {B_of(P, 3)}")
tau = sp.Matrix([[-1, 0, 0], [0, 0, 1], [0, -1, 0]])        # τ(u1,u2,u3) = (-u1, u3, -u2)：(τu)_2 = u3, (τu)_3 = -u2
say(f"    (ii) τ の行列 = {tau.tolist()}、τ^T τ = I : {tau.T * tau == sp.eye(3)}")
solt = invariant_subspace([tau])
say("        τ で動かない完全対称なテンソル：" + ", ".join(f"p_{''.join(str(i + 1) for i in w)} = {e}" for w, e in zip(idx, solt) if e != 0))
aa, bb = sp.symbols("a b")
Pab = zeros(3)
for w, val in [((0, 1, 1), aa), ((0, 2, 2), -aa), ((0, 1, 2), bb)]:
    for perm in set(itertools.permutations(w)):
        Pab[perm[0]][perm[1]][perm[2]] = val
Tab = tri(Pab, 3)
ok = all(sp.expand(Tab[i][j][k] - (aa**2 + bb**2) * Pab[i][j][k]) == 0 for i, j, k in itertools.product(range(3), repeat=3))
say(f"        P(a,b)：p_122 = -p_133 = a, p_123 = b で Tri(P) = (a^2 + b^2) P : {ok}、‖P‖^2 = {sp.factor(norm2(Pab, 3))}、"
    f"B = {sp.factor(B_of(Pab, 3))}")
th = sp.symbols("th", real=True)
Rx = sp.Matrix([[1, 0, 0], [0, sp.cos(th), -sp.sin(th)], [0, sp.sin(th), sp.cos(th)]])
RP = act(Rx, P, 3)
say(f"        e_1 のまわりの回転 R(θ) で P = (0,0,1) を回した像：p_122 = {sp.simplify(RP[0][1][1])}, p_133 = {sp.simplify(RP[0][2][2])}, "
    f"p_123 = {sp.simplify(RP[0][1][2])}, p_111 = {sp.simplify(RP[0][0][0])}, p_222 = {sp.simplify(RP[1][1][1])}")
say("        → 族 P(a,b) は (0,0,1) の e_1 のまわりの回転の軌道（と倍率）で、部分空間の中の倍率 1 の向きは回転の向き。")

sha = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
say("")
say("program sha256: " + sha)
say(time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s")
OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
