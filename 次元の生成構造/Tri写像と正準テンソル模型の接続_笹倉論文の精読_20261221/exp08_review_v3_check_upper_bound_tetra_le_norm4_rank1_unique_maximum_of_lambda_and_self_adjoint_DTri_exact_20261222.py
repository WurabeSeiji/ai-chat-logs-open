#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""実験 8（2026-12-22）：v1.2 への AI 査読（XSci の v3 への 3 本）の指摘の確認

指摘（AI Review by XSci）：K_ab = Σ_cd P_acd P_bcd はグラム行列なので ring = Tr K^2 ≤ (Tr K)^2 = ‖P‖^4。
命題 1(a) の tetra ≤ ring と合わせると、どの N でも tetra(P) ≤ ‖P‖^4 で、固定点 Tri(P) = λP では
λ/‖P‖^2 = tetra/‖P‖^4 ≤ 1。等号はランク 1 の配位だけ。さらに Tri = (1/4)∇tetra なので、固定点は球面の上の
tetra の臨界点で、DTri はその 2 階微分（自己随伴）である。

[A] 完全対称な P（N = 2, 3, 4、成分は全て記号）について、恒等式
        ‖P‖^4 - tetra = (1/2) Σ_{a,b} Σ_{x,y} (P_ax P_by - P_ay P_bx)^2 + (1/2) Σ_{a,b} ‖[M^(a), M^(b)]‖^2
    を記号計算で確かめる（x, y は添字の対 (c,d)、M^(a)_bc = P_abc、‖·‖ はフロベニウスのノルム）。
    右辺の第 1 項は Σ_ab (K_aa K_bb - K_ab^2) をラグランジュの恒等式で書いたもの（= ‖P‖^4 - ring）、
    第 2 項は B = ring - tetra（命題 1(a)）。どちらも平方和なので ‖P‖^4 - tetra ≥ 0。
[B] 等号の場合：第 1 項が 0 ⇔ 全てのスライス P_a·· が平行、第 2 項が 0 ⇔ 全てのスライスが可換。
    N = 2, 3 で、「スライスが全て平行」な完全対称なテンソルが P = c u⊗u⊗u だけであることを、
    スライス P_a·· = v_a W（W は対称行列）と置いた連立方程式を解いて確かめる（論文には一般の N の手での証明を書く）。
[C] 既知の固定点（N = 2 の 5 点、N = 3 の S3 不変部分空間の λ≠0 の有理数の 5 点）で λ/‖P‖^2 を求め、1 以下で、
    1 になるのはランク 1 の点だけであることを確かめる（3 次式の族の点は実験 7 の値 ≈ -0.02758 を引く）。
[D] DTri(P) が自己随伴であること：完全対称なテンソルの座標 p_w の上で、内積の重み（多重度）の行列 G と
    DTri の行列 J について G J が対称行列であることを、[C] の全ての固定点と一般の記号の P（N = 2）で確かめる。
    あわせて、[C] の点で、倍率（DTri/λ の固有値、動径の 3 を除く）のうち 1 より大きいものがあるかを表示する。
[E] 指摘（Reviewer3）：4 節の「整数の基底」は「成分が整数になるように定数倍したもの」では定まらない（対角の生成子の成分に
    1/sqrt(2k(k+1)) が残る）。[K1] の実験 11 の基底のテンソルを読み、
      B_f の成分 = 4 f_abc（[g_a, g_b] = Σ f_abc g_c）、B_cc の (a, B, C) 成分 = -4 R10(g_a)_BC（ほかの並びは置換の符号つき）
    であることと、対角の生成子の係数 s_a を外に出した整数の成分 T'（T_ijk = s_i s_j s_k T'_ijk）で計算していることを確かめる。
    ノルムの 2 乗が 16·5·24 = 1920 と 16·3·3·24 = 3456（手計算）に等しいこと、Tri(B_f) = -40 B_f が
    Tri(f) = -(5/2) f の 16 倍であることも確かめる。
乱数・浮動小数点は使わない（[E] の生成子の行列は、実験 11 の複素数型の配列だが、値はガウス整数で、一致の判定は厳密）。倍率の計算で λ で割るのは F の定義そのもの。
出力：results/<このファイル名>.txt
"""
import hashlib, itertools, pathlib, sys, time
import numpy as np
import sympy as sp

K1DIR = pathlib.Path(__file__).resolve().parent.parent / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(K1DIR))
import hexagon_exp11_54d_crystal_su5_invariant_subspace_tangent_operator_in_exact_rational_arithmetic_multipliers_33over16_times_8_and_minus_21over8_20261221 as e11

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


def norm2(P, N):
    return sp.expand(sum(P[i][j][k] ** 2 for i in range(N) for j in range(N) for k in range(N)))


def tetra_of(P, N):
    T = tri(P, N)
    return sp.expand(sum(P[i][j][k] * T[i][j][k] for i in range(N) for j in range(N) for k in range(N)))


def sym_tensor(N, vals):
    """vals: 添字の昇順の組 w → 値"""
    P = zeros(N)
    for a, b, c in itertools.product(range(N), repeat=3):
        P[a][b][c] = vals[tuple(sorted((a, b, c)))]
    return P


def sym_idx(N):
    return list(itertools.combinations_with_replacement(range(N), 3))


def symbolic_P(N):
    idx = sym_idx(N)
    syms = sp.symbols(" ".join("p" + "".join(str(i + 1) for i in w) for w in idx))
    syms = syms if isinstance(syms, tuple) else (syms,)
    return sym_tensor(N, dict(zip(idx, syms))), syms


def jac_on_sym(P, N, lam):
    """完全対称なテンソルの座標 p_w の上の DTri(P)/λ（行：像の座標、列：基底）と、重みの行列 G"""
    idx = sym_idx(N)
    cols = []
    for w0 in idx:
        E = sym_tensor(N, {w: sp.Integer(1 if w == w0 else 0) for w in idx})
        D = [sandwich(E, P, P, N), sandwich(P, E, P, N), sandwich(P, P, E, N)]
        cols.append([sp.expand(sum(Dm[w[0]][w[1]][w[2]] for Dm in D) / lam) for w in idx])
    J = sp.Matrix(cols).T
    G = sp.diag(*[len(set(itertools.permutations(w))) for w in idx])   # ‖P‖^2 = Σ_w G_ww p_w^2
    return idx, J, G


t0 = time.time()
say("実験 8：v1.2 への AI 査読（XSci の v3 への 3 本）の指摘の確認 ― tetra ≤ ‖P‖^4 とランク 1 の最大性")
say(f"sympy {sp.__version__}")
say("=" * 78)

# ---------------------------------------------------------------- [A]
say("[A] 恒等式 ‖P‖^4 - tetra = (1/2)ΣΣ(P_ax P_by - P_ay P_bx)^2 + (1/2)Σ‖[M^a, M^b]‖^2（完全対称、成分は全て記号）")
for N in (2, 3, 4):
    t1 = time.time()
    P, syms = symbolic_P(N)
    pairs = list(itertools.product(range(N), repeat=2))
    lag = sp.Rational(1, 2) * sum((P[a][x[0]][x[1]] * P[b][y[0]][y[1]] - P[a][y[0]][y[1]] * P[b][x[0]][x[1]]) ** 2
                                  for a in range(N) for b in range(N) for x in pairs for y in pairs)
    M = [sp.Matrix(N, N, lambda i, j, a=a: P[a][i][j]) for a in range(N)]
    comm = sp.Rational(1, 2) * sum(sum(e ** 2 for e in (M[a] * M[b] - M[b] * M[a])) for a in range(N) for b in range(N))
    K = sp.Matrix(N, N, lambda a, b: sum(P[a][c][d] * P[b][c][d] for c in range(N) for d in range(N)))
    ring = sp.expand((K * K).trace())
    n2 = norm2(P, N); tet = tetra_of(P, N)
    ok1 = sp.expand(n2 ** 2 - ring - lag) == 0
    ok2 = sp.expand(ring - tet - comm) == 0
    ok = sp.expand(n2 ** 2 - tet - lag - comm) == 0
    say(f"    N = {N}（変数 {len(syms)} 個）：‖P‖^4 - ring = 第 1 項 : {ok1}、ring - tetra = 第 2 項（= B）: {ok2}、"
        f"恒等式 : {ok}  （{time.time() - t1:.1f} 秒）")

# ---------------------------------------------------------------- [B]
say("")
say("[B] 全てのスライス P_a·· が平行な完全対称なテンソルは P = c u⊗u⊗u だけか（N = 2, 3）")
for N in (2, 3):
    v = sp.symbols(" ".join(f"v{i + 1}" for i in range(N)))
    wsyms = {}
    W = sp.zeros(N, N)
    for i in range(N):
        for j in range(i, N):
            wsyms[(i, j)] = sp.Symbol(f"W{i + 1}{j + 1}")
            W[i, j] = W[j, i] = wsyms[(i, j)]
    # P_abc = v_a W_bc が添字 a と b の入れ替えで対称：v_a W_bc - v_b W_ac = 0
    eqs = [sp.expand(v[a] * W[b, c] - v[b] * W[a, c]) for a in range(N) for b in range(N) for c in range(N)]
    # v ≠ 0 なので、回転で v = (1, 0, ..., 0) としてよい（O(N) 共変性）。そのとき W を解く。
    sub = {v[0]: 1, **{v[i]: 0 for i in range(1, N)}}
    sol = sp.solve([e.subs(sub) for e in eqs], list(wsyms.values()), dict=True)
    say(f"    N = {N}：v = e_1 として解くと {sol}")
    Wsol = W.subs(sol[0])
    nonzero = [(a, b, c) for a, b, c in itertools.product(range(N), repeat=3)
               if sp.simplify((sp.Matrix([1] + [0] * (N - 1))[a] * Wsol[b, c])) != 0]
    say(f"        → 0 でない成分は {nonzero} だけ（P = W11 e_1^3、ランク 1）")

# ---------------------------------------------------------------- [C] [D]
say("")
say("[C][D] 既知の固定点での λ/‖P‖^2、G·J の対称性、1 より大きい倍率")


def report(name, P, N):
    n2 = norm2(P, N); tet = tetra_of(P, N)
    T = tri(P, N)
    lam = sp.nsimplify(tet / n2)
    fixed = all(sp.expand(T[i][j][k] - lam * P[i][j][k]) == 0 for i, j, k in itertools.product(range(N), repeat=3))
    idx, J, G = jac_on_sym(P, N, lam)
    symm = (G * J - (G * J).T) == sp.zeros(len(idx), len(idx))
    ev = J.eigenvals()
    big = sorted([e for e, m in ev.items() for _ in range(m) if e.is_real and e > 1])
    if big and 3 in big:
        big.remove(3)                                   # 動径の 3（P 自身）
    say(f"    {name}: 固定点 {fixed}, λ/‖P‖^2 = {sp.nsimplify(lam / n2)}, G·J 対称 {symm}, "
        f"倍率（DTri/λ の固有値と重複度）{dict(ev)}, 動径の 3 を除いて 1 より大きい倍率 {big}")


# N = 2：実験 7 [B] のゲージ P_112 = 0 の 5 点（(p111, p122, p222) で書く）
idx2 = sym_idx(2)
pts2 = [(1, 0, 0), (0, 0, 1), (1, 0, 1), (-1, 0, 1), (1, 1, 0)]
for a, x, y in pts2:
    report(f"N=2 ({a},{x},{y})", sym_tensor(2, dict(zip(idx2, [sp.Integer(c) for c in (a, 0, x, y)]))), 2)


def P3(a1, a2, a3):
    P = zeros(3)
    for a, b, c in itertools.product(range(3), repeat=3):
        k = len({a, b, c})
        P[a][b][c] = sp.sympify(a1 if k == 1 else (a2 if k == 2 else a3))
    return P


pts3 = [("N=3 ア (1,1,1)", (1, 1, 1)), ("N=3 イ (1,0,0)", (1, 0, 0)), ("N=3 イ (1,2/5,-4/5)", (1, sp.Rational(2, 5), sp.Rational(-4, 5))),
        ("N=3 ウ (1,-1/2,-1/8)", (1, sp.Rational(-1, 2), sp.Rational(-1, 8))), ("N=3 ウ (0,0,1)", (0, 0, 1))]
for name, p in pts3:
    report(name, P3(*p), 3)
say("    N=3 エ（3 次式の族の点）：λ/‖P‖^2 ≈ -0.02758（実験 7 [A]、358 r^3 - 217 r^2 + 30 r + 1 の根）< 1")
say("    N=3 オ (1,-1/2,1)：λ = 0（核）")

# 一般の記号の P（N = 2）で G·J の対称性（λ = 1 として DTri そのもの）
P, syms = symbolic_P(2)
idx, J, G = jac_on_sym(P, 2, 1)
say(f"    一般の記号の P（N = 2）：G·DTri は対称行列 : {sp.expand(G * J - (G * J).T) == sp.zeros(4, 4)}")

# ---------------------------------------------------------------- [E]
say("")
say("[E] 4 節の基底：[K1] の実験 11 の整数の成分 T' と、T_ijk = s_i s_j s_k T'_ijk（s は対角の生成子で 1/sqrt(2k(k+1))、ほかは 1）")
G2, W = e11.G2, e11.W_GEN                               # G2[a] = 2 g'_a（ガウス整数）、W[a] = s_a^2
Bf = e11.base_f_int()
Y = sum(e11.base_cd_int(c, c, False) for c in range(3))
# 交換関係 [g_a, g_b] = Σ_c f_abc g_c：g = s g'、f = s s s f'、4 f' = Bf から  4 [G2a, G2b] = 2 Σ_c w_c Bf_abc G2c（両辺 120 倍して整数で比べる）
okf = all(np.array_equal(120 * 4 * (G2[a] @ G2[b] - G2[b] @ G2[a]),
                         sum(2 * int(W[c] * 120) * int(Bf[a, b, c]) * G2[c] for c in range(24)))
          for a in range(24) for b in range(24))
say(f"    B_f の成分 = 4 f_abc（[g_a, g_b] = Σ_c f_abc g_c を全ての a, b で確認）: {okf}")
tr = [sp.Rational(int(round(np.trace(g @ g.conj().T).real)), 4) * sp.Rational(w.numerator, w.denominator) for g, w in zip(G2, W)]
say(f"    tr(g_a g_a^†) = {sorted(set(tr))}（全ての a）")
okr = True
for c in range(3):
    b = e11.blk(c); T = e11.base_cd_int(c, c, False)
    for a in range(24):
        R = -2 * e11.R2[a]                              # R2 = 2 R10(g'_a) なので -4 R10(g'_a)
        okr &= np.array_equal(T[a, b, b], R) and np.array_equal(T[b, a, b], -R) and np.array_equal(T[b, b, a], R)
    U = T.copy(); U[:24, b, b] = 0; U[b, :24, b] = 0; U[b, b, :24] = 0
    okr &= not U.any()
say(f"    B_cc の (a,B,C) と (B,C,a) の成分 = -4 R10(g_a)_BC、(B,a,C) の成分 = +4 R10(g_a)_BC、ほかは 0（c = 1, 2, 3）: {okr}")
nf, ny, nfy = (sp.Rational(int(e11.inner_w(A, B)), 120 ** 3) for A, B in ((Bf, Bf), (Y, Y), (Bf, Y)))
say(f"    ‖B_f‖^2 = {nf}（手計算 16·5·24 = {16 * 5 * 24}）、‖Σ B_cc‖^2 = {ny}（手計算 16·3·3·24 = {16 * 3 * 3 * 24}）、内積 = {nfy}、"
    f"ノルムの比 ‖B_f‖/‖ΣB_cc‖ = {sp.sqrt(nf / ny)}")
okl = np.array_equal(e11.obj(e11.tri_w(Bf)), -40 * 120 ** 3 * e11.obj(Bf))
say(f"    Tri(B_f) = -40 B_f : {okl}（B_f = 4 f なので Tri(f) = {sp.Rational(-40, 16)} f）")

say("")
say(f"実行時間 {time.time() - t0:.1f} 秒")
say("imported exp11 sha256: " + hashlib.sha256(pathlib.Path(e11.__file__).read_bytes()).hexdigest())
sha = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
say("program sha256: " + sha)
OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
