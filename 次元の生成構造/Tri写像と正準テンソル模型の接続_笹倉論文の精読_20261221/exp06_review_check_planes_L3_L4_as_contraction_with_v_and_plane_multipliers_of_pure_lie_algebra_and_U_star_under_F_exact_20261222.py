#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""実験 6（2026-12-22）：v1.0 への AI 査読の指摘の確認（続き）

[A] [NSS14] の 4.1 節は、L3: 2 x2 + x3 = 0 と L4: -x1 + x3 = 0 には「運動学的な特徴づけが見つからなかった」と書く。
    L2 は v = (1,1,1) との縮約 v_a v_b P_abc = 0 で特徴づけられている（式 (4.18)）。同じ v との 1 回の縮約
    M(v)_bc = Σ_a v_a P_abc を S3 不変部分空間で計算し、I（単位行列）と J = v v^T の組み合わせとして書く。
    係数がそれぞれ L4・L3 の 1 次式になるかを記号の厳密計算で確かめる。
    さらに、実験 5 の 3 つの枠（B = 0 の点）について、M(v) の形から面の上にあることが出るかを確かめる。
[B] 実験 3 の平面 x B_f + y Σ_c B_cc の上の Tri の像（実験 3 の実行記録の行をそのまま読む）から、
    純粋なリー代数 (1:0) と U* (-3/5 : 1) の、規格化した写像 F の平面の中の倍率を求める。
    2 次元の像 (X, Y) のヤコビ行列 J の固有値は、動径の 3 lam と、接方向の m lam。よって m = det(J) / (3 lam^2)。
    固有値は座標によらないので、正規直交でない (x, y) 座標のままでよい。
    減衰つきの写像 G_kappa（前報 [K1] の 2.4 節の規約 A。正規化 Norm は倍率を変えない）の倍率 1 - kappa + kappa m も書く。
乱数・浮動小数点・規格化は使わない（lam で割るのは F の定義そのもの）。
出力：results/<このファイル名>.txt
"""
import hashlib, itertools, pathlib, re, time
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
EXP03 = HERE / "results" / "exp03_crystal_U_star_vs_sasakura_2005_ansatz_generators_on_representation_plus_structure_constants_exact_integer_20261221.txt"
LOG = []


def say(s=""):
    print(s, flush=True); LOG.append(s)


t0 = time.time()
say("実験 6：L3・L4 の v との縮約による書き方、平面の上の純粋なリー代数と U* の F の倍率")
say(f"sympy {sp.__version__}")
say("=" * 78)

# ---------------------------------------------------------------- [A]
x1, x2, x3 = sp.symbols("x1 x2 x3")
P = [[[0] * 3 for _ in range(3)] for _ in range(3)]
for a, b, c in itertools.product(range(3), repeat=3):
    k = len({a, b, c})
    P[a][b][c] = x1 if k == 1 else (x2 if k == 2 else x3)
v = (1, 1, 1)
Mv = sp.Matrix(3, 3, lambda b, c: sum(v[a] * P[a][b][c] for a in range(3)))
I3, J3 = sp.eye(3), sp.ones(3, 3)
al, be = sp.symbols("alpha beta")
sol = sp.solve(list(Mv - al * I3 - be * J3), [al, be], dict=True)
say("[A] M(v) = Σ_a v_a M^(a)、v = (1,1,1)")
say(f"    M(v) = {Mv.tolist()}")
say(f"    M(v) = alpha I + beta J の解 : {sol}")
s = sol[0]
say(f"    alpha = {s[al]}（L4 の式 -x1 + x3 の -1 倍か : {sp.expand(s[al] + (-x1 + x3)) == 0}）")
say(f"    beta  = {s[be]}（L3 の式 2 x2 + x3 か : {sp.expand(s[be] - (2 * x2 + x3)) == 0}）")
say("    よって L3 ⇔ M(v) が単位行列に比例、L4 ⇔ M(v) が v v^T に比例（v に直交する平面の上で 0）。")
say(f"    参考：v^T M(v) v = {sp.expand((sp.Matrix([v]) * Mv * sp.Matrix(v))[0])}（= 3 (x1 + 6 x2 + 2 x3)、L2 の式の 3 倍）")
say("")
say("    実験 5 の 3 つの枠の上の点で M(v) を計算する（P = Σ_s u_s^3 なら M(v) = Σ_s (u_s・v) u_s u_s^T）")
frames = {
    "(1,1,1) の 1 本": [tuple(sp.Rational(1) / sp.sqrt(3) for _ in range(3))],
    "標準基底": [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    "(1,-2,-2)/3 の置換": [tuple(sp.Rational(x, 3) for x in u) for u in ((1, -2, -2), (-2, 1, -2), (-2, -2, 1))],
}
for nm, L in frames.items():
    dots = [sp.nsimplify(sum(a * b for a, b in zip(u, v))) for u in L]
    M = sp.zeros(3, 3)
    for u, d in zip(L, dots):
        uu = sp.Matrix(u)
        M += d * uu * uu.T
    M = M.applyfunc(sp.nsimplify)
    propI = all(M[i, j] == (M[0, 0] if i == j else 0) for i in range(3) for j in range(3))
    propJ = all(sp.simplify(M[i, j] - M[0, 0]) == 0 for i in range(3) for j in range(3))
    say(f"    {nm}：u_s・v = {dots}、M(v) ∝ I : {propI}、M(v) ∝ J : {propJ}")
say("    S3 の軌道をなす 3 本の枠では u_s・v が全て等しい（置換は v を動かさない）ので M(v) ∝ I、すなわち L3 の上。")
say("    (1,1,1) の 1 本では M(v) ∝ v v^T、すなわち L4 の上。")

# ---------------------------------------------------------------- [B]
say("")
say("[B] 平面 x B_f + y Σ_c B_cc の上の F の倍率（実験 3 の実行記録の像の式を読む）")
txt = EXP03.read_text(encoding="utf-8")
X_s = re.search(r"Tri の B_f 成分 = (.+)", txt).group(1).strip()
Y_s = re.search(r"Tri の Y 成分\s*= (.+)", txt).group(1).strip()
x, y = sp.symbols("x y")
X, Y = sp.sympify(X_s, locals={"x": x, "y": y}), sp.sympify(Y_s, locals={"x": x, "y": y})
say(f"    実験 3 の記録：X = {X_s}、Y = {Y_s}")
say(f"    実験 3 の記録の sha256（先頭 16 桁）: {hashlib.sha256(txt.encode('utf-8')).hexdigest()[:16]}")
Jm = sp.Matrix([[sp.diff(X, x), sp.diff(X, y)], [sp.diff(Y, x), sp.diff(Y, y)]])
kap = sp.symbols("kappa", positive=True)
for nm, pt in (("純粋なリー代数 (1:0)", (1, 0)), ("U* (-3/5:1)", (sp.Rational(-3, 5), 1))):
    sub = {x: pt[0], y: pt[1]}
    lam = sp.nsimplify(X.subs(sub) / pt[0]) if pt[0] != 0 else sp.nsimplify(Y.subs(sub) / pt[1])
    fixed = sp.simplify(X.subs(sub) - lam * pt[0]) == 0 and sp.simplify(Y.subs(sub) - lam * pt[1]) == 0
    Jp = Jm.subs(sub)
    ev = list(Jp.eigenvals().keys())
    m = sp.nsimplify(Jp.det() / (3 * lam**2))
    say(f"    {nm}：固定点 : {fixed}、lam = {lam}、J の固有値 = {ev}（3 lam = {3 * lam}）")
    say(f"        F の平面の中の倍率 m = det J / (3 lam^2) = {m}、|m| < 1 : {abs(m) < 1}")
    say(f"        G_kappa の倍率 1 - kappa + kappa m = {sp.expand(1 - kap + kap * m)}")
say("    B_f は完全反対称で、su(5) の随伴行列 M^(a) は可換でない（B に当たる交換子の 2 乗和は 0 でない）。")

sha = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
say("")
say("program sha256: " + sha)
say(time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s")
OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
