#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""実験 5（2026-12-22）：v1.0 への AI 査読（AI Review by XSci）の指摘の確認

[A] 指摘：命題 3(i)(ii) は S3 不変という制限から自動的に出るのではないか。
    B = 0 の P は、正規直交な枠 {u_s} の上の Σ p_s u_s^3（命題 1(c)）。分解は p_s ≠ 0 のとき一意なので、
    S3（座標の置換。直交変換）は枠の直線の集まりを自分に写す。そこで、S3 の作用で閉じた「互いに直交する直線の集まり」を
    全て数え上げる。直線の軌道の大きさは 1, 2, 3, 6 のどれかで、直交する直線は 3 本までなので、軌道の大きさは 3 以下、
    すなわち直線の安定化群は位数 2 以上で、互換（の共役）か A3 を含む。
      (a) 互換 (12) で動かない直線：u = (a, a, c)（固有値 +1）か u = (a, -a, 0)（固有値 -1）。
      (b) A3 で動かない直線：巡回置換の実の固有ベクトルは (1,1,1) だけ。
    それぞれの軌道の直線が互いに直交（または一致）する条件を、記号の厳密計算で解く。
    得られた枠の上で、S3 不変になる重み（軌道の中で等しい）の P を作り、(x1, x2, x3) を実験 2 の B = 0 の 3 点と比べ、
    Tri(P) = lam P（重みの 2 乗が全て lam に等しいこと）と、[NSS14] の 4 つの面の上にあるかを確かめる。
[B] 指摘：3.4 節の「B ≠ 0 の 2 点」は表では 3 点。3 次式の族の点（244 t^3 + 339 t^2 + 129 t + 17 = 0 の実根）の
    完全対称なテンソルの全空間（10 次元）での倍率（DTri の固有値 / lam）を求める。
    det(DTri - m lam I) を t の多項式として作り、q(t) で割った余りをとり、m について t を終結式で消して
    有理数係数の多項式にして因数分解する（実根 t の上の値はその因子の根に含まれる）。数値の確認は 40 桁。
乱数・規格化は使わない（倍率の計算で lam で割るのは F の定義そのもの）。浮動小数点は [B] の数値の確認だけ。
出力：results/<このファイル名>.txt
"""
import hashlib, itertools, pathlib, time
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
LOG = []


def say(s=""):
    print(s, flush=True); LOG.append(s)


N = 3
PERMS = list(itertools.permutations(range(3)))


def act(g, u):
    """置換 g（座標の置換行列）を u に作用させる：(g u)_{g(i)} = u_i"""
    v = [0] * 3
    for i in range(3):
        v[g[i]] = u[i]
    return tuple(v)


def sym_point(u_list, w_list):
    """P = Σ w_s u_s^3 の (x1, x2, x3) = (P_000, P_011, P_012)"""
    def P(a, b, c):
        return sp.nsimplify(sum(w * u[a] * u[b] * u[c] for u, w in zip(u_list, w_list)))
    return (P(0, 0, 0), P(0, 1, 1), P(0, 1, 2)), P


def P_of(x1, x2, x3):
    P = [[[0] * 3 for _ in range(3)] for _ in range(3)]
    for a, b, c in itertools.product(range(3), repeat=3):
        k = len({a, b, c})
        P[a][b][c] = x1 if k == 1 else (x2 if k == 2 else x3)
    return P


def tri(P):
    return [[[sp.expand(sum(P[i][p][q] * P[q][j][r] * P[r][p][k] for p in range(3) for q in range(3) for r in range(3)))
              for k in range(3)] for j in range(3)] for i in range(3)]


def proj_equal(x, y):
    """射影的に等しいか（2×2 の小行列式が全て 0）"""
    return all(sp.simplify(x[i] * y[j] - x[j] * y[i]) == 0 for i in range(3) for j in range(3))


t0 = time.time()
say("実験 5：v1.0 への AI 査読の指摘の確認（S3 不変な直交分解の枠、3 次式の族の点の全空間での倍率）")
say(f"sympy {sp.__version__}")
say("=" * 78)

# ---------------------------------------------------------------- [A]
say("[A] S3 の作用で閉じた、互いに直交する直線の集まり（枠）の数え上げ")
a, c = sp.symbols("a c", real=True)
frames = []
# (b) A3 で動かない直線
u = (1, 1, 1)
orbit = {tuple(sp.nsimplify(x) for x in act(g, u)) for g in PERMS}
say(f"    A3 で動かない直線：(1,1,1)。軌道の大きさ {len(orbit)}（S3 全体で動かない）")
frames.append(("(1,1,1) の 1 本", [tuple(sp.Rational(x) / sp.sqrt(3) for x in u)]))
# (a) 互換 (12)（添字 0 と 1 の入れ替え）で動かない直線
for name, u in (("(a,a,c)", (a, a, c)), ("(a,-a,0)", (a, -a, 0))):
    imgs = sorted({act(g, u) for g in PERMS}, key=str)
    # 軌道の相異なる直線どうしが直交する条件
    conds = set()
    for v, w in itertools.combinations(imgs, 2):
        if all(sp.expand(x + y) == 0 for x, y in zip(v, w)):
            continue                                            # 同じ直線（符号違い）
        d = sp.expand(sum(x * y for x, y in zip(v, w)))
        if d != 0:
            conds.add(d)
    sol = sp.solve(list(conds) + [sp.expand(sum(x * x for x in u)) - 1], [a, c], dict=True) if conds else []
    say(f"    互換で動かない直線 {name}：軌道の像 {len(imgs)} 個、直交条件 {sorted(map(str, conds))}")
    for s in sol:
        us = tuple(sp.nsimplify(x.subs(s)) for x in u)
        lines = {}
        for g in PERMS:
            v = act(g, us)
            key = min(v, tuple(-x for x in v), key=str)       # 直線として同一視（±）
            lines[key] = v
        L = list(lines.values())
        orth = all(sp.simplify(sum(x * y for x, y in zip(v, w))) == 0 for v, w in itertools.combinations(L, 2))
        say(f"        解 {s}：u = {us}、直線 {len(L)} 本、互いに直交 : {orth}")
        if orth:
            frames.append((f"{name} の軌道 {us}", L))

# 重複を除く（直線の集合として）
uniq = []
for nm, L in frames:
    key = frozenset(min(v, tuple(-x for x in v), key=str) for v in L)
    if key not in [k for k, _, _ in uniq]:
        uniq.append((key, nm, L))
say(f"    S3 で閉じた直交する直線の集まり：{len(uniq)} 通り")
say("    2 本の組：A3 で動かない直線は (1,1,1) だけで、その軌道は 1 本。大きさ 2 の軌道は無い（安定化群が A3 なら直線は (1,1,1)）。")
say("    よって 2 本の枠は、大きさ 1 の軌道 2 つか大きさ 2 の軌道 1 つが要り、どちらも無い。3 本の枠は大きさ 3 の軌道 1 つに限る。")

x1, x2, x3 = sp.symbols("x1 x2 x3")
planes = {"L1": -x1 + 3 * x2 - 2 * x3, "L2": x1 + 6 * x2 + 2 * x3, "L3": 2 * x2 + x3, "L4": -x1 + x3}
table_B0 = [(1, 1, 1), (1, 0, 0), (1, sp.Rational(2, 5), sp.Rational(-4, 5))]
say("")
say("    各枠の上の S3 不変な P（重みは軌道の中で等しい。S3 は u_s を符号なしでそのまま u_t に写すので重みは等しい）")
for key, nm, L in uniq:
    # S3 が u_s を -u_t に写すことがあるかを確かめる（あれば重みの符号が反転する）
    signflip = False
    for g in PERMS:
        for v in L:
            gv = act(g, v)
            if any(all(sp.simplify(gv[i] + w[i]) == 0 for i in range(3)) for w in L):
                signflip = True
    xs, _ = sym_point(L, [1] * len(L))
    hit = [pt for pt in table_B0 if proj_equal(xs, pt)]
    P = P_of(*xs); T = tri(P)
    lam = sp.nsimplify(T[0][0][0] / xs[0]) if xs[0] != 0 else None
    fixed = lam is not None and all(sp.simplify(T[i][j][k] - lam * P[i][j][k]) == 0 for i, j, k in itertools.product(range(3), repeat=3))
    on = [n for n, e in planes.items() if sp.simplify(e.subs({x1: xs[0], x2: xs[1], x3: xs[2]})) == 0]
    say(f"    枠 {nm}：直線 {len(L)} 本、S3 で符号の反転あり : {signflip}")
    say(f"        (x1,x2,x3) = {xs}、実験 2 の B = 0 の点との一致 : {hit}")
    say(f"        Tri(P) = lam P : {fixed}、lam = {lam}（重み 1 の 2 乗）、上にある面 : {on}")
say("    結論：S3 不変部分空間の B = 0 の点は、上の 3 つの枠の上の、重みの等しい配位に限られる。")
say("          系 2 により、重みの絶対値が等しい直交分解は λ ≠ 0 の Tri の固定点なので、命題 3(i) は対称性の制限から出る。")

# ---------------------------------------------------------------- [B]
say("")
say("[B] 3 次式の族の点の、完全対称なテンソルの全空間（10 次元）での倍率")
t, m = sp.symbols("t m")
q = 244 * t**3 + 339 * t**2 + 129 * t + 17
idx = list(itertools.combinations_with_replacement(range(3), 3))
v = {i: sp.Symbol("p" + "".join(map(str, i))) for i in idx}
vars_ = [v[i] for i in idx]
Pf = [[[v[tuple(sorted((i, j, k)))] for k in range(3)] for j in range(3)] for i in range(3)]
Tf = tri(Pf)
J = sp.Matrix([[sp.diff(Tf[i][j][k], w) for w in vars_] for (i, j, k) in idx])
pt = (sp.Integer(1), (2 * t + 1) / 3, t)
sub = {}
for w, (i, j, k) in zip(vars_, idx):
    n = len({i, j, k})
    sub[w] = pt[0] if n == 1 else (pt[1] if n == 2 else pt[2])
# lam = Tri の (0,0,0) 成分 / x1（x1 = 1）。q で割った余りにする
lam_t = sp.rem(sp.expand(Tf[0][0][0].subs(sub)), q, t)
fixed_res = [sp.rem(sp.expand(Tf[i][j][k].subs(sub) - lam_t * sub[w]), q, t) for w, (i, j, k) in zip(vars_, idx)]
say(f"    lam(t) = {lam_t}（q で割った余り）、Tri(P) - lam P の余り : {set(fixed_res)}")
Jt = J.subs(sub).applyfunc(lambda e: sp.rem(sp.expand(e), q, t))
# 特性多項式 det(s I - Jt) を有理数係数の t の多項式環の上で求め（DomainMatrix のベルコヴィッツ法）、s = m lam を代入して q で割った余りにする
from sympy.polys.matrices import DomainMatrix
s_ = sp.symbols("s")
dm = DomainMatrix.from_Matrix(Jt).convert_to(sp.QQ[t])
coeffs = dm.charpoly()                                         # s^10 + c1 s^9 + ... の係数（QQ[t] の元）
cp_s = sum(sp.sympify(dm.domain.to_sympy(c)) * s_**(len(coeffs) - 1 - i) for i, c in enumerate(coeffs))
cp = sp.rem(sp.expand(cp_s.subs(s_, m * lam_t)), q, t)
res = sp.resultant(sp.expand(cp), q, t)                       # t を消した m の多項式（3 つの根の t についての積）
fres = sp.factor_list(sp.Poly(res, m))
say("    終結式 Res_t(det(DTri - m lam I) mod q, q) の因数分解（3 つの t の根の分の積）：")
for f, e in fres[1]:
    say(f"        ({f.as_expr()})^{e}")
# 実根の t の上の数値
tr = [r for r in sp.Poly(q, t).nroots(n=40) if abs(sp.im(r)) < 1e-30][0]
cpn = sp.Poly(sp.expand(cp.subs(t, sp.re(tr))), m)
roots = sorted([sp.re(r) for r in cpn.nroots(n=30)], key=lambda r: float(r))
say(f"    実根 t = {sp.N(sp.re(tr), 20)} の上の倍率（数値 30 桁、10 個）：")
for r in roots:
    say(f"        {sp.N(r, 20)}")

sha = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
say("")
say("program sha256: " + sha)
say(time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s")
OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
