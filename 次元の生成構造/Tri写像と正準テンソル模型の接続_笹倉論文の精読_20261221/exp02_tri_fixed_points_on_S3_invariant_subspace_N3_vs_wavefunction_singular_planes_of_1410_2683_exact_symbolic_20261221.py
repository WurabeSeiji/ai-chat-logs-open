#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""実験 2（2026-12-21）：N = 3 の S3 不変部分空間の上の Tri の固定点と、正準テンソル模型の波動関数が発散しうる 4 つの面

Narain–Sasakura–Sato, arXiv:1410.2683 の 4.1 節は、N = 3 の完全対称な P を S3（添字の置換）で動かない
部分空間 P_aaa = x1, P_abb = x2, P_abc = x3（a, b, c は相異なる）（式 (4.1)）に制限し、ハミルトン制約の
一般解 (4.15) を求めた。その解が発散しうる場所は 4 つの面である。

  L1: -x1 + 3 x2 - 2 x3 = 0   SO(2) で不変（式 (4.16)(4.17)）
  L2:  x1 + 6 x2 + 2 x3 = 0   v = (1,1,1) で P v v = 0（グラスマンの点、式 (4.18)(4.19)）
  L3:  2 x2 + x3 = 0          運動学的な特徴づけは見つからず「力学に根ざしている」（4.1 節の最後の段落）
  L4: -x1 + x3 = 0            同上

このプログラムは、記号の厳密計算（sympy、有理数）で次を確かめる。乱数・割り算による規格化・数値近似は使わない。

  [1] Tri は S3 不変部分空間を自身に写す（Tri の O(N) 共変性から期待されること）。
  [2] 部分空間の上の Tri(x1,x2,x3) の成分。
  [3] Tri(P) = lam P の解（射影的に。P = 0 を除く）を全て求め、各解が L1〜L4 のどの面の上にあるかを判定する。
  [4] 波動関数の分母の候補 B(P) = ring(P) - tetra(P)（実験 1 で N = 2 の分母と一致を確かめた量）を部分空間の上で因数分解し、
      L1〜L4 との関係を見る。
  [5] 各固定点での、規格化した写像 F(P) = Tri(P)/|Tri(P)| の部分空間の中の倍率（Tri の微分の固有値を lam で割ったもの）。
      倍率の計算は割り算 1 回（lam で割る）を含む。これは F の定義そのものであり、ここでだけ明示して使う。

出力：results/<このファイル名>.txt
"""
import hashlib, itertools, pathlib, time
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
LOG = []


def say(s=""):
    if __name__ == "__main__":
        print(s, flush=True)
    LOG.append(s)


N = 3
x1, x2, x3, lam = sp.symbols("x1 x2 x3 lam")


def P_of(x1, x2, x3):
    P = [[[0] * N for _ in range(N)] for _ in range(N)]
    for a, b, c in itertools.product(range(N), repeat=3):
        k = len({a, b, c})
        P[a][b][c] = x1 if k == 1 else (x2 if k == 2 else x3)
    return P


def tri(P):
    return [[[sp.expand(sum(P[i][p][q] * P[q][j][r] * P[r][p][k] for p in range(N) for q in range(N) for r in range(N)))
              for k in range(N)] for j in range(N)] for i in range(N)]


def ring(P):
    K = [[sum(P[a][c][d] * P[b][c][d] for c in range(N) for d in range(N)) for b in range(N)] for a in range(N)]
    return sp.expand(sum(K[a][b] * K[b][a] for a in range(N) for b in range(N)))


def tetra(P):
    T = tri(P)
    return sp.expand(sum(P[i][j][k] * T[i][j][k] for i in range(N) for j in range(N) for k in range(N)))


t0 = time.time()
say("実験 2：N = 3 の S3 不変部分空間の上の Tri の固定点と、1410.2683 の 4 つの発散面")
say(f"sympy {sp.__version__}")
say("=" * 78)

P = P_of(x1, x2, x3)
T = tri(P)
# [1] 部分空間に閉じるか
y1, y2, y3 = T[0][0][0], T[0][1][1], T[0][1][2]
closed = all(sp.simplify(T[a][b][c] - (y1 if len({a, b, c}) == 1 else (y2 if len({a, b, c}) == 2 else y3))) == 0
             for a, b, c in itertools.product(range(N), repeat=3))
say(f"[1] Tri は S3 不変部分空間を自身に写す : {closed}")
say("[2] 部分空間の上の Tri の成分")
say(f"    Tri_aaa = {sp.factor(y1)}")
say(f"    Tri_abb = {sp.factor(y2)}")
say(f"    Tri_abc = {sp.factor(y3)}")

planes = {"L1 (SO(2))": -x1 + 3 * x2 - 2 * x3, "L2 (Grassmann)": x1 + 6 * x2 + 2 * x3,
          "L3 (2x2+x3)": 2 * x2 + x3, "L4 (-x1+x3)": -x1 + x3}
norm2 = sp.expand(sum(P[a][b][c] ** 2 for a, b, c in itertools.product(range(N), repeat=3)))
say(f"    |P|^2 = {sp.factor(norm2)}")

# [3] 固定点：Tri(P) = lam P は、(x1,x2,x3) と (y1,y2,y3) が比例すること、すなわち 2×2 の小行列式が全て 0 であること。
#     射影的に解くため、x1 = 1 の枝、x1 = 0 かつ x2 = 1 の枝、x1 = x2 = 0 かつ x3 = 1 の枝に分ける（割り算は使わない）。
#     各枝でグレブナー基底（辞書式順序、有理数体）を作り、最後の 1 変数の多項式を有理数の上で因数分解する。
#     実数の根だけをとり、根は代数的数（CRootOf）のまま扱う。小数への丸めはしない。
say("")
say("[3] Tri(P) = lam P の解（実数、P = 0 を除く、射影的）と、L1〜L4 の上にあるか")
minors = [sp.expand(y1 * x2 - y2 * x1), sp.expand(y1 * x3 - y3 * x1), sp.expand(y2 * x3 - y3 * x2)]
B = sp.expand(ring(P) - tetra(P))
t, mu = sp.symbols("t mu")
J = sp.Matrix([[sp.diff(y, x) for x in (x1, x2, x3)] for y in (y1, y2, y3)])
# 固定点の族：(q, pt)。q(t) は有理数の上で既約な多項式、pt は t の多項式で書いた (x1, x2, x3)。t は q の実数の根を動く。
fams = []
for fix in ({x1: 1}, {x1: 0, x2: 1}, {x1: 0, x2: 0, x3: 1}):
    free = [v for v in (x2, x3) if v not in fix]
    eqs = [e for e in (sp.expand(m.subs(fix)) for m in minors) if e != 0]
    if not free:
        if not eqs:
            fams.append((t - 1, tuple(sp.Integer(fix.get(v, 0)) for v in (x1, x2, x3))))
        say(f"    枝 {fix}: 固定点 = {not eqs}")
        continue
    if not eqs:
        raise SystemExit("枝の式が全て 0（想定外）")
    G = sp.groebner(eqs, *free, order="lex", domain="QQ")
    last = [g for g in G.exprs if g.free_symbols <= {free[-1]}]
    say(f"    枝 {fix}: グレブナー基底 = {[sp.factor(g) for g in G.exprs]}")
    if not last:
        raise SystemExit("1 変数の多項式が無い（解が有限個でない）")
    for q, _ in sp.factor_list(last[0])[1]:
        q = sp.Poly(q, free[-1])
        qt = sp.Poly(q.as_expr().subs(free[-1], t), t)
        if len(free) == 1:
            fams.append((qt.as_expr(), tuple(fix[v] if v in fix else t for v in (x1, x2, x3))))
            continue
        G2 = sp.groebner(list(G.exprs) + [q.as_expr()], *free, order="lex", domain="QQ")
        if q.degree() == 1:
            # x3 が有理数 r に決まる。x2 の多項式の最大公約式を有理数の上で因数分解し、各因数を t = x2 の族にする。
            r = -q.all_coeffs()[1] / q.LC()
            h2 = None
            for g in G2.exprs:
                gp = sp.Poly(sp.expand(g.subs(free[-1], r)), free[0])
                if gp.is_zero:
                    continue
                h2 = gp if h2 is None else sp.gcd(h2, gp)
            for q2, _ in sp.factor_list(h2.as_expr())[1]:
                fams.append((sp.expand(q2.subs(free[0], t)), tuple(fix[v] if v in fix else {free[0]: t, free[1]: r}[v] for v in (x1, x2, x3))))
            continue
        lin = [g for g in G2.exprs if sp.Poly(g, free[0]).degree() == 1 and sp.Poly(g, free[0]).LC().is_number]
        if not lin:
            say(f"      因数 {q.as_expr()}: x2 が t の多項式で決まらない（G2 = {G2.exprs}）")
            raise SystemExit("未対応の成分")
        g = sp.Poly(lin[0], free[0])
        x2t = sp.expand((-g.all_coeffs()[1] / g.LC()).subs(free[-1], t))
        fams.append((qt.as_expr(), tuple(fix[v] if v in fix else {free[0]: x2t, free[1]: t}[v] for v in (x1, x2, x3))))


def red(E, q, pt):
    """多項式 E(x1,x2,x3) を固定点の族の上で q(t) で割った余り（t の多項式）。0 なら全ての根で E = 0。"""
    return sp.rem(sp.expand(sp.sympify(E).subs(dict(zip((x1, x2, x3), pt)))), q, t)


def ratio(E, F, q, pt):
    """E/F を q(t) を法として計算（F の逆元を q で求める）。次数 0 なら有理数。"""
    return sp.rem(sp.expand(red(E, q, pt) * sp.invert(red(F, q, pt), q, t)), q, t)


say("")
say("    固定点の族の一覧（t は q(t) = 0 の実数の根。各根が射影空間の 1 点）")
sols = []
for q, pt in fams:
    nreal = len(sp.Poly(q, t).real_roots())
    if nreal == 0:
        continue
    k = next(i for i in range(3) if red(pt[i], q, pt) != 0)
    lam_t = ratio((y1, y2, y3)[k], (x1, x2, x3)[k], q, pt)          # lam（固定点の値を読むだけの割り算）
    res = [red(y * (x1, x2, x3)[k] - (y1, y2, y3)[k] * x, q, pt) for y, x in ((y1, x1), (y2, x2), (y3, x3))]
    on = [name for name, f in planes.items() if red(f, q, pt) == 0]
    Bv = red(B, q, pt)
    lamr = ratio((y1, y2, y3)[k], (x1, x2, x3)[k] * norm2, q, pt) if lam_t != 0 else 0
    say(f"    q(t) = {sp.factor(q)}（実根 {nreal} 個）, (x1,x2,x3) = {pt}")
    say(f"        lam = {lam_t}, lam/|P|^2 = {lamr}, B = {Bv}, 比例の残差 = {res}, 上にある面 = {on if on else 'なし'}")
    sols.append((q, pt, lam_t, nreal))
say(f"    実数の固定点の数（射影的、P = 0 を除く）: {sum(s[3] for s in sols)}")

# [4] B の因数分解
say("")
say("[4] B = ring - tetra を部分空間の上で因数分解")
say(f"    B = {sp.factor(B)}")
say(f"    ring  = {sp.factor(ring(P))}")
say(f"    tetra = {sp.factor(tetra(P))}")
for name, f in planes.items():
    # 面の上で B を評価（面の式を 1 変数について解いて代入。割り算は面の係数 ±1, ±2 で有理数）
    v = x3 if f.coeff(x3) != 0 else x2
    sub = {v: sp.solve(f, v)[0]}
    say(f"    {name} の上の B = {sp.factor(B.subs(sub))}")

# [4b] B = 0 となる実数の点（射影的）。B は二乗和（実験 1）なので、実数の零点では勾配も 0。
#      {B, dB/dx1, dB/dx2, dB/dx3} のグレブナー基底を枝ごとに作り、実数の解を全て求める。
say("")
say("[4b] 部分空間の中で B = 0 となる実数の点（射影的）と、それが Tri の固定点か")
gB = [B] + [sp.diff(B, v) for v in (x1, x2, x3)]
bpts = []
for fix in ({x1: 1}, {x1: 0, x2: 1}, {x1: 0, x2: 0, x3: 1}):
    free = [v for v in (x2, x3) if v not in fix]
    eqs = [e for e in (sp.expand(g.subs(fix)) for g in gB) if e != 0]
    if not free:
        if not eqs:
            bpts.append(tuple(fix.get(v, 0) for v in (x1, x2, x3)))
        continue
    G = sp.groebner(eqs, *free, order="lex", domain="QQ")
    say(f"    枝 {fix}: グレブナー基底 = {[sp.factor(g) for g in G.exprs]}")
    if list(G.exprs) == [1]:
        continue
    sol = sp.solve(list(G.exprs), free, dict=True)
    for d in sol:
        pt = tuple(fix[v] if v in fix else d[v] for v in (x1, x2, x3))
        if all(sp.im(c) == 0 for c in pt):
            bpts.append(pt)
for pt in bpts:
    sub = dict(zip((x1, x2, x3), pt))
    fixed = all(sp.simplify(m.subs(sub)) == 0 for m in minors)
    on = [name for name, f in planes.items() if sp.simplify(f.subs(sub)) == 0]
    say(f"    B = 0 の実数の点 {pt}: Tri の固定点 = {fixed}, lam = {sp.simplify(y1.subs(sub) / pt[0]) if pt[0] != 0 else '-'}, 上にある面 = {on if on else 'なし'}")
say(f"    B = 0 の実数の点の数: {len(bpts)}")
for name, f in planes.items():
    v = x3 if f.coeff(x3) != 0 else x2
    Bp = sp.factor(B.subs({v: sp.solve(f, v)[0]}))
    say(f"    {name} の上の B = {Bp}、実数の零点（x1 = 1）: {sorted(set(sp.Poly(Bp.subs(x1, 1), [w for w in (x2, x3) if w != v][0]).real_roots()))}")

# [5] 部分空間の中の倍率
say("")
say("[5] 各固定点での F = Tri/|Tri| の、部分空間の中の倍率（DTri の固有値 / lam。動径方向の 3 を含む）")
for q, pt, lam_t, nreal in sols:
    if lam_t == 0:
        say(f"    {pt}（q = {q}）: lam = 0（Tri の核。F は定義されない）")
        continue
    # 倍率 m は det(J - m lam I) = 0 の根。q(t) を法として計算し、t を終結式で消して有理数の上の多項式にする。
    chi = sp.expand((J.subs(dict(zip((x1, x2, x3), pt))) - mu * lam_t * sp.eye(3)).det())
    chi = sp.rem(chi, q, t) if sp.degree(q, t) > 1 else chi.subs(t, sp.solve(q, t)[0])
    poly = sp.resultant(q, chi, t) if sp.degree(q, t) > 1 else chi
    say(f"    {pt}（q = {sp.factor(q)}）: 倍率の多項式 = {sp.factor(poly)}")
    if sp.degree(q, t) > 1:
        # 補助の確認（数値、40 桁）：q の実根での倍率。結果の判定には使わない。
        for r in sp.Poly(q, t).real_roots():
            sub = {v: sp.sympify(e).subs(t, r).evalf(40) for v, e in zip((x1, x2, x3), pt)}
            L = sp.sympify(lam_t).subs(t, r).evalf(40)
            import mpmath as mpm
            mpm.mp.dps = 40
            Mj = mpm.matrix([[mpm.mpf(str(sp.N(J[i, j].subs(sub), 45))) for j in range(3)] for i in range(3)])
            ev = [complex(e / mpm.mpf(str(sp.N(L, 45)))) for e in mpm.eig(Mj)[0]]
            say(f"        補助（数値 40 桁）：t = {sp.N(r, 20)}、(x1,x2,x3) = {[sp.N(sub[v], 15) for v in (x1, x2, x3)]}、倍率 = {[f'{e.real:.12g}' + (f'{e.imag:+.3g}i' if abs(e.imag) > 1e-20 else '') for e in ev]}")
            # 表に載せる値（数値）：lam、lam/|P|^2（固定点の値を読むだけの割り算）、B
            say(f"        補助（数値）：lam = {sp.N(L, 15)}、lam/|P|^2 = {sp.N(L / norm2.subs(sub), 15)}、B = {sp.N(B.subs(sub), 15)}")

sha = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
say("")
say("program sha256: " + sha)
say(time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s")
if __name__ == "__main__":                 # 作図のプログラムから読み込まれたときは、結果のファイルを書き換えない
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
