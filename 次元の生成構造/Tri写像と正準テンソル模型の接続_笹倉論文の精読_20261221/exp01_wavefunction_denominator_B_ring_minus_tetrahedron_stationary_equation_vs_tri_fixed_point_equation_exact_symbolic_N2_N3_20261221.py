# -*- coding: utf-8 -*-
"""
実験 1（2026-12-21）
正準テンソル模型の N=2 の厳密な波動関数の分母 B(P)（arXiv:1410.2683 式 (3.14)）と
三角形ループ積 Tri の関係を、記号計算（有理数・多項式の厳密計算）で確かめる。

  Tri(T)_ijk = sum_{p,q,r} T_ipq T_qjr T_rpk
  tetra(P)   = P_acd P_bde P_aef P_bfc      （式 (3.14) の第 2 項）
  ring(P)    = P_acd P_bde P_bef P_afc      （式 (3.14) の第 1 項）
  B(P)       = ring(P) - tetra(P)
  K_ab       = P_acd P_bcd
  (P.K)_abc  = P_abf K_fc を 3 添字について対称化したもの

確かめること
  [1] N=2 の式 (3.14)：ゲージ P111=1, P112=0, P122=x1, P222=x2 で B = 2(1-x1)^2 x1^2
  [2] tetra(P) = <P, Tri(P)>, ring(P) = Tr K^2                       （N=2, 3、一般の完全対称 P）
  [3] sum_{a,b} Tr[M^a, M^b]^2 = 2(tetra - ring),  M^a_bc = P_abc     （N=2, 3）
  [4] 勾配：grad tetra = 4 Tri(P),  grad ring = 4 Sym(P.K)            （N=2, 3）
      したがって球面上の B の停留点の式は  Sym(P.K) - Tri(P) = mu P
  [5] 対角な配位 P = sum_i p_i e_i e_i e_i（全ての M^a が可換、B=0）の上で
      Tri(P) = Sym(P.K) = sum_i p_i^3 e_i e_i e_i                      （N=2, 3）
  [6] N=2、ゲージ P112=0 で、(a) Tri(P) = lambda P の解 と (b) Sym(P.K) - Tri(P) = mu P の解 を
      全部求めて並べる

乱数は使わない。割り算・規格化は入れていない（解の一覧は斉次式の解をそのまま出す）。
実行： python3 このファイル  > results/同名.txt
"""
import itertools
import sympy as sp


def sym_tensor(N, prefix="P"):
    """独立成分を記号にした完全対称 3 階テンソル。戻り値 (配列, 独立成分の辞書)。"""
    comps = {}
    T = sp.MutableDenseNDimArray.zeros(N, N, N)
    for idx in itertools.product(range(N), repeat=3):
        key = tuple(sorted(idx))
        if key not in comps:
            comps[key] = sp.Symbol(prefix + "".join(str(i + 1) for i in key))
        T[idx] = comps[key]
    return T, comps


def tri(T, N):
    R = sp.MutableDenseNDimArray.zeros(N, N, N)
    rng = range(N)
    for i, j, k in itertools.product(rng, repeat=3):
        R[i, j, k] = sp.expand(sum(T[i, p, q] * T[q, j, r] * T[r, p, k]
                                   for p, q, r in itertools.product(rng, repeat=3)))
    return R


def kmat(P, N):
    rng = range(N)
    return sp.Matrix(N, N, lambda a, b: sp.expand(sum(P[a, c, d] * P[b, c, d]
                                                      for c, d in itertools.product(rng, repeat=2))))


def sym_pk(P, K, N):
    rng = range(N)
    raw = sp.MutableDenseNDimArray.zeros(N, N, N)
    for a, b, c in itertools.product(rng, repeat=3):
        raw[a, b, c] = sum(P[a, b, f] * K[f, c] for f in rng)
    R = sp.MutableDenseNDimArray.zeros(N, N, N)
    for idx in itertools.product(rng, repeat=3):
        R[idx] = sp.expand(sum(raw[p] for p in itertools.permutations(idx)) / 6)
    return R


def tetra(P, N):
    rng = range(N)
    return sp.expand(sum(P[a, c, d] * P[b, d, e] * P[a, e, f] * P[b, f, c]
                         for a, b, c, d, e, f in itertools.product(rng, repeat=6)))


def ring(P, N):
    rng = range(N)
    return sp.expand(sum(P[a, c, d] * P[b, d, e] * P[b, e, f] * P[a, f, c]
                         for a, b, c, d, e, f in itertools.product(rng, repeat=6)))


def inner(A, B_, N):
    return sp.expand(sum(A[i] * B_[i] for i in itertools.product(range(N), repeat=3)))


def mult(key):
    """独立成分 key が配列の中に現れる回数。"""
    return len(set(itertools.permutations(key)))


def is_zero_array(A, N):
    return all(sp.expand(A[i]) == 0 for i in itertools.product(range(N), repeat=3))


def general_checks(N):
    print("=" * 72)
    print("N = %d  一般の完全対称 P（独立成分 %d 個）" % (N, N * (N + 1) * (N + 2) // 6))
    P, comps = sym_tensor(N)
    T3 = tri(P, N)
    K = kmat(P, N)
    PK = sym_pk(P, K, N)
    te = tetra(P, N)
    ri = ring(P, N)

    # Tri(P) は完全対称か
    symm = all(sp.expand(T3[i] - T3[p]) == 0
               for i in itertools.product(range(N), repeat=3)
               for p in itertools.permutations(i))
    print("[2a] Tri(P) は完全対称                         :", symm)
    print("[2b] tetra(P) - <P, Tri(P)> = 0               :", sp.expand(te - inner(P, T3, N)) == 0)
    print("[2c] ring(P) - Tr K^2 = 0                     :", sp.expand(ri - (K * K).trace()) == 0)

    # [3] 交換子
    Ms = [sp.Matrix(N, N, lambda b, c, a=a: P[a, b, c]) for a in range(N)]
    comm2 = 0
    for a in range(N):
        for b in range(N):
            C = Ms[a] * Ms[b] - Ms[b] * Ms[a]
            comm2 += (C * C).trace()
    print("[3]  sum Tr[M^a,M^b]^2 - 2(tetra - ring) = 0  :", sp.expand(comm2 - 2 * (te - ri)) == 0)

    # [4] 勾配。独立成分での偏微分 = 重複度 × 配列としての勾配の成分
    ok_t, ok_r = True, True
    for key, s in comps.items():
        m = mult(key)
        if sp.expand(sp.diff(te, s) - 4 * m * T3[key]) != 0:
            ok_t = False
        if sp.expand(sp.diff(ri, s) - 4 * m * PK[key]) != 0:
            ok_r = False
    print("[4a] grad tetra = 4 Tri(P)                    :", ok_t)
    print("[4b] grad ring  = 4 Sym(P.K)                  :", ok_r)
    print("     => 球面上の B = ring - tetra の停留点の式： Sym(P.K) - Tri(P) = mu P")

    # [5] 対角な配位
    ps = sp.symbols("p1:%d" % (N + 1))
    sub = {s: (ps[key[0]] if key[0] == key[1] == key[2] else 0) for key, s in comps.items()}
    D = sp.MutableDenseNDimArray.zeros(N, N, N)
    for i in range(N):
        D[i, i, i] = ps[i] ** 3
    T3d = T3.applyfunc(lambda e: sp.expand(e.subs(sub)))
    PKd = PK.applyfunc(lambda e: sp.expand(e.subs(sub)))
    print("[5a] 対角な配位で Tri(P) = sum p_i^3 e_i e_i e_i :", is_zero_array(T3d - D, N))
    print("[5b] 対角な配位で Sym(P.K) = Tri(P)             :", is_zero_array(PKd - T3d, N))
    print("[5c] 対角な配位で B = 0                         :", sp.expand((ri - te).subs(sub)) == 0)
    return P, comps, T3, PK, te, ri


def n2_specific(P, comps, T3, PK, te, ri):
    N = 2
    print("=" * 72)
    print("N = 2 の個別の確認")
    x1, x2 = sp.symbols("x1 x2")
    gauge = {comps[(0, 0, 0)]: 1, comps[(0, 0, 1)]: 0, comps[(0, 1, 1)]: x1, comps[(1, 1, 1)]: x2}
    Bg = sp.factor((ri - te).subs(gauge))
    print("[1]  ゲージ (3.2) での B(P) =", Bg)
    print("     論文の式 (3.14) の右辺 2(1-x1)^2 x1^2 との差 =", sp.expand(Bg - 2 * (1 - x1) ** 2 * x1 ** 2))

    # [6] 解の一覧。ゲージ P112 = 0。変数 a=P111, x=P122, y=P222。
    a, x, y, lam, mu = sp.symbols("a x y lambda mu")
    g = {comps[(0, 0, 0)]: a, comps[(0, 0, 1)]: 0, comps[(0, 1, 1)]: x, comps[(1, 1, 1)]: y}
    keys = [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)]
    Pg = {k: (a if k == (0, 0, 0) else 0 if k == (0, 0, 1) else x if k == (0, 1, 1) else y) for k in keys}

    print()
    print("ゲージ P112=0 での各成分（a=P111, x=P122, y=P222）")
    for k in keys:
        name = "".join(str(i + 1) for i in k)
        print("  Tri(P)_%s      = %s" % (name, sp.factor(T3[k].subs(g))))
    for k in keys:
        name = "".join(str(i + 1) for i in k)
        print("  Sym(P.K)_%s    = %s" % (name, sp.factor(PK[k].subs(g))))
    for k in keys:
        name = "".join(str(i + 1) for i in k)
        print("  (Sym(P.K)-Tri)_%s = %s" % (name, sp.factor((PK[k] - T3[k]).subs(g))))

    def solve_family(label, exprs, par):
        print()
        print(label)
        eqs = [sp.expand(e.subs(g) - par * Pg[k]) for k, e in exprs]
        sols = sp.solve(eqs, [a, x, y, par], dict=True)
        seen = []
        for s in sols:
            full = {v: sp.simplify(s.get(v, v)) for v in (a, x, y, par)}
            if all(full[v] == 0 for v in (a, x, y)):
                continue
            # 検算：元の式に戻す
            res = [sp.simplify(e.subs(full)) for e in eqs]
            Bval = sp.factor((ri - te).subs(g).subs({a: full[a], x: full[x], y: full[y]}))
            n2 = sp.factor(full[a] ** 2 + 3 * full[x] ** 2 + full[y] ** 2)
            line = "  a=%s, x=%s, y=%s, %s=%s | 残差=%s | |P|^2=%s | B=%s" % (
                full[a], full[x], full[y], par, full[par], res, n2, Bval)
            if line not in seen:
                seen.append(line)
                print(line)
        print("  解の枝の数（P=0 を除く）:", len(seen))

    solve_family("[6a] Tri(P) = lambda P の解（P112=0）",
                 [(k, T3[k]) for k in keys], lam)
    solve_family("[6b] Sym(P.K) - Tri(P) = mu P の解（P112=0）＝球面上の B の停留点",
                 [(k, PK[k] - T3[k]) for k in keys], mu)


if __name__ == "__main__":
    print("実験 1：波動関数の分母 B(P) = ring - tetra の停留点の式と Tri の固定点方程式")
    print("sympy", sp.__version__)
    out2 = general_checks(2)
    general_checks(3)
    n2_specific(*out2)
