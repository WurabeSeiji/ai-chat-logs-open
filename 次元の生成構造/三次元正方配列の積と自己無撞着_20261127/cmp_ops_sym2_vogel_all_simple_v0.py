#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
SU(2) 唯一性の一般化：単純リー代数 g の Sym²(g) の既約分解を、ルート系の重みだけから厳密に求め、
速報 A の定理 μ(R) = 3 − C₂(R)/h∨（規格化 C₂(adj) = h∨）を全成分に当てる。

方法（浮動小数なし。Fraction と整数だけ）
 - カルタン行列から全ルートを Weyl 群の作用で生成（随伴表現の重み = 全ルート + 0 が rank 個）。
 - Sym²(g) の形式指標の重みの多重集合 = {μ_i + μ_j (i ≤ j)}（随伴の重みを重複込みで並べる）。
 - Brauer–Klimyk（Racah–Speiser）：各重み μ について μ+ρ を単純鏡映で支配的領域へ移し、
   壁の上なら捨て、そうでなければ鏡映の回数の偶奇の符号で [w(μ+ρ)−ρ] に足す。
   W 不変な重みの多重集合をこれで割ると既約分解が出る（指標 = Σ m(μ) e^μ の Weyl 分子の整理）。
 - C₂(λ) = (λ, λ+2ρ)、長ルートの長さ² = 2 で (θ, θ+2ρ) = 2h∨。論文の規格化に合わせ 2 で割る。
 - Vogel の予言 C₂ ∈ {0, 2h∨+2, 2h∨−β, 2h∨−γ}（論文規格化）と照合。
乱数なし。
"""
import itertools
import sys
from fractions import Fraction as Fr

OUT = "results/cmp_ops_sym2_vogel_all_simple_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def cartan(typ, n):
    """A[i][j] = <α_i^∨, α_j>、および各単純ルートの長さ²（長ルート = 2）。"""
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = 2
    L = [2] * n
    if typ == "A":
        for i in range(n - 1):
            A[i][i + 1] = A[i + 1][i] = -1
    elif typ == "B":  # α_n 短
        for i in range(n - 1):
            A[i][i + 1] = A[i + 1][i] = -1
        L[n - 1] = 1
        A[n - 1][n - 2] = -2  # <α_n^∨, α_{n-1}> = 2(α_n,α_{n-1})/(α_n,α_n) = 2(-1)/1
    elif typ == "C":  # α_n 長、他は短
        for i in range(n - 1):
            A[i][i + 1] = A[i + 1][i] = -1
        L = [1] * (n - 1) + [2]
        A[n - 2][n - 1] = -2  # <α_{n-1}^∨, α_n> = 2(-1)/1
    elif typ == "D":
        for i in range(n - 2):
            A[i][i + 1] = A[i + 1][i] = -1
        A[n - 3][n - 1] = A[n - 1][n - 3] = -1
    elif typ == "E":
        # Bourbaki: 1-3-4-5-...-n、2 は 4 に付く
        edges = [(0, 2), (2, 3), (1, 3)] + [(k, k + 1) for k in range(3, n - 1)]
        for i, j in edges:
            A[i][j] = A[j][i] = -1
    elif typ == "F":  # 1-2=>3-4（α1, α2 長、α3, α4 短）
        A[0][1] = A[1][0] = -1
        A[2][3] = A[3][2] = -1
        L = [2, 2, 1, 1]
        A[1][2] = -1
        A[2][1] = -2
    elif typ == "G":  # α1 短、α2 長（長さ² 2/3 : 2）
        L = [Fr(2, 3), 2]
        A[0][1] = -3
        A[1][0] = -1
    return A, [Fr(x) for x in L]


def inv_frac(A):
    n = len(A)
    M = [[Fr(A[i][j]) for j in range(n)] + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]


class RootSystem:
    def __init__(self, typ, n):
        self.typ, self.n = typ, n
        self.A, self.L = cartan(typ, n)
        Ai = inv_frac(self.A)
        # (ω_k, ω_l) = (A^{-1})_{lk}·(α_l,α_l)/2 を、A = <α_i^∨, α_j> の規約で
        # α_j（Dynkin 座標）= 第 j 列。ω_l = Σ_i α_i (A^{-1})_{il}... の規約差を避けるため直接組む：
        # 単純ルートの内積 (α_i, α_j) = A[i][j]·L[i]/2、α_j の Dynkin 座標 = (A[i][j])_i。
        n_ = n
        self.G = [[Fr(self.A[i][j]) * self.L[i] / 2 for j in range(n_)] for i in range(n_)]
        # Dynkin 座標 λ_i = <α_i^∨, λ> = 2(α_i, λ)/L[i]。λ = Σ c_j α_j なら λ_i = Σ_j A[i][j] c_j。
        self.Ainv = Ai
        self.alpha = [tuple(self.A[i][j] for i in range(n_)) for j in range(n_)]  # α_j の Dynkin 座標
        self.roots = self._roots()
        self.rho = tuple([1] * n_)

    def to_root_coords(self, lam):
        return [sum(self.Ainv[j][i] * lam[i] for i in range(self.n)) for j in range(self.n)]

    def ip(self, lam, mu):
        c = self.to_root_coords(lam)
        d = self.to_root_coords(mu)
        return sum(c[i] * self.G[i][j] * d[j] for i in range(self.n) for j in range(self.n))

    def reflect(self, lam, i):
        k = lam[i]
        return tuple(l - k * a for l, a in zip(lam, self.alpha[i]))

    def _roots(self):
        seen = set(self.alpha)
        frontier = list(self.alpha)
        while frontier:
            new = []
            for r in frontier:
                for i in range(self.n):
                    s = self.reflect(r, i)
                    if s not in seen:
                        seen.add(s)
                        new.append(s)
            frontier = new
        return sorted(seen)

    def dominate(self, lam):
        """λ を支配的領域へ。戻り値 (支配的な重み, 鏡映回数の偶奇)。"""
        sign = 1
        lam = tuple(lam)
        while True:
            i = next((k for k in range(self.n) if lam[k] < 0), None)
            if i is None:
                return lam, sign
            lam = self.reflect(lam, i)
            sign = -sign

    def decompose(self, weights):
        """W 不変な重みの多重集合（dict 重み→重複度）を既約表現の和に分ける（Brauer–Klimyk）。"""
        out = {}
        for mu, m in weights.items():
            lr = tuple(a + 1 for a in mu)
            if any(a == 0 for a in lr):
                continue
            d, s = self.dominate(lr)
            if any(a == 0 for a in d):
                continue
            lam = tuple(a - 1 for a in d)
            out[lam] = out.get(lam, 0) + s * m
        return {k: v for k, v in out.items() if v != 0}

    def weyl_dim(self, lam):
        rho = self.rho
        num = Fr(1)
        pos = [r for r in self.roots if all(c >= 0 for c in self.to_root_coords(r))]
        lr = tuple(a + b for a, b in zip(lam, rho))
        for a in pos:
            num *= self.ip(lr, a) / self.ip(rho, a)
        assert num.denominator == 1
        return int(num)

    def casimir(self, lam):
        lr2 = tuple(a + 2 * b for a, b in zip(lam, self.rho))
        return self.ip(lam, lr2)


# 論文の表記と Vogel パラメータ（論文規格化：α = −2, α+β+γ = h∨）
def vogel(typ, n):
    if typ == "A":
        N = n + 1
        return f"SU({N})", N, Fr(2), Fr(N)
    if typ == "B":
        N = 2 * n + 1
        return f"SO({N})", N - 2, Fr(4), Fr(N - 4)
    if typ == "D":
        N = 2 * n
        return f"SO({N})", N - 2, Fr(4), Fr(N - 4)
    if typ == "C":
        return f"Sp({n})", n + 1, Fr(1), Fr(n + 2)
    return {("G", 2): ("G2", 4, Fr(10, 3), Fr(8, 3)), ("F", 4): ("F4", 9, Fr(5), Fr(6)),
            ("E", 6): ("E6", 12, Fr(6), Fr(8)), ("E", 7): ("E7", 18, Fr(8), Fr(12)),
            ("E", 8): ("E8", 30, Fr(12), Fr(20))}[(typ, n)]


def analyse(typ, n, verbose=True):
    R = RootSystem(typ, n)
    name, hv, beta, gamma = vogel(typ, n)
    wts = [r for r in R.roots] + [tuple([0] * n)] * n
    dimg = len(wts)
    theta = max(R.roots, key=lambda r: R.ip(r, r) * 10 ** 6 + sum(R.to_root_coords(r)))
    cas_adj = R.casimir(theta)
    hv_calc = cas_adj / 2  # 長ルート長さ² 2 のとき C2(adj) = 2h∨
    assert R.ip(theta, theta) == 2
    assert hv_calc == hv, (name, hv_calc, hv)
    # Sym² の重み
    sym = {}
    for i in range(dimg):
        for j in range(i, dimg):
            w = tuple(a + b for a, b in zip(wts[i], wts[j]))
            sym[w] = sym.get(w, 0) + 1
    dec = R.decompose(sym)
    assert all(v > 0 for v in dec.values())
    tot = sum(R.weyl_dim(l) * m for l, m in dec.items())
    assert tot == dimg * (dimg + 1) // 2
    rows = []
    for lam, m in sorted(dec.items(), key=lambda kv: R.casimir(kv[0])):
        c2 = R.casimir(lam) / 2  # 論文規格化 C2(adj) = h∨
        mu = 3 - c2 / hv
        rows.append((lam, m, R.weyl_dim(lam), c2, mu))
    # Vogel の予言（論文規格化）：C2 = 0, 2h∨+2, 2h∨ − β, 2h∨ − γ
    pred = {Fr(0), 2 * Fr(hv) + 2, 2 * Fr(hv) - beta, 2 * Fr(hv) - gamma}
    ok = all(r[3] in pred for r in rows) and all(r[1] == 1 for r in rows)
    nontriv = [r for r in rows if r[3] != 0 and r[3] != 2 * Fr(hv) + 2]
    unstable = [r for r in nontriv if r[4] > 1]
    if verbose:
        log(f"{name:8s} rank {n:2d}  dim g = {dimg:4d}  h∨ = {hv:3d}  Sym² dim = {dimg * (dimg + 1) // 2}")
        for lam, m, d, c2, mu in rows:
            tag = ("trivial" if c2 == 0 else "Cartan square 2θ" if c2 == 2 * hv + 2 else
                   ("Y2(β)" if c2 == 2 * hv - beta else "") + ("/" if c2 == 2 * hv - beta == 2 * hv - gamma else "")
                   + ("Y2(γ)" if c2 == 2 * hv - gamma else ""))
            band = "band h∨≤C2<2h∨" if hv <= c2 < 2 * hv else ("C2<h∨ (Ricci-unstable too)" if 0 < c2 < hv else "")
            log(f"    λ = {lam}  mult {m}  dim {d:6d}  C2 = {str(c2):>6s}  μ = 3 − C2/h∨ = {str(mu):>6s}  "
                f"{tag:14s} {band}")
        log(f"    Vogel prediction matched (multiplicity-free, C2 ∈ {{0, 2h∨+2, 2h∨−β, 2h∨−γ}}): {ok};  "
            f"components other than 1 and 2θ: {len(nontriv)}, all with μ > 1: {len(unstable) == len(nontriv)}")
    return name, ok, len(nontriv), len(unstable), rows


def main():
    log("Sym²(g) for simple Lie algebras: exact decomposition by Brauer–Klimyk, μ(R) = 3 − C2(R)/h∨")
    log("(normalisation C2(adj) = h∨; Cartan square 2θ has C2 = 2h∨+2, μ = 1 − 2/h∨)")
    log("")
    cases = []
    cases += [("A", n) for n in range(1, 11)]
    cases += [("B", n) for n in range(2, 9)]
    cases += [("C", n) for n in range(2, 9)]
    cases += [("D", n) for n in range(3, 9)]
    cases += [("G", 2), ("F", 4), ("E", 6), ("E", 7), ("E", 8)]
    summary = []
    for typ, n in cases:
        summary.append(analyse(typ, n))
        log("")
    log("Summary")
    for name, ok, nnt, nun, rows in summary:
        stable_only = nnt == 0
        log(f"    {name:8s} Vogel ok {ok}  other components {nnt}  unstable {nun}  "
            f"{'NO unstable metric deformation' if stable_only else ''}")
    only = [s[0] for s in summary if s[2] == 0]
    log(f"    algebras whose Sym² is only 1 ⊕ (2θ): {only}")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
