#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 2：八元数の積表 O8 への 1 マス欠陥の引き込みの窓（乱数なし）。

初期値：U = (O8/|O8| + s ε e_cell) を正規化したもの。e_cell は 512 マスのどれか 1 つ、s = ±1。
写像：  F(U) = Tri(U)/|Tri(U)|。
判定の基準（O8 の GL(8)×O(8) 軌道への近さ）：orbit_residual(U)
  スライス M_j = U[:, j, :] の内積行列 G_ab = Tr(M_a M_b) を対角化し、符号の違う 1 本の向きのスライスが
  単位行列の定数倍で、残り 7 本が Clifford 関係 N_a N_b + N_b N_a = −2δ_ab を満たすかを測る残差。
  O8 を X⊗Y⊗X^{-T}（X ∈ GL(8), Y ∈ O(8)）で動かしたものでちょうど 0 になる。
分類（K ステップ後）：
  captured：orbit_residual が K/2 ステップ目から K ステップ目にかけて増えていない（相対 1e-6 まで許す）、
            かつ K ステップ目で 0.5 未満（引き込まれて、O8 の軌道へゆっくり近づくか、ε 程度の距離にとどまっている）。
  departed：K ステップ目の orbit_residual が 1.5 を超える（O8 の軌道から O(1) 離れた別の状態）。
  それ以外は undecided とし、K を増やして判定し直す。
対象：
  (1) 元が 0 の 448 マス：ε = 1e-8 と 1e-12 で全マス（離れるか、離れるまでのステップ数）。
  (2) 元が 0 でない 64 マス：G2 の対称性で同じ振る舞いをする種類ごとに代表を 1 つ選び
      （000, a0a, 0aa, aa0, 虚数の 3 つ組）、欠陥の符号（元の値と同じ向きか逆向きか）ごとに、
      ε を 1e-8 から 1 まで走査し、captured と departed の境目を二分法で詰める。
      種類の中で振る舞いが同じことは、全 64 マスでの粗い走査で確かめる。
  精度：元が 0 でないマスの欠陥では、軌道は 0 でない 64 マスの部分空間から出ない（この部分空間は Tri で
        構造的に不変で、各成分は 8 項の積の和）。そこで境目は 64 次元の写像を倍精度で二分法にかけて求め、
        得られた区間の両端の分類を mpmath 40 桁で計算し直して一致を確かめる（誤差の幅＝区間の幅）。
        （この計算機では numpy.longdouble は float64 と同じ 64 ビットなので使わない。）
"""
import collections
import sys

import numpy as np

from hexagon_exp1_composition_tables_exact_v0 import table

OUT = "results/hexagon_exp2_o8_defect_window_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


O_INT = np.array(table(8))


class Dyn:
    def __init__(self, dtype):
        self.dtype = dtype
        O = O_INT.astype(dtype)
        self.U0 = O / np.sqrt((O * O).sum())
        self.path = np.einsum_path("ipq,qjr,rpk->ijk", self.U0, self.U0, self.U0, optimize="optimal")[0]
        self.I8 = np.eye(8, dtype=dtype)

    def F(self, U):
        P = np.einsum("ipq,qjr,rpk->ijk", U, U, U, optimize=self.path)
        return P / np.sqrt((P * P).sum())

    def orbit_residual(self, U):
        M = [U[:, j, :] for j in range(8)]
        G = np.array([[np.trace(M[a] @ M[b]) for b in range(8)] for a in range(8)], dtype=float)
        G = (G + G.T) / 2
        w, Q = np.linalg.eigh(G)
        pos = int(np.sum(w > 0))
        if pos == 1:
            i0 = int(np.argmax(w))
        elif pos == 7:
            i0 = int(np.argmin(w))
        else:
            return 9.9
        Q = Q.astype(self.dtype)
        Mr = [sum(Q[b, j] * M[b] for b in range(8)) for j in range(8)]
        m0 = np.trace(Mr[i0]) / 8
        if abs(m0) < 1e-14:
            return 9.9
        r0 = float(np.sqrt(((Mr[i0] - m0 * self.I8) ** 2).sum() / (Mr[i0] ** 2).sum()))
        N = [Mr[j] / m0 for j in range(8) if j != i0]
        r1 = 0.0
        for a in range(7):
            for b in range(a, 7):
                C = N[a] @ N[b] + N[b] @ N[a] + (2 * self.I8 if a == b else 0)
                r1 = max(r1, float(np.max(np.abs(C))))
        return max(r0, r1)

    def start(self, cell, s, eps):
        U = self.U0.copy()
        U[cell] += self.dtype(s) * self.dtype(eps)
        return U / np.sqrt((U * U).sum())

    def run(self, cell, s, eps, K):
        U = self.start(cell, s, eps)
        half = None
        for n in range(1, K + 1):
            U = self.F(U)
            if n == K // 2:
                half = self.orbit_residual(U)
        end = self.orbit_residual(U)
        return half, end

    def classify(self, cell, s, eps, K=20000):
        while True:
            half, end = self.run(cell, s, eps, K)
            if end > 1.5:
                return "departed", half, end, K
            if end < 0.5 and end <= half * (1 + 1e-6):
                return "captured", half, end, K
            if K >= 160000:
                return "undecided", half, end, K
            K *= 2


class Sparse64:
    """0 でない 64 マスの部分空間上の写像（float64 または mpmath）。"""

    def __init__(self, mode):
        import mpmath as mp
        self.mode = mode
        S = O_INT != 0
        self.cells = [tuple(int(v) for v in x) for x in np.argwhere(S)]
        pos = {c: n for n, c in enumerate(self.cells)}
        self.terms = []
        for (i, j, k) in self.cells:
            t = []
            for p_ in range(8):
                q = int(np.nonzero(S[i, p_])[0][0])
                r = int(np.nonzero(S[q, j])[0][0])
                if S[r, p_, k]:
                    t.append((pos[(i, p_, q)], pos[(q, j, r)], pos[(r, p_, k)]))
            self.terms.append(t)
        if mode == "mp":
            mp.mp.dps = 40
            self.mp = mp
            self.x0 = [mp.mpf(int(O_INT[c])) / 8 for c in self.cells]
        else:
            self.A = np.array([[a for a, b, c in t] for t in self.terms])
            self.B = np.array([[b for a, b, c in t] for t in self.terms])
            self.C = np.array([[c for a, b, c in t] for t in self.terms])
            self.x0 = np.array([O_INT[c] for c in self.cells], dtype=float) / 8

    def F(self, x):
        if self.mode == "mp":
            y = [sum(x[a] * x[b] * x[c] for a, b, c in t) for t in self.terms]
            n = self.mp.sqrt(sum(v * v for v in y))
            return [v / n for v in y]
        y = (x[self.A] * x[self.B] * x[self.C]).sum(axis=1)
        return y / np.sqrt((y * y).sum())

    def start(self, cell, s, eps):
        n = self.cells.index(cell)
        if self.mode == "mp":
            x = list(self.x0)
            x[n] += s * self.mp.mpf(eps)
            nr = self.mp.sqrt(sum(v * v for v in x))
            return [v / nr for v in x]
        x = self.x0.copy()
        x[n] += s * eps
        return x / np.sqrt((x * x).sum())

    def full(self, x):
        U = np.zeros((8, 8, 8))
        for n, c in enumerate(self.cells):
            U[c] = float(x[n])
        return U


def cell_class(c):
    i, j, k = c
    if c == (0, 0, 0):
        return "000"
    if min(c) > 0:
        return "imag"
    return ["0aa", "a0a", "aa0"][[i, j, k].index(0)]


def sparse_run(sp_, d64, cell, s, eps, K):
    x = sp_.start(cell, s, eps)
    half = None
    for n in range(1, K + 1):
        x = sp_.F(x)
        if n == K // 2:
            half = d64.orbit_residual(sp_.full(x))
    return half, d64.orbit_residual(sp_.full(x))


def decide(half, end):
    if end > 1.5:
        return "departed"
    if end < 0.5 and end <= half * (1 + 1e-6):
        return "captured"
    return "undecided"


def sparse_classify(sp_, d64, cell, s, eps, K=20000, Kmax=160000):
    while True:
        half, end = sparse_run(sp_, d64, cell, s, eps, K)
        cl = decide(half, end)
        if cl != "undecided" or K >= Kmax:
            return cl, half, end, K
        K *= 2


def main():
    log("Experiment 2: single-entry defects of the octonion table O8 under Tri (no random numbers)")
    log("")
    d64 = Dyn(np.float64)
    log(f"orbit_residual(O8) = {d64.orbit_residual(d64.U0):.1e}")
    nz = [tuple(int(v) for v in x) for x in np.argwhere(O_INT != 0)]
    zc = [tuple(int(v) for v in x) for x in np.argwhere(O_INT == 0)]
    log(f"nonzero cells: {len(nz)}, zero cells: {len(zc)}")
    log("")
    # (1) 元が 0 のマス
    log("(1) zero cells (448): departure from the O8 orbit (orbit_residual > 0.5), full 512-dim tensor, float64")
    for eps in (1e-8, 1e-12):
        steps = []
        for c in zc:
            U = d64.start(c, 1, eps)
            n_dep = None
            for n in range(1, 400):
                U = d64.F(U)
                if n % 2 == 0 and d64.orbit_residual(U) > 0.5:
                    n_dep = n
                    break
            steps.append(n_dep)
        ok = [t for t in steps if t is not None]
        log(f"   eps = {eps:g}: departed within 400 steps: {len(ok)} / {len(zc)}; departure step min {min(ok)}, max {max(ok)}")
    log("")
    sp64 = Sparse64("f64")
    spmp = Sparse64("mp")
    # 64 マスの写像が全テンソルの Tri と一致することの確認
    x = sp64.start(nz[5], 1, 0.1)
    U = d64.start(nz[5], 1, 0.1)
    for _ in range(50):
        x = sp64.F(x)
        U = d64.F(U)
    log(f"check: 64-cell map vs full 512-dim Tri after 50 steps: max diff {np.max(np.abs(sp64.full(x) - U)):.1e}")
    log("")
    log("(2a) nonzero cells (64): class equivalence, 64-cell map float64, K = 3000, orbit_residual at the end")
    groups = collections.defaultdict(list)
    for c in nz:
        for s_ in (1, -1):
            rel = int(s_ * O_INT[c])
            for eps in (1e-6, 0.1, 0.3):
                _, end = sparse_run(sp64, d64, c, s_, eps, 3000)
                groups[(cell_class(c), rel, eps)].append(end)
    for key in sorted(groups):
        v = np.array(groups[key])
        log(f"   class {key[0]:4s} rel {key[1]:+d} eps {key[2]:g}: {len(v):3d} cells, orbit_residual "
            f"min {v.min():.6e} max {v.max():.6e} (spread {v.max() - v.min():.1e})")
    log("")
    reps = {}
    for c in nz:
        reps.setdefault(cell_class(c), c)
    log("(2b) window per class and defect sign rel (+1: defect in the direction of the original entry, -1: against it)")
    log(f"   representatives: {reps}")
    grid = [10 ** (-8 + 0.5 * i) for i in range(17)]
    for cls, c in sorted(reps.items()):
        for rel in (1, -1):
            s_ = int(rel * O_INT[c])
            rows = []
            for eps in grid:
                cl, half, end, K = sparse_classify(sp64, d64, c, s_, eps)
                rows.append((eps, cl, half, end, K))
            log(f"   [{cls} rel{rel:+d}] " + " ".join(f"{e:.0e}:{cl[0]}" for e, cl, *_ in rows))
            lo = max((r for r in rows if r[1] == "captured"), key=lambda r: r[0], default=None)
            hi = min((r for r in rows if r[1] == "departed" and (lo is None or r[0] > lo[0])), key=lambda r: r[0], default=None)
            if lo is None or hi is None:
                log("      no captured -> departed transition in the grid (1e-8 .. 1)")
                continue
            a, b = lo[0], hi[0]
            Ka, Kb = lo[4], hi[4]
            for _ in range(16):
                m = np.sqrt(a * b)
                cl, half, end, K = sparse_classify(sp64, d64, c, s_, m)
                if cl == "captured":
                    a, Ka = m, K
                elif cl == "departed":
                    b, Kb = m, K
                else:
                    break
            ha, ea = sparse_run(spmp, d64, c, s_, a, Ka)
            hb, eb = sparse_run(spmp, d64, c, s_, b, Kb)
            log(f"      edge (float64 bisection): eps in [{a:.8f}, {b:.8f}] (width {b - a:.1e});"
                f" mp40 check: eps = {a:.8f} -> {decide(ha, ea)} (K = {Ka}), eps = {b:.8f} -> {decide(hb, eb)} (K = {Kb})")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
