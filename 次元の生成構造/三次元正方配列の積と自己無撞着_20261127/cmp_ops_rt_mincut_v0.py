#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tri 結晶でつくったテンソルネットワークの「最小切断 × ln N」とエンタングルメント・エントロピーの比較（Claude Code）

問い（笠–高柳公式 S_A = Area(γ_A)/4G の離散版との接続）：
  エンタングルメント＝内部構造（縮約された添字）の共有、と読むと、
  境界の領域 A のエントロピーは「A と残りを分けるのに切らねばならない結合の最小本数 × ln N」
  （テンソルネットワーク版の笠–高柳：Swingle 2012, Pastawski–Yoshida–Harlow–Preskill 2015）になるか。
  常に S_A ≤ (最小切断) ln N（シュミット階数の上界）。等号が成り立つか（飽和）を見る。

調べること：
  (1) 完全性：Tri 結晶 U の各切断（1 脚 | 残り 2 脚）でシュミット係数が平坦か（等長写像か）。
      平坦なら U は「完全テンソル型」の部品で、笠–高柳が厳密に成り立つネットワークの材料になる。
  (2) Tri そのもの（3 個の U の三角形）と、結合を開いたもの（5 脚・7 脚）。
  (3) 環：Tri を m 個に伸ばした輪 Tr(A_{i1} A_{i2} ... A_{im})，A_i = U[i,:,:]（Tri の A 型をそろえた輪。
      ここは本スクリプトでの選択で、Tri の定義そのものではない）。
  (4) 二分木：各節点が U（1 脚が親、2 脚が子）。双曲的な（ホログラフィックな）配置の最小例。
  (5) 対照：結晶でない決定論的テンソル T_ijk = cos(0.7 i + 1.3 j + 2.1 k + 0.4)。
すべて解析的に与えた値で、乱数なし。規格化は状態ベクトルの全体ノルムのみ（エントロピーは規格化に依らない）。
"""
import itertools
import string

import networkx as nx
import numpy as np

from cmp_ops_common_v0 import cd_table, su2_f, su3_f


# ---------------------------------------------------------------- 部品
def g2_phi():
    O = cd_table(8)
    phi = np.zeros((7, 7, 7))
    for a, b, c in itertools.permutations(range(7), 3):
        phi[a, b, c] = O[a + 1, b + 1, c + 1]
    return phi


def control(N):
    i, j, k = np.meshgrid(np.arange(N), np.arange(N), np.arange(N), indexing="ij")
    return np.cos(0.7 * i + 1.3 * j + 2.1 * k + 0.4)


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def entropy_of(psi, nlegs, A, N):
    """psi: 形 (N,)*nlegs。A: 脚の番号の集合。自然対数のエントロピー。"""
    B = [x for x in range(nlegs) if x not in A]
    M = np.transpose(psi, list(A) + B).reshape(N ** len(A), -1)
    s = np.linalg.svd(M, compute_uv=False)
    p = s ** 2
    p = p / p.sum()
    p = p[p > 1e-14]
    return float(-(p * np.log(p)).sum()), int(len(p))


# ---------------------------------------------------------------- ネットワーク
class Net:
    """頂点＝U の写し（脚 0,1,2）。bonds: ((v,slot),(w,slot)) を縮約。opens: (v,slot) を開いた脚として順に並べる。"""

    def __init__(self, nv, bonds, opens):
        self.nv, self.bonds, self.opens = nv, bonds, opens

    def state(self, U):
        letters = iter(string.ascii_letters)
        lab = {}
        for b in self.bonds:
            L = next(letters)
            lab[b[0]] = L
            lab[b[1]] = L
        for o in self.opens:
            lab[o] = next(letters)
        subs = ["".join(lab[(v, s)] for s in range(3)) for v in range(self.nv)]
        out = "".join(lab[o] for o in self.opens)
        psi = np.einsum(",".join(subs) + "->" + out, *([U] * self.nv), optimize=True)
        nrm = np.linalg.norm(psi)
        return psi / nrm if nrm > 1e-12 else None  # 縮約が恒等的に 0（null）のときは None をそのまま報告

    def mincut(self, A):
        G = nx.DiGraph()

        def add(u, v, c):
            G.add_edge(u, v, capacity=c)
            G.add_edge(v, u, capacity=c)

        for (v, _), (w, _) in self.bonds:
            if G.has_edge(("v", v), ("v", w)):
                G[("v", v)][("v", w)]["capacity"] += 1
                G[("v", w)][("v", v)]["capacity"] += 1
            else:
                add(("v", v), ("v", w), 1)
        for n, (v, _) in enumerate(self.opens):
            add(("o", n), ("v", v), 1)
            if n in A:
                add("s", ("o", n), 10 ** 6)
            else:
                add(("o", n), "t", 10 ** 6)
        val, _ = nx.minimum_cut(G, "s", "t")
        return int(val)


def net_tri(open_bonds=()):
    # Tri_ijk = Σ U_ipq U_qjr U_rpk ： A=(i,p,q) B=(q,j,r) C=(r,p,k)
    bonds = {"p": ((0, 1), (2, 1)), "q": ((0, 2), (1, 0)), "r": ((1, 2), (2, 0))}
    opens = [(0, 0), (1, 1), (2, 2)]
    keep = []
    for name, b in bonds.items():
        if name in open_bonds:
            opens += [b[0], b[1]]
        else:
            keep.append(b)
    return Net(3, keep, opens)


def net_ring(m):
    # Tr(A_{i1} ... A_{im}), A_i = U[i,:,:]：頂点 n の脚 2 と頂点 n+1 の脚 1 を縮約
    bonds = [((n, 2), ((n + 1) % m, 1)) for n in range(m)]
    opens = [(n, 0) for n in range(m)]
    return Net(m, bonds, opens)


def net_tree(depth):
    # 完全二分木。頂点 0 が根。各頂点：脚 0 = 親、脚 1,2 = 子。根の脚 0 と葉の脚 1,2 が開いた脚。
    nv = 2 ** depth - 1
    bonds, opens = [], [(0, 0)]
    for v in range(nv):
        for s, c in ((1, 2 * v + 1), (2, 2 * v + 2)):
            if c < nv:
                bonds.append(((v, s), (c, 0)))
            else:
                opens.append((v, s))
    return Net(nv, bonds, opens)


# ---------------------------------------------------------------- 実行
def run_net(label, net, U, log, max_regions=None):
    N = U.shape[0]
    n = len(net.opens)
    if N ** n > 2 ** 26:
        log(f"  {label}: skipped (N^{n} too large)")
        return None
    psi = net.state(U)
    if psi is None:
        log(f"  {label}: state vanishes identically (contraction = 0, null)")
        return None
    lnN = np.log(N)
    rows = []
    for size in range(1, n // 2 + 1):
        for A in itertools.combinations(range(n), size):
            S, rank = entropy_of(psi, n, A, N)
            cut = net.mincut(set(A))
            rows.append((A, S / lnN, rank, cut))
    # 切断数ごとにまとめる
    sat = sum(1 for r in rows if abs(r[1] - r[3]) < 1e-9)
    worst = max(rows, key=lambda r: r[3] - r[1])
    log(f"  {label}: legs={n}, regions={len(rows)}, saturated S=cut·lnN: {sat}/{len(rows)}; "
        f"largest deficit cut−S/lnN = {worst[3]-worst[1]:.4f} at A={worst[0]} (cut {worst[3]}, S/lnN {worst[1]:.4f})")
    sat0 = sum(1 for r in rows if abs(np.log(r[2]) / lnN - r[3]) < 1e-9)
    log(f"      Hartley (rank) entropy S0 = ln(rank): saturated S0=cut·lnN: {sat0}/{len(rows)}")
    byc = {}
    for A, s, rk, c in rows:
        byc.setdefault(c, []).append(s)
    log("      cut → S/lnN range: " + "; ".join(
        f"{c}: [{min(v):.4f}, {max(v):.4f}]" for c, v in sorted(byc.items())))
    byc0 = {}
    for A, s, rk, c in rows:
        byc0.setdefault(c, []).append(np.log(rk) / lnN)
    log("      cut → S0/lnN range: " + "; ".join(
        f"{c}: [{min(v):.4f}, {max(v):.4f}]" for c, v in sorted(byc0.items())))
    return rows


def main():
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    crystals = [
        ("C table (N=2)", cd_table(2)),
        ("su(2) ε (N=3)", su2_f()),
        ("H table (N=4)", cd_table(4)),
        ("G2 3-form φ (N=7)", g2_phi()),
        ("O table (N=8)", cd_table(8)),
        ("su(3) f (N=8)", su3_f()),
        ("control cos (N=3)", control(3)),
        ("control cos (N=4)", control(4)),
    ]
    log("=" * 96)
    log("(1) Perfectness: Schmidt spectrum of each single-leg cut (leg | other two)")
    log("    S/lnN = 1 and flat spectrum ⇔ the cut is an isometry (perfect-tensor-type building block)")
    log("=" * 96)
    for name, U in crystals:
        N = U.shape[0]
        psi = U / np.linalg.norm(U)
        out = []
        for leg in range(3):
            S, rank = entropy_of(psi, 3, (leg,), N)
            M = np.moveaxis(psi, leg, 0).reshape(N, -1)
            s = np.linalg.svd(M, compute_uv=False)
            s = s[s > 1e-12]
            out.append(f"leg{leg}: S/lnN={S/np.log(N):.4f} rank={rank} flat={s.max()/s.min():.4f}")
        lam = float(np.sum(tri(psi) * psi))
        res = np.linalg.norm(tri(psi) - lam * psi)
        log(f"  {name:20s} " + " | ".join(out) + f"   [Tri(U)=λU residual {res:.1e}]")

    nets = [
        ("Tri closed (3 legs)", net_tri()),
        ("Tri, bond p opened (5 legs)", net_tri(("p",))),
        ("Tri, bonds p,q opened (7 legs)", net_tri(("p", "q"))),
        ("ring m=4", net_ring(4)),
        ("ring m=6", net_ring(6)),
        ("ring m=8", net_ring(8)),
        ("binary tree depth 2 (5 legs)", net_tree(2)),
        ("binary tree depth 3 (9 legs)", net_tree(3)),
    ]
    log()
    log("=" * 96)
    log("(2)-(5) Networks: S_A/lnN vs min-cut (number of bonds/legs to cut). RT-saturation ⇔ equal.")
    log("=" * 96)
    for name, U in crystals:
        log(f"\n[{name}]")
        for label, net in nets:
            run_net(label, net, U, log)

    open("results/cmp_ops_rt_mincut_v0.txt", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
