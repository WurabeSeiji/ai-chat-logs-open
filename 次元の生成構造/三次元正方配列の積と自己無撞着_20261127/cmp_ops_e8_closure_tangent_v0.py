#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E8 の正則直積ブロック閉包の中での、E8 結晶の接空間乗数（Claude Code、速報 D §4.2）

Part XIII（tri_loop_part13_kappa_coexistence_window_v0.py）の build_e8_block_closure を使い、
閉包部分空間（ブロックごとの振幅 w）での Tri のヤコビアンを E8 結晶 w = 1 のまわりで求める。
内積はブロックのノルム norm2 で重みづけし、結晶自身の方向を射影で除く。
さらに κ 結合の規約 A（λ < 0 で μ_κ = (1-κ-κμ)/(1-2κ)）と規約 B（μ_κ = 1-κ+κμ）で、
閉包内のすべてのモードが安定になる κ があるかを調べる。乱数なし。
"""
import numpy as np

from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants
from tri_loop_part13_kappa_coexistence_window_v0 import build_e8_block_closure


def main():
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    simple, _A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F[a, b, c] = v
    log("=" * 92)
    log("E8 crystal: tangent multipliers inside regular-product block closures (Claude Code)")
    log("=" * 92)
    kappas = np.round(np.arange(0.01, 1.0, 0.01), 2)
    for name, node, p, sc in [("E7 x SU(2)", 0, 2, False), ("E6 x SU(3)", 1, 3, False),
                              ("SU(5) x SU(5)", 3, 5, True)]:
        bt, n2, coeff, cerr = build_e8_block_closure(F, R, coords, pos_idx, node, p, sc)
        nb = len(bt)

        def tri(w):
            return np.einsum("lijk,i,j,k->l", coeff, w, w, w)

        lam0 = tri(np.ones(nb))[0]
        J = np.zeros((nb, nb))
        for j in range(nb):
            d = np.zeros(nb)
            d[j] = 1e-6
            J[:, j] = (tri(np.ones(nb) + d) - tri(np.ones(nb) - d)) / (2e-6 * lam0)
        W = np.sqrt(n2)
        Jw = W[:, None] * J / W[None, :]
        u = W / np.linalg.norm(W)
        P = np.eye(nb) - np.outer(u, u)
        ev = np.linalg.eigvals(P @ Jw @ P)
        # 結晶自身の方向（射影で 0 になった 1 本）を除く
        evs = sorted(ev.real)
        k0 = int(np.argmin(np.abs(np.array(evs))))
        mus = [m for i, m in enumerate(evs) if i != k0]
        log(f"\n[{name}] blocks={nb}, closure_err={cerr:.1e}, λ0 = {lam0:+.6f}")
        log("  tangent μ (crystal direction removed): " + ", ".join(f"{m:+.6f}" for m in mus))
        for conv in ("A", "B"):
            ok = []
            for kap in kappas:
                if conv == "A":
                    mk = [(1 - kap - kap * m) / (1 - 2 * kap) if abs(1 - 2 * kap) > 1e-12 else np.inf for m in mus]
                else:
                    mk = [1 - kap + kap * m for m in mus]
                if all(abs(x) < 1 for x in mk):
                    ok.append(kap)
            log(f"  convention {conv}: κ in (0,1) with all |μ_κ| < 1 : " + (", ".join(f"{k:.2f}" for k in ok) if ok else "none"))

        # 非線形：閉包の係数は Tri(w_E8) = +|λ0| w_E8 の符号で表されている（実際の E8 は λ0 = -15 < 0）。
        # 規約 A は符号に依存するので、実際の符号（tri_true = -tri）で回した場合も記録する。
        fnorm = lambda w: float(np.sqrt(np.sum(n2 * w ** 2)))
        idx_f0, idx_f1 = bt.index((0, 0, 0)), bt.index((1, 1, 1))
        Pt = P
        ev2, evec2 = np.linalg.eig(Pt @ Jw @ Pt)
        i75 = int(np.argmin(np.abs(ev2.real - 1.4)))
        v75 = evec2[:, i75].real / W
        v75 /= fnorm(v75)
        if v75[idx_f0] < 0:
            v75 = -v75
        w_e8 = np.ones(nb) / fnorm(np.ones(nb))
        log("  nonlinear, convention A with the true sign (Tri -> -Tri in closure coefficients), ±1e-2 along 3875, 3000 steps (step = last one-step change; λ, res: Tri eigen-check of the endpoint, true sign):")
        for kap in (0.10, 0.25, 0.40, 0.45, 0.55, 0.70, 0.90):
            out = []
            for sg, lbl in ((1.0, "+v"), (-1.0, "-v")):
                w = w_e8 + sg * 1e-2 * v75
                w /= fnorm(w)
                for _ in range(3000):
                    pw = -tri(w)
                    wn = (1 - kap) * w + kap * pw / fnorm(pw)
                    wn = wn / fnorm(wn)
                    step = fnorm(wn - w)
                    w = wn
                e = n2 * w ** 2 / fnorm(w) ** 2
                pw = -tri(w)
                lamw = float(np.sum(n2 * pw * w))
                res = fnorm(pw - lamw * w)
                out.append(f"{lbl}:(f0={e[idx_f0]:.3f},f1={e[idx_f1]:.3f},rest={1-e[idx_f0]-e[idx_f1]:.3f},"
                           f"step={step:.1e},λ={lamw:+.4f},res={res:.1e})")
                if lbl == "+v":
                    blocks = ", ".join(f"{tuple(int(x) for x in b)}:{s:.3f}" for b, s in zip(bt, e) if s > 1e-3)
            log(f"    κ={kap:.2f} | " + "  |  ".join(out))
            log(f"             +v block shares: {blocks}")
    open("results/cmp_ops_e8_closure_tangent_v0.txt", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
