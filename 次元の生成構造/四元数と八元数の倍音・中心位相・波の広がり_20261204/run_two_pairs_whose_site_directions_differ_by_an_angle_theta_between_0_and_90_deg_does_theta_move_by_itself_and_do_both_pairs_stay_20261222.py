#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：2 つの粒の「位置の向き」が角 θ だけ違うとき、θ は自分で動くか、2 つとも残るか。結合の係数は入れない。2026-12-22
粒 1 は位置の向き u1 = e0, v1 = e1、粒 2 は u2 = cosθ e0 + sinθ e2、v2 = cosφ e1 + sinφ e3。塊 u→v（板 2 枚）と v→u（板 2 枚）、四元数の単位は今日の粒と同じ。
  重なりは cosθ、cosφ。θ = φ = 0 は同じ位置、90 は離した粒。
置き方: plates = 粒ごとに別の 4 枚の板、same = 同じ 4 枚の板に足し合わせる。
  both : φ = θ、   one : φ = 0（片方の位置だけ斜め）
手の見通し（plates）: 粒 m の新しい塊は Σ_n （粒 n の塊の形）×（v_n·v_m）（u_n·u_m）× 強さ² なので、相手の向きが cosθ cosφ の重みで混ざる。
θ = 0, 5, 15, 30, 45, 60, 75, 85, 90 度。強さ 1:1 と 1:1.1。位相は両方とも右掛けの単位 i の軸（cos 3/5 と 5/13）。残り none と、全成分に 2^-14 cos(√2 n)。最大 3,000 歩、減衰なし。
読出し（plates）: 粒ごと・板の組ごとに、位置の向きの 5×5 の行列（左と右）の一番大きい固有ベクトルを向きとし、粒どうしの角 θ_L, θ_R と、その向きに乗っている割合（1 なら粒は 1 つの向き）。強さの割合。
読出し（same）: 位置と四元数をまとめた 20×20 の行列を特異値で分け、強さの組（4 重の組ごと）を見る。乱数なし。
出力: results/<このファイル名>.txt、.tsv
"""
import importlib.util, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("k", HERE / "run_three_and_four_pairs_on_the_same_two_sites_and_different_plates_axes_of_the_phases_reduced_map_with_a_4x4_matrix_and_long_runs_with_residue_20261222.py")
Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q)
R, tri = Q.R, Q.tri
NS, STEPS = 5, 3000
TH = (0, 5, 15, 30, 45, 60, 75, 85, 90)
MARK = (0, 1, 2, 3, 4, 6, 10, 20, 100, 1000, 3000)


def build(th, ph, amp, plates):
    e = np.eye(NS); c, s, cp, sp_ = np.cos(th), np.sin(th), np.cos(ph), np.sin(ph)
    U, V = [e[0], c * e[0] + s * e[2]], [e[1], cp * e[1] + sp_ * e[3]]
    B = [Q.u((1, 0, 0), 3/5, 4/5), Q.u((1, 0, 0), 5/13, 12/13)]
    M = np.zeros(((8 if plates else 4) + 1, 4 * NS, 4 * NS))
    for n in range(2):
        for p in range(4):
            k = 4 * n + p if plates else p
            M[k] += amp[n] * (np.kron(np.outer(U[n], V[n]), R.E[p]) if p < 2 else np.kron(np.outer(V[n], U[n]), R.E[p] @ Q.right(B[n])))
    return M / np.linalg.norm(M)


def direction(P, side):
    """P: (板, 4NS, 4NS)。位置の向きの一番大きい固有ベクトルと割合"""
    X = P.reshape(len(P), NS, 4, NS, 4); r = np.einsum("paibj,pcibj->ac" if side == 0 else "paibj,paicj->bc", X, X)
    w, v = np.linalg.eigh(r); return v[:, -1], w[-1] / max(w.sum(), 1e-300)


def read_plates(M):
    s = [(M[4*n:4*n+4] ** 2).sum() for n in range(2)]; an, fr = [], []
    for g in (slice(0, 2), slice(2, 4)):
        for side in (0, 1):
            (a, f), (b, h) = direction(M[0:4][g], side), direction(M[4:8][g], side)
            an.append(np.degrees(np.arccos(min(1, abs(a @ b))))); fr += [f, h]
    return s, an, min(fr)


def read_same(M):
    s = np.linalg.svd(np.concatenate(list(M[:4]), axis=1), compute_uv=False) ** 2
    q = s[:16].reshape(4, 4).sum(axis=1); return q / s.sum()


def main():
    out, rows = [], ["plates\tcase\ttheta0\tstrengths\tresidue\ttau\tread"]
    for plates in (True, False):
        for case in ("both", "one"):
            for amp in ((1, 1), (1, 1.1)):
                for res in (0, 1):
                    out.append(f"\n{'different plates' if plates else 'same plates'}, {case}, strengths 1:{amp[1]}, residue {'2^-14 everywhere' if res else 'none'}   " +
                               ("tau: angle L/R of the plates 0,1 (deg), share of pair 1, share on one direction" if plates else "tau: strengths of the four strongest orthogonal parts"))
                    for d in TH:
                        th = np.radians(d); M = build(th, th if case == "both" else 0., amp, plates)
                        if res:
                            M = M + 2.0 ** -14 * np.cos(np.sqrt(2) * np.arange(M.size)).reshape(M.shape); M /= np.linalg.norm(M)
                        line, stop = [], None
                        for t in range(STEPS + 1):
                            x = tri(M); x /= np.linalg.norm(x)
                            if t in MARK or t < 40:
                                if plates:
                                    s, an, f = read_plates(M); txt = f"{an[0]:.2f}/{an[1]:.2f} {s[0]:.3f} {f:.3f}"
                                else:
                                    txt = "/".join(f"{v:.3f}" for v in read_same(M))
                                rows.append(f"{plates}\t{case}\t{d}\t{amp[1]}\t{res}\t{t}\t{txt}")
                                if t in MARK:
                                    line.append(f"{t}: {txt}")
                            if stop is None and t % 10 == 0:
                                y = tri(x); y /= np.linalg.norm(y)
                                if R.dist(y, M) < 1e-9:
                                    stop = t
                            M = x
                        out.append(f"  theta {d:2d} | " + " | ".join(line) + f" | 2-step rest from {stop}")
    print("\n".join(out)); b = str(HERE / "results" / pathlib.Path(__file__).stem)
    pathlib.Path(b + ".txt").write_text("\n".join(out).strip() + "\n", encoding="utf-8"); pathlib.Path(b + ".tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
