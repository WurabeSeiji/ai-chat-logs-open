#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：四元数の 4 枚の板に残った「向かい合う 1 組の塊」（粒）を 3 つ置き、2 体と 3 体の位相の関係を読む。減衰なしと減衰つき。2026-12-22
粒: 位置 x, y の 1 組。板 0, 1 の塊 (x→y) に単位 1, i、板 2, 3 の塊 (y→x) に単位 j, k（左掛けの 4×4）。同日の d = 4、τ = 40 の状態と同じ形で、大きさは全部そろえる。
位相: 左掛けと可換な右掛け R（単位 i）で、塊に cosφ + R sinφ をかける。頂点の読み方の取り替え（塊の両端の回転）で変わらない量だけを読む：
   2 体 ψ = 行き (x→y) の位相 ＋ 帰り (y→x) の位相。  3 体 Φ = 三角形を一周する行きの位相の和、Φ' = 逆回りの帰りの和。符号 ± は読まないので 180° を法とする。
置き方: ring = 三角形 (0,1)(1,2)(2,0)、chain = 一列 (0,1)(1,2)(2,3)、apart = (0,1)(2,3)(4,5)（位置を共有しない。Tri の和がつながらないので相互作用は無い）。
写像: F(T) = Tri(T)/|Tri(T)|、G_κ(T) = Norm((1−κ)T + κF(T))（v1.3 の論文と前報 [K1] の規約 A）。κ = 1 が減衰なし。
  割り算（ノルム）はこの比較のために入れている。減衰なしでは比に影響しない。減衰つきでは写像そのものが変わる。
A. 粒 1 つの強さ：2 歩の写像の 1 次の倍率（粒の 2 つの位置＋空の位置 1 つ、板 4 枚＋空の板 1 枚）と、乱れを入れた走行。
B. 粒 3 つ：乱れなし、乱れあり（全成分に 2^-20 × cos(√2 n)、n は成分の番号。乱数なし）。κ = 1, 1/2, 1/4, 1/8。
読出し: 粒ごとの強さの割合、粒の外（対角・空き）の割合、ψ_1..3、Φ、Φ'、落ち着いたか（|T_(τ+1) ∓ T_τ| と |T_(τ+2) ∓ T_τ| の小さい方）。
出力: results/<このファイル名>.txt、.tsv
"""
import collections, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
TXT, ROWS = [], ["layout\tphases\tdisturbed\tkappa\ttau\tstrength1\tstrength2\tstrength3\toutside\tpsi1\tpsi2\tpsi3\tPhi\tPhi_back\tstep1\tstep2"]


def say(s):
    TXT.append(s); print(s, flush=True)


def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0])


U = np.eye(4)
E = [np.array([qmul(U[n], U[c]) for c in range(4)]).T for n in range(4)]
RI = np.array([qmul(U[c], U[1]) for c in range(4)]).T
assert all(np.array_equal(e @ RI, RI @ e) for e in E)
LAY = {"ring": ((0, 1), (1, 2), (2, 0)), "chain": ((0, 1), (1, 2), (2, 3)), "apart": ((0, 1), (2, 3), (4, 5))}


def tri(M):
    return sum(m @ M @ m for m in M)


def F(M):
    x = tri(M); return x / np.linalg.norm(x)


def make(pairs, fw, bw, n, plates=4):
    M = np.zeros((plates, 4 * n, 4 * n))
    ph = lambda a: np.cos(a) * np.eye(4) + np.sin(a) * RI
    for (x, y), a, b in zip(pairs, fw, bw):
        for p in (0, 1):
            M[p, 4*x:4*x+4, 4*y:4*y+4] = E[p] @ ph(a)
        for p in (2, 3):
            M[p, 4*y:4*y+4, 4*x:4*x+4] = E[p] @ ph(b)
    return M / np.linalg.norm(M)


def noise(shape):
    return np.cos(np.sqrt(2) * np.arange(np.prod(shape))).reshape(shape)


def coef(M, x, y):
    """塊 (x→y) の、一番強い板の複素の係数の位相（度）"""
    c = [((E[p] * M[p, 4*x:4*x+4, 4*y:4*y+4]).sum() + 1j * ((E[p] @ RI) * M[p, 4*x:4*x+4, 4*y:4*y+4]).sum()) for p in range(4)]
    return max(c, key=abs)


def fold(a):
    a = np.degrees(a) % 180
    return a - 180 if a > 90 else a


def readout(M, pairs, ring):
    s = [sum((M[:, 4*a:4*a+4, 4*b:4*b+4] ** 2).sum() for a, b in ((x, y), (y, x))) for x, y in pairs]
    f, b = [coef(M, x, y) for x, y in pairs], [coef(M, y, x) for x, y in pairs]
    psi = [fold(np.angle(u) + np.angle(v)) if min(abs(u), abs(v)) > 1e-12 else np.nan for u, v in zip(f, b)]
    ok = ring and min(map(abs, f + b)) > 1e-12
    return s, 1 - sum(s), psi, (fold(sum(map(np.angle, f))) if ok else np.nan), (fold(sum(map(np.angle, b))) if ok else np.nan)


def run(M, kappa, steps):
    H = [M]
    for _ in range(steps + 2):
        x = F(H[-1])
        if kappa != 1:
            x = (1 - kappa) * H[-1] + kappa * x; x = x / np.linalg.norm(x)
        H.append(x)
    return H


dist = lambda a, b: min(np.linalg.norm(a - b), np.linalg.norm(a + b))


def part_a():
    n, pl = 3, 5
    M0 = make([(0, 1)], [0], [0], n, pl)
    M1 = F(M0); M2 = F(M1); sg = np.array([np.sign((a * b).sum()) if a.any() else 1 for a, b in zip(M2, M0)])
    say(f"A. one pair: returns after 2 steps up to signs of the plates {sg[:4].astype(int).tolist()}: {np.allclose(M2 * sg[:, None, None], M0)}")
    D = M0.size; J = np.zeros((D, D)); g0, g1 = np.linalg.norm(tri(M0)), np.linalg.norm(tri(M1))
    d1 = lambda M, X: np.array([sum(X[p] @ M[b] @ M[p] + M[p] @ X[b] @ M[p] + M[p] @ M[b] @ X[p] for p in range(pl)) for b in range(pl)])
    for c in range(D):
        X = np.zeros(D); X[c] = 1; X = X.reshape(M0.shape)
        J[:, c] = (d1(M1, d1(M0, X) / g0) / g1 * sg[:, None, None]).ravel()
    cnt = collections.Counter(np.round(np.abs(np.linalg.eigvals(J)), 3).tolist())
    say(f"   two-step growth factors on {D} directions (size of the whole state: 9): " + ", ".join(f"{k:g} x{v}" for k, v in sorted(cnt.items(), reverse=True)))
    for e in (2.0 ** -20, 2.0 ** -7):
        for k in (1, .5, .25, .125):
            H = run((lambda x: x / np.linalg.norm(x))(M0 + e * noise(M0.shape)), k, 400)
            line = []
            for t in (0, 20, 100, 400):
                s, o, psi, _, _ = readout(H[t], [(0, 1)], False)
                line.append(f"{t}: pair {s[0]:.6f} psi {psi[0]:+.3f}")
            say(f"   disturbance 2^{int(np.log2(e))}, kappa {k:g}: " + "  ".join(line) + f"; change in 1 step {dist(H[401], H[400]):.1e}, in 2 steps {dist(H[402], H[400]):.1e}, angle to the start {np.degrees(np.arccos(min(1, abs((H[400]*M0).sum())))):.2f} deg")


def part_b():
    ph = {"all 0": ((0, 0, 0), (0, 0, 0)), "Phi 50": ((50, 0, 0), (0, 0, 0)), "Phi 90": ((90, 0, 0), (0, 0, 0)), "psi 10,20,-30 Phi 50": ((50, 0, 0), (10, 20, -30))}
    for lay, pairs in LAY.items():
        n = max(max(p) for p in pairs) + 1
        for name, (fw, psi) in ph.items():
            if lay != "ring" and not name.startswith(("all", "psi")):
                continue
            f = np.radians(fw); b = np.radians(psi) - f
            for e in (0, 2.0 ** -20):
                for k in (1, .5, .25, .125):
                    M = make(pairs, f, b, n); M = M + e * noise(M.shape); M /= np.linalg.norm(M)
                    steps = 60 if k == 1 else 600
                    H = run(M, k, steps)
                    say(f"\nB. {lay}, {name}, {'disturbed 2^-20' if e else 'not disturbed'}, kappa {k:g}")
                    for t in range(steps + 1):
                        s, o, ps, P, Pb = readout(H[t], pairs, lay == "ring"); d1, d2 = dist(H[t + 1], H[t]), dist(H[t + 2], H[t])
                        ROWS.append(f"{lay}\t{name}\t{int(e > 0)}\t{k:g}\t{t}\t" + "\t".join(f"{x:.6e}" for x in (*s, o, *ps, P, Pb, d1, d2)))
                        if t in ((0, 1, 2, 3, 4, 8, 12, 16, 20, 30, 60) if k == 1 else (0, 2, 10, 20, 50, 100, 200, 600)):
                            say(f"   {t:3d}: strengths {s[0]:.4f} {s[1]:.4f} {s[2]:.4f} outside {o:.4f} | psi {ps[0]:+7.2f} {ps[1]:+7.2f} {ps[2]:+7.2f} | Phi {P:+7.2f} back {Pb:+7.2f} | 1 step {d1:.1e} 2 steps {d2:.1e}")


if __name__ == "__main__":
    part_a(); part_b()
    base = HERE / "results" / pathlib.Path(__file__).stem
    pathlib.Path(str(base) + ".txt").write_text("\n".join(TXT) + "\n", encoding="utf-8")
    pathlib.Path(str(base) + ".tsv").write_text("\n".join(ROWS) + "\n", encoding="utf-8")
