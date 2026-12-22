#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：長さ 32 の巡回（2×2×2 の配列 32 個、i の対 a・k の対 a+1・j の対は共通）を、背景の上に置く。N = 64、24 歩。2026-12-22
背景:
  none   : 背景なし（対照）
  sparse : 『基点』の状態。i・j・k の対がどれも 4 の倍数（0,4,...,28）の位置に配列 1（512 個、4,096 マス）。巡回の k と i の対の差は奇数なので、巡回は空のマスに入る。
  packed : 全位置に配列 1（262,144 マス）。巡回の位置のマスを置き換える。
巡回の j の対: 0（sparse では背景も使う対）、または 1（sparse では背景が使わない対）。
大きさ: 背景は ±1、巡回は ±r。r = 1（等しい）、R、R·(1 ± 1/64)、4R、64R、1024R。R は両方が単独のとき 1 歩の倍率が等しくなる比 P^(3/2)（倍率は背景 4P³、巡回 4r²。P = 背景の 1 軸の対の数、sparse 8、packed 32）。
計算: Tri(T)_ijk = Σ_p (M_p M_j M_p)_ik（M_j は 2 番目の添字 j の 64×64 行列）。倍精度。毎歩、全体を 2 のべき乗でそろえる（桁の移動だけで、比は変わらない）。乱数・種は使わない。
  R が無理数なので、つり合いの条件は倍精度の丸めの分だけ外れて始まる。
読出し（毎歩）: 1 歩ごとに配列 1 と 3 が入れ替わることを入れて、T を  b × 背景 + a × 巡回（対の差 3^τ mod 32）+ 残り  に最小二乗で分け、|a/b| ÷ R、巡回の残る割合、残りの大きさの割合（二乗和）を書く。
  最後の歩で、巡回の j の対の 2 枚の中の塊（i の対 a、k の対 c の 32×32 個）を、差 c − a ごとに平均した大きさの最大と最小を書く（同じなら、巡回の並びは残っていない）。
  また、T と Tri² (T) の向きの一致（1 − |余弦|）も書く（0 なら 2 歩で元に戻る止まった状態）。
出力: results/<このファイル名>.txt、.tsv
"""
import pathlib
import numpy as np

OUT = pathlib.Path(__file__).resolve().parent / "results" / pathlib.Path(__file__).stem
NP, STEPS = 32, 24
A1 = np.array([1, 1, 1, -1, -1, -1, 1, -1], float).reshape(2, 2, 2)


def tri(T):
    M = T.transpose(1, 0, 2)
    H = np.zeros_like(M)
    for p in range(M.shape[0]):
        if M[p].any():
            H += M[p] @ M @ M[p]
    return H.transpose(1, 0, 2)


A3 = tri(A1) / 4
assert np.array_equal(tri(A3), 4 * A1)


def place(pairs, arr):
    P = np.zeros((NP, NP, NP))
    for t in pairs:
        P[t] = 1
    return np.kron(P, arr)


def bg(kind, arr):
    if kind == "sparse":
        r = range(0, NP, 4)
        return place([(a, b, c) for a in r for b in r for c in r], arr)
    return np.kron(np.ones((NP,) * 3), arr)


def cyc(shift, j, arr):
    return place([(a, j, (a + shift) % NP) for a in range(NP)], arr)


def main():
    txt, rows = [], ["background\tj_pair\tr_over_R\ttau\tshift\ta_over_b_over_R\tshare_background\tshare_cycle\tshare_rest\tcells_above_2^-40_of_max"]
    cases = [("none", 0, None)] + [(k, j, f) for k, js in (("sparse", (1, 0)), ("packed", (0,))) for j in js for f in ("equal", 63 / 64, 1.0, 65 / 64, 4.0, 64.0, 1024.0)]
    for kind, j, f in cases:
        P = {"sparse": 8, "packed": 32, "none": 1}[kind]; R = P ** 1.5
        r = 1.0 if f in (None, "equal") else R * f
        c = cyc(1, j, A1)
        T = r * c if kind == "none" else np.where(c != 0, r * c, bg(kind, A1))
        shift, line = 1, []
        for tau in range(STEPS + 1):
            arr = A1 if tau % 2 == 0 else A3
            C = cyc(shift, j, arr); tot = (T * T).sum()
            if kind == "none":
                a, b = (T * C).sum() / (C * C).sum(), 0.0
                fit_b = np.zeros_like(T)
            else:
                Bk = bg(kind, arr)
                G = np.array([[(Bk * Bk).sum(), (Bk * C).sum()], [(Bk * C).sum(), (C * C).sum()]])
                b, a = np.linalg.solve(G, [(T * Bk).sum(), (T * C).sum()]); fit_b = b * Bk
            rest = T - fit_b - a * C
            sb, sc, sr = (fit_b ** 2).sum() / tot, ((a * C) ** 2).sum() / tot, (rest ** 2).sum() / tot
            ratio = abs(a / b) / R if b else float("inf")
            cells = int((np.abs(T) > np.abs(T).max() * 2.0 ** -40).sum())
            rows.append(f"{kind}\t{j}\t{r/R:.6g}\t{tau}\t{shift}\t{ratio:.6e}\t{sb:.6e}\t{sc:.6e}\t{sr:.6e}\t{cells}")
            if tau in (0, 1, 2, 3, 4, 5, 6, 8, 12, 16, 24):
                line.append(f"     tau {tau:2d} shift {shift:2d}: (a/b)/R = {ratio:.4e}  background {sb:.4f}  cycle {sc:.4f}  rest {sr:.4f}  cells {cells}")
            T = tri(T); T = np.ldexp(T, -int(np.frexp(np.abs(T).max())[1])); shift = shift * 3 % NP
        blk = np.sqrt((T.reshape(NP, 2, NP, 2, NP, 2)[:, :, j] ** 2).sum(axis=(1, 2, 4)))
        by = np.array([np.mean([blk[x, (x + d) % NP] for x in range(NP)]) for d in range(NP)])
        T2 = tri(tri(T)); dev = 1 - abs((T * T2).sum()) / np.sqrt((T * T).sum() * (T2 * T2).sum())
        line.append(f"     after the last step: mean block size at the j pair of the cycle by shift c-a: largest {by.max():.6e} at {int(by.argmax())}, smallest {by.min():.6e} at {int(by.argmin())}; second largest {np.sort(by)[-2]:.6e};  1-|cos(T, Tri^2 T)| = {dev:.2e}")
        txt += [f"background {kind}, j pair of the cycle {j}, size of the cycle r = {r:.6g} (R = {R:.6g}, r/R = {r/R:.6g})"] + line
        print("\n".join(txt[-len(line) - 1:]), flush=True)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    pathlib.Path(str(OUT) + ".tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
