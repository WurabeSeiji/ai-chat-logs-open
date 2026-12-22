#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：巡回の波 × 四元数の単位（1, i, j, k）を板にした、非可換の組。2 つの波の比は動くか、形は残るか。2026-12-22
状態: 2 番目の添字の板 M_b = Z_b ⊗ E_b。E_b は単位 1, i, j, k の左掛けの 4×4 実行列、Z_b は長さ L の巡回行列（始めは S^(a_b)、a だけずらす）。大きさは全部 1。
  （1・3 番目の添字の数は 4L。板の数は単位の数。残りの板は空とみなす。12/22 の可換の場合の配列 1 の因子は入れていない。）
式: M_b → Σ_p M_p M_b M_p。波 k の値 z_b で  z_b → z_b Σ_p σ_pb z_p²、 σ_pb = E_p E_b E_p の符号（±E_b）。   … (1)
  単位が可換（{1, i} など）なら σ_pb は b によらず、比は変わらない。反可換の組があると倍率が b で変わり、比が動きうる。
調べ方: 単位の組（2 個以上、i・j・k の入れ替えを除く 5 通り：1i, ij, 1ij, ijk, 1ijk）× ずれ a_b の全部。L = 5, 7, 16（3 倍が 4、6、4 歩で一巡する長さ）。
  25 歩まで（倍精度の丸めが 3 倍ずつ育っても 10^-3 以下。毎歩、全体を最大の大きさでそろえる）。乱数なし。
  （最初の版は 42 歩まで使っていて、丸めが育った領域で「比が戻らない」と誤って分類した。直した。）
分類（τ = 8..13 と、その 12 歩後まで）: 
  波の残り方：全部の板・波のうち、最大の 10^-3 より大きいもの。L 本全部が残る板が 2 枚以上あるか。
  比の動き：残った波で z_b/z_c（符号は無視）が 1 歩でも変わるか。変わるとき、比が元に戻るまでの歩数（1..12、戻らなければ 0）。
  形：残った板のそれぞれの波の強さがそろっているか（最小÷最大 > 0.999。局在を保つための必要条件）。
出力: results/<このファイル名>.txt
"""
import warnings
import collections, itertools, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
TXT = []
warnings.filterwarnings('ignore', category=RuntimeWarning)   # 消えた波どうしの割り算（使わない）
W0, NS = 8, 6                      # 見る歩 τ = 8..13 と、その 12 歩後まで（最大 25 歩）


def say(s):
    TXT.append(s); print(s, flush=True)


def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0])


U = np.eye(4, dtype=int)
E = [np.array([qmul(U[n], U[c]) for c in range(4)]).T for n in range(4)]
SIG = np.array([[int(qmul(qmul(U[p], U[b]), U[p])[b]) for b in range(4)] for p in range(4)])


def check():
    L, sh = 5, (1, 2, 4, 3)
    S = np.roll(np.eye(L, dtype=object), 1, axis=1).astype(int).astype(object)
    P = lambda n: np.linalg.matrix_power(S, n)
    M = [np.kron(P(a), E[b].astype(object)) for b, a in enumerate(sh)]
    Z = [P(a) for a in sh]
    ok = True
    for _ in range(3):
        M = [sum(M[p].dot(M[b]).dot(M[p]) for p in range(4)) for b in range(4)]
        Z = [Z[b].dot(sum(int(SIG[p, b]) * Z[p].dot(Z[p]) for p in range(4))) for b in range(4)]
        ok &= all((M[b] == np.kron(Z[b], E[b].astype(object))).all() for b in range(4))
    say(f"formula (1) against Tri itself, L = {L}, units 1,i,j,k, 3 steps, integers: {ok}")
    say("signs sigma_pb (rows p, columns b = 1,i,j,k): " + str(SIG.tolist()))


def exact(L, un, name, good):
    """残った候補を整数で解き直す。Z_b を巡回群の整数係数の和で持ち、毎歩、共通の約数で割る。各板の 0 でないマスの数と位置、始めと同じ形かを見る。"""
    def mul(a, b):
        c = [0] * L
        for x, u in enumerate(a):
            if u:
                for y, v in enumerate(b):
                    if v:
                        c[(x + y) % L] += u * v
        return c
    cnt, ex = collections.Counter(), {}
    from math import gcd
    for sh in good:
        Z = [[int(x == a) for x in range(L)] for a in sh]
        tr = [Z]
        for _ in range(24):
            sq = [mul(z, z) for z in Z]
            Z = [mul(Z[b], [sum(int(SIG[un[p], un[b]]) * sq[p][x] for p in range(len(un))) for x in range(L)]) for b in range(len(un))]
            g = 0
            for z in Z:
                for v in z:
                    g = gcd(g, v)
            Z = [[v // g for v in z] for z in Z] if g else Z
            tr.append(Z)
        cells = [[sum(v != 0 for v in z) for z in Z] for Z in tr]
        single = all(c == 1 for cc in cells for c in cc)
        if single:
            pos = [[next(x for x, v in enumerate(z) if v) for z in Z] for Z in tr]
            rel = [tuple((p - q[0]) % L for p in q[1:]) for q in pos]
            per = next((d for d in range(1, 13) if all(rel[s] == rel[s + d] for s in range(12))), 0)
            size = {tuple(abs(next(v for v in z if v)) for z in Z) for Z in tr}
            key = f"one cell per plate at every step 0..24, sizes {'equal' if size == {(1,) * len(un)} else 'not equal'}, relative positions return after {per} steps"
        else:
            key = "a plate has more than one nonzero cell at some step"
            rel = [tuple(c) for c in cells]
        cnt[key] += 1; ex.setdefault(key, []).append((sh, rel[:7]))
    if good:
        say(f"   exact integers for the {len(good)} candidates (all waves on >= 2 plates, even strength, ratio moves):")
        for k, v in cnt.most_common():
            say(f"      {v:5d}  {k}")
            for sh, r in ex[k][:2]:
                say(f"             shifts {sh}: " + ("positions relative to the first plate, steps 0..6: " if "one cell" in k else "nonzero cells per plate, steps 0..6: ") + str(r))


def main():
    check()
    for L in (5, 7, 16):
        th = 2j * np.pi * np.arange(L) / L
        for name, un in (("1i", (0, 1)), ("ij", (1, 2)), ("1ij", (0, 1, 2)), ("ijk", (1, 2, 3)), ("1ijk", (0, 1, 2, 3))):
            sg = SIG[np.ix_(un, un)]
            A = np.array(list(itertools.product(range(L), repeat=len(un))))
            z = np.exp(A[:, :, None] * th[None, None, :])
            H = []
            for t in range(W0 + NS + 13):
                if t >= W0:
                    H.append(z)
                z = z * np.einsum("pb,npk->nbk", sg, z ** 2)
                m = np.abs(z).max(axis=(1, 2), keepdims=True); z = np.where(m > 1e-12, z / np.where(m > 0, m, 1), 0)
            H = np.array(H)                                   # time, state, plate, wave
            cnt, ex, good = collections.Counter(), {}, []
            for n in range(len(A)):
                h = H[:, n]
                if not np.abs(h[0]).any():
                    cnt["vanishes"] += 1; continue
                alive = (np.abs(h) > 1e-3).all(axis=0)
                full = alive.all(axis=1).sum()
                flat = all(np.abs(h[0, b]).min() > .999 * np.abs(h[0, b]).max() for b in range(len(un)) if alive[b].any()) if alive.any() else False
                per = 1
                for b, c in itertools.combinations(range(len(un)), 2):
                    w = alive[b] & alive[c]
                    if w.any():
                        r = h[:, b][:, w] / h[:, c][:, w]
                        same = lambda x, y: min(np.abs(x - y).max(), np.abs(x + y).max()) < 1e-2
                        p = next((d for d in range(1, 13) if all(same(r[s], r[s + d]) for s in range(NS))), 0)
                        per = 0 if (p == 0 or per == 0) else int(np.lcm(per, p))
                lost = "all waves on >=2 plates" if full >= 2 else ("all waves on 1 plate" if full == 1 else "some waves lost")
                key = (lost, "even strength" if flat else "uneven strength", "ratio fixed" if per == 1 else ("ratio does not return within 12" if per == 0 else f"ratio moves, period {per}"))
                if full >= 2 and flat and per != 1:
                    good.append(tuple(int(x) for x in A[n]))
                cnt[key] += 1; ex.setdefault(key, tuple(int(x) for x in A[n]))
            say(f"\nL = {L}, units {name}: {len(A)} choices of the shifts")
            for k, v in cnt.most_common():
                say(f"   {v:6d}  {k if isinstance(k, str) else ' | '.join(k)}" + (f"   e.g. shifts {ex[k]}" if k in ex else ""))
            exact(L, un, name, good)
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text("\n".join(TXT) + "\n", encoding="utf-8")


main()
