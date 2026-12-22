#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析と走行：粒 2 つのつながり方ごとに、強さ（R）の比のずれが 1 歩で何倍になるか。比を保つつながり方の長い走行。2026-12-22
A. つながり方ごとに、片方を (1 + 2^-30) 倍し、強さの比の対数のずれを 8 歩追う（倍精度）。
   apart       : 位置を共有しない、板は同じ 4 枚            share_site : 位置を 1 つ共有、板は同じ
   other_plates: 同じ 2 つの位置、板は別の 4 枚            site+plates : 位置を 1 つ共有、板は別
   apart+plates: 位置も板も別
B. 同じ 2 つの位置・別の板で、板に乗せる単位の組を全部調べる。行きの板 2 枚と帰りの板 2 枚に単位 1, i, j, k（重複可）、粒 2 つで 5,050 通り。
   位相 0・強さ同じのとき z_b → z_b Σ_(p は b と逆向き) σ_pb z_p² なので、対数のずれの 1 歩の行列は K = 1 + O、O は行きと帰りを入れ替える成分だけ。
   O の固有値は ±ω の対で現れるので、K の固有値 1 ± ω のどちらかは必ず絶対値 1 以上。つまり、このつながり方では比のずれは縮まず、最良でも 1 倍（変わらない）。
   全部の組で K の固有値を出し、強さの比（全体の大きさ以外）の最大の倍率の分布を書く。全部の板の倍率の絶対値がそろう組（同じ形を保つ組）だけを数える。
C. other_plates の長い走行（20,000 歩）：粒 2 つの始めの強さの比 1、1.1、2、位相は別々（右掛けの単位 i の角と、単位 i または j の角）、
   薄い残り 0、中だけ 2^-10、外だけ 2^-14・2^-12。読むもの: 強さの割合、比、それぞれの位相 Ω1・Ω2、2 つの位相の差の角 Δ（X1 と X2 の間の回転角）、外の割合。
乱数なし。毎歩大きさをそろえる（比だけを見る）。出力: results/<このファイル名>.txt
"""
import collections, importlib.util, itertools, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("t", HERE / "run_three_pairs_of_blocks_with_quaternion_unit_plates_on_a_triangle_a_chain_or_apart_two_body_and_three_body_phases_with_and_without_damping_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
RR = [np.array([R.qmul(R.U[c], R.U[n]) for c in range(4)]).T for n in range(4)]       # 右掛け
TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def tri(M):
    return np.einsum("pbij,pjk->bik", M[:, None] @ M[None, :], M, optimize=True)


def put(M, sites, plates, amp=1.0, back=np.eye(4)):
    (x, y), P = sites, plates
    for n, p in enumerate(P):
        a, b = (x, y) if n < 2 else (y, x)
        M[p, 4*a:4*a+4, 4*b:4*b+4] += amp * R.E[n] @ (np.eye(4) if n < 2 else back)


def strength(M, sites, plates):
    (x, y) = sites
    return sum((M[p, 4*a:4*a+4, 4*b:4*b+4] ** 2).sum() for p in plates for a, b in ((x, y), (y, x)))


P1, P2 = (0, 1, 2, 3), (4, 5, 6, 7)
WAY = {"apart": ((0, 1), (2, 3), P1), "share_site": ((0, 1), (1, 2), P1), "other_plates": ((0, 1), (0, 1), P2),
       "site+plates": ((0, 1), (1, 2), P2), "apart+plates": ((0, 1), (2, 3), P2)}


def part_a():
    say("A. deviation of ln(strength ratio) divided by its first value, steps 0..8")
    for name, (s1, s2, q2) in WAY.items():
        M = np.zeros((9, 16, 16)); put(M, s1, P1, 1 + 2.0 ** -30); put(M, s2, q2); v = []
        for t in range(9):
            v.append(.5 * np.log(strength(M, s1, P1) / strength(M, s2, q2))); M = tri(M); M /= np.linalg.norm(M)
        say(f"   {name:13s}: " + ", ".join(f"{x / v[0]:.3f}" for x in v) + f"   outside the two pairs after 8 steps {1 - (strength(M, s1, P1) + strength(M, s2, q2)):.1e}")


def part_b():
    sig = np.array([[int(R.qmul(R.qmul(R.U[p], R.U[b]), R.U[p])[b]) for b in range(4)] for p in range(4)])
    two = list(itertools.combinations_with_replacement(range(4), 2)); kinds = list(itertools.product(two, two))
    cnt, ex, bad = collections.Counter(), {}, 0
    for (f1, b1), (f2, b2) in itertools.combinations_with_replacement(kinds, 2):
        F, Bk = list(f1 + f2), list(b1 + b2)
        cF = np.array([sum(sig[p, b] for p in Bk) for b in F]); cB = np.array([sum(sig[p, b] for p in F) for b in Bk])
        if len(set(np.abs(cF))) > 1 or len(set(np.abs(cB))) > 1 or cF[0] == 0 or cB[0] == 0:
            bad += 1; continue
        O = np.zeros((8, 8))
        O[:4, 4:] = [[2 * sig[p, b] / c for p in Bk] for b, c in zip(F, cF)]
        O[4:, :4] = [[2 * sig[p, b] / c for p in F] for b, c in zip(Bk, cB)]
        w = np.abs(np.linalg.eigvals(np.eye(8) + O)); w = sorted(w, reverse=True)
        d = np.array([1, 1, 0, 0, 1, 1, 0, 0]) - .5                       # 粒 1 と粒 2 の強さの比の方向
        K = np.eye(8) + O; x = d.copy(); same = np.allclose(K @ d, (d @ K @ d) / (d @ d) * d)
        key = (round(float(np.linalg.norm(K @ K @ d) / np.linalg.norm(d)) ** .5, 3), round(float(w[1]), 3))
        cnt[key] += 1; ex.setdefault(key, ((f1, b1), (f2, b2)))
    nm = lambda k: "".join("1ijk"[u] for u in k[0]) + "|" + "".join("1ijk"[u] for u in k[1])
    say(f"\nB. same two sites, other plates, all choices of the units: {bad} of {sum(cnt.values()) + bad} do not keep equal sizes of the plates. The others, by (growth of the ratio per step over 2 steps, second largest growth of all strength directions):")
    for k, v in sorted(cnt.items()):
        say(f"   {k}: {v}   e.g. {nm(ex[k][0])} and {nm(ex[k][1])}  (units forward|back)")


def ang(A):
    return np.degrees(np.arccos(np.clip(np.trace(A) / (2 * np.linalg.norm(A)), -1, 1)))


def part_c(steps=20000):
    say(f"\nC. two pairs on the same two sites and on other plates, {steps} steps; sites 0,1 and one empty site, plates 8 + 1 empty")
    q = lambda n, c, s: c * np.eye(4) + s * RR[n]
    ph = {"axes i,i": (q(1, .6, .8), q(1, 5/13, 12/13)), "axes i,j": (q(1, .6, .8), q(2, 5/13, 12/13))}
    ins = np.zeros((9, 12, 12), bool)
    for p in range(8):
        a, b = (0, 1) if p % 4 < 2 else (1, 0); ins[p, 4*a:4*a+4, 4*b:4*b+4] = True
    X = np.cos(np.sqrt(2) * np.arange(ins.size)).reshape(ins.shape)
    for pn, (b1, b2) in ph.items():
        for amp in (1.0, 1.1, 2.0):
            for rn, res in (("none", 0 * X), ("inside 2^-10", 2.0 ** -10 * X * ins), ("outside 2^-14", 2.0 ** -14 * X * ~ins), ("outside 2^-12", 2.0 ** -12 * X * ~ins)):
                M = np.zeros((9, 12, 12)); put(M, (0, 1), P1, amp, b1); put(M, (0, 1), P2, 1, b2)
                M = M / np.linalg.norm(M) + res; M /= np.linalg.norm(M)
                rec, life, r0 = [], None, None
                for t in range(steps + 1):
                    a, b = strength(M, (0, 1), P1), strength(M, (0, 1), P2); ra = np.sqrt(a / b) if b > 0 else np.inf
                    r0 = ra if r0 is None else r0
                    if life is None and (abs(np.log(ra / r0)) > .05 or 1 - a - b > .02):
                        life = t
                    if t in (0, 1, 2, 10, 100, 1000, 10000, steps) or t > steps - 200:
                        B = M.reshape(9, 3, 4, 3, 4); x, y = (0, 1) if t % 2 == 0 else (1, 0)
                        A1, A2, C1, C2 = B[0, x, :, y], B[4, x, :, y], B[2, y, :, x] , B[6, y, :, x]
                        rec.append((t, ra, ang(A1 @ C1 @ R.E[2].T), ang(A2 @ C2 @ R.E[2].T), ang(C1 @ C2.T), ang(A1 @ A2.T), 1 - a - b))
                    M = tri(M); M /= np.linalg.norm(M)
                L = np.array([z[1:] for z in rec if z[0] > steps - 200])
                say(f"   {pn}, ratio {amp}, residue {rn}: leaves the start (ratio 5% or outside 0.02) at step {life}; ratio at 0,10,100,1000,20000: " + ", ".join(f"{z[1]:.5f}" for z in rec if z[0] in (0, 10, 100, 1000, steps))
                    + f"; last 200 steps: Omega1 {L[:,1].min():.0f}..{L[:,1].max():.0f}, Omega2 {L[:,2].min():.0f}..{L[:,2].max():.0f}, angle between the two (back) {L[:,3].min():.2f}..{L[:,3].max():.2f}, (forward) {L[:,4].min():.2f}..{L[:,4].max():.2f}, outside {L[:,5].max():.1e}")


part_a(); part_b(); part_c()
(HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text("\n".join(TXT) + "\n", encoding="utf-8")
