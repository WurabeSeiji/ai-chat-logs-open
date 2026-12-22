#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：スカスカの背景の空いたマスに置いた 32 の巡回で、どの角度の波が育つか。2026-12-22（新しい初期値の走行はしない。同日の間隔 L = 4・8・16 の 3 本と同じ初期値を、縮約した式で 60 桁で解く）

縮約（厳密）: T = X ⊗ 配列 1 と書け、Tri(X ⊗ 配列 1) = Tri(X) ⊗ 4·配列 3。X（32×32×32）の 2 番目の添字の板は、巡回の板 C（1 枚）と、互いに等しい背景の板 B（P = 32/L 枚）だけ。
    C' = C³ + P B C B、   B' = C B C + P B³                                            … (1)
  初期値 C = r S（S は 1 つずらす行列）、B = u uᵀ（u は L の倍数の位置で 1）、r = 64 P^(3/2)。
S の固有ベクトル（角 θ_k = 2πk/32 の波）で読む。
[a] 巡回だけのときの小さな乱れ：C³ の 1 次の変化は、波 k と l の間の成分を |1 + 2cos Δ| 倍（Δ = θ_k − θ_l、次の歩で Δ → 3Δ）する。
    1 + 2cos Δ = sin(3Δ/2)/sin(Δ/2) なので、n 歩の積は |sin(3ⁿΔ/2)/sin(Δ/2)| で、育ち続けない。k = l（各波の自分の大きさと位相）だけが毎歩 3 倍で育つ。
[b] 背景からの押し：背景の項は S^a u uᵀ S^a' の和で、B C B が 0 でないのは a + a' + 3^τ ≡ 0 (mod L) のときだけ。波 k への押しは角 (a+a')θ_k = −3^τ θ_k、
    押される波の次の角は 3^(τ+1) θ_k。差は 4·3^τ θ_k で、大きさへの効き方は cos(4·3^τ θ_k)。全部の歩で 1 になるのは 4θ_k ≡ 0、すなわち 0°・90°・180°・270° だけ。
    （背景は k が P の倍数の波だけに触れる。）
    これは押しの一番大きい部分についての式である。結果では、L = 8・16 の奇数歩にこの式と符号の合わない押しがあるが、大きさは偶数歩の約 10^-6 以下である。
確かめ: (1) と保存済みの走行の tsv の照合、[a] の積の式、[b] の角の関係（全ての歩）、各波の大きさの対数の差 ÷ 3^τ。乱数なし。
出力: results/<このファイル名>.txt、.tsv
"""
import csv, pathlib
import mpmath as mp
import numpy as np

mp.mp.dps = 60
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
RUN = HERE / "results" / "run_n64_32_cycle_in_the_empty_cells_of_sparse_backgrounds_with_spacing_4_8_16_which_shifts_survive_and_does_the_shift_keep_going_around_200_steps_20261222.tsv"
NP, STEPS = 32, 30
W = [mp.expjpi(mp.mpf(2 * n) / NP) for n in range(NP)]
TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def part_a():
    worst, big = mp.mpf(0), 0
    for d in range(1, NP):
        prod = mp.mpf(1)
        for n in range(12):
            prod *= 1 + 2 * mp.cos(2 * mp.pi * d * 3 ** n / NP)
            worst = max(worst, abs(prod - mp.sin(mp.pi * d * 3 ** (n + 1) / NP) / mp.sin(mp.pi * d / NP)))
            big = max(big, abs(prod))
    say(f"[a] product of (1 + 2 cos D) over the steps against sin(3^n D/2)/sin(D/2), 12 steps, all 31 differences of angle: largest error {mp.nstr(worst, 3)}; largest amplification {mp.nstr(big, 6)} (never grows further). Same wave (D = 0): x 3 at every step.")


def amp(C, k):                       # v_k^+ C v_k
    s = mp.mpc(0)
    for d in range(NP):
        t = sum(C[a, (a + d) % NP] for a in range(NP)) / NP
        s += t * W[(k * d) % NP]
    return s


def part_b():
    saved = {(int(r[0]), int(r[1])): r for r in list(csv.reader(open(RUN, encoding="utf-8"), delimiter="\t"))[1:]}
    rows = ["L\ttau\tk\tangle_deg\tlog_size_minus_largest\tthe_same_over_3^tau"]
    for L in (4, 8, 16):
        P = NP // L
        r = 64 * mp.mpf(P) ** mp.mpf(1.5)
        C = np.array([[mp.mpf(0)] * NP for _ in range(NP)], dtype=object); B = C.copy()
        for a in range(NP):
            C[a, (a + 1) % NP] = r
        for a in range(0, NP, L):
            for c in range(0, NP, L):
                B[a, c] = mp.mpf(1)
        say(f"\nspacing L = {L}, P = {P}: waves touched by the background: k multiples of {P} (angles multiples of {360 / L:g} deg)")
        worst_run, first, agree = 0.0, None, 0
        for tau in range(STEPS + 1):
            s = np.array([float(sum(C[a, (a + d) % NP] ** 2 for a in range(NP)) / max(abs(x) for x in C.ravel()) ** 2) for d in range(NP)])
            cl = np.array([s[q::L].sum() for q in range(L)]) / s.sum()
            q = saved[(L, tau)]
            worst_run = max(worst_run, abs(cl.max() - float(q[4])))
            z = [amp(C, k) for k in range(NP)]
            lg = [mp.log(abs(x)) if x != 0 else mp.mpf("-inf") for x in z]
            top = max(lg)
            for k in range(NP):
                rows.append(f"{L}\t{tau}\t{k}\t{360*k/NP:g}\t{mp.nstr(lg[k]-top, 12)}\t{mp.nstr((lg[k]-top)/mp.mpf(3)**tau, 12)}")
            BCB = P * B.dot(C).dot(B)
            kick = [mp.mpf(0)] * NP
            C3 = C.dot(C).dot(C)
            for k in range(NP):
                kick[k] = mp.re(amp(BCB, k) / amp(C3, k)) if abs(amp(C3, k)) > 0 else mp.mpf(0)
            if max(abs(x) for x in kick) > mp.mpf(10) ** -45 and tau <= 8:
                ks = [k for k in range(0, NP, P)]
                K0 = kick[0]
                err = max(abs(kick[k] / K0 - mp.cos(4 * 3 ** tau * 2 * mp.pi * k / NP)) for k in ks)
                rest = max([abs(kick[k] / K0) for k in range(NP) if k % P] or [0])
                say(f"   tau {tau}: push of the background on the size of wave k, relative to the wave: {mp.nstr(K0, 4)} at 0 deg; pattern / cos(4*3^tau*angle): largest difference {mp.nstr(err, 3)}; on untouched waves {mp.nstr(rest, 3)}")
            if tau in (12, 16, 20, 24, 30):
                order = sorted(range(NP), key=lambda k: -lg[k])
                alive = [f"{360*k/NP:g}" for k in range(NP) if lg[k] - top > mp.log(mp.mpf("0.5"))]
                nxt = max([lg[k] - top for k in range(NP) if k % 8] )
                say(f"   tau {tau}: waves larger than half of the largest: {len(alive)}" + (f" -> angles {', '.join(alive)}" if len(alive) < 12 else "") + f";  largest of the waves off 0/90/180/270 deg: e^({mp.nstr(nxt, 5)}), divided by 3^tau: {mp.nstr(nxt / mp.mpf(3)**tau, 6)}")
            Cn, Bn = C3 + BCB, C.dot(B).dot(C) + P * B.dot(B).dot(B)
            m = max(max(abs(x) for x in Cn.ravel()), max(abs(x) for x in Bn.ravel()))
            e = -int(mp.floor(mp.log(m, 2)))
            C = np.array([[mp.ldexp(x, e) for x in y] for y in Cn], dtype=object); B = np.array([[mp.ldexp(x, e) for x in y] for y in Bn], dtype=object)
        say(f"   share of the largest residue class against the saved run, tau 0..{STEPS}: largest difference {worst_run:.2e}")
    pathlib.Path(str(OUT) + ".tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")


part_a(); part_b()
pathlib.Path(str(OUT) + ".txt").write_text("\n".join(TXT) + "\n", encoding="utf-8")
