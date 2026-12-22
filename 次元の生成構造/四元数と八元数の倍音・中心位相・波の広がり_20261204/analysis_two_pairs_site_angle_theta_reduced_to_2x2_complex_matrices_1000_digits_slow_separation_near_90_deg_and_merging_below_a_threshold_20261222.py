#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：板を分けた 2 つの粒の、位置の向きの角 θ の動き。2×2 の複素行列 4 枚に縮めて 1,000 桁で追う。2026-12-22
縮約: 位置の側は u ∈ {e0, e2}、v ∈ {e1, e3} の 2 次元ずつ、位相は右掛けの単位 i だけなので複素数。粒 n の行き F_n（u→v）、帰り B_n（v→u）は 2×2 の複素行列。
     F_m → Σ_n B_n F_m B_n （次の帰り… v→u の側へ）、 B_m → Σ_n F_n B_m F_n （次の行き）      （共通の 2 倍と板の符号は除く）
A. 倍精度の、もとの Tri（同日の run_two_pairs_whose_site_directions_…）の θ_L、θ_R、強さの割合と、20 歩まで照合する。
   もとの読出しは板 0, 1 を読むので、偶数歩は行き、奇数歩は帰り。（最初の版は奇数歩も行きを読んでいて、4.4 度ずれた。）
B. 境目 θ* を二分法で求める（強さ 1:1、φ = θ）。θ* より小さいと 0°へ、大きいと 90°の側へ。
C. θ0 = 66..89 度で 1,000 歩。角 θ_L（u の側）、θ_R（v の側）、強さの割合、向きに乗っている割合、位相 Ω（各粒の行きと帰りの積の位相）、2 歩ごとの角の動き。
D. 強さ 1:(1+2^-20) と位相の始めの値を変えた場合。
読出しの割り算だけ。そろえ直しは 2 のべき乗。乱数なし。出力: results/<このファイル名>.txt、.tsv
"""
import csv, pathlib
import mpmath as mp

mp.mp.dps = 1000
HERE = pathlib.Path(__file__).resolve().parent
TXT, ROWS = [], ["case\ttheta0\ttau\ttheta_L\ttheta_R\tshare1\tdirection_share\tomega1\tomega2"]


def say(s):
    TXT.append(s); print(s, flush=True)


mm = lambda A, B: tuple(tuple(A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in (0, 1)) for i in (0, 1))
add = lambda A, B: tuple(tuple(A[i][j] + B[i][j] for j in (0, 1)) for i in (0, 1))
n2 = lambda A: sum(mp.re(x) ** 2 + mp.im(x) ** 2 for r in A for x in r)


def step(S):
    F, B = S
    f = [add(mm(mm(F[0], B[m]), F[0]), mm(mm(F[1], B[m]), F[1])) for m in (0, 1)]
    b = [add(mm(mm(B[0], F[m]), B[0]), mm(mm(B[1], F[m]), B[1])) for m in (0, 1)]
    top = max(abs(x) for M in f + b for r in M for x in r); e = -int(mp.floor(mp.log(top, 2)))
    sc = lambda M: tuple(tuple(mp.ldexp(mp.re(x), e) + 1j * mp.ldexp(mp.im(x), e) for x in r) for r in M)
    return [sc(x) for x in f], [sc(x) for x in b]


def start(deg, phi=None, amp=mp.mpf(1), ph=((3, 4, 5), (5, 12, 13))):
    t = mp.radians(mp.mpf(deg)); p = t if phi is None else mp.radians(mp.mpf(phi))
    U, V = [(1, 0), (mp.cos(t), mp.sin(t))], [(1, 0), (mp.cos(p), mp.sin(p))]
    F, B = [], []
    for n in (0, 1):
        a = 1 if n == 0 else amp; z = mp.mpc(mp.mpf(ph[n][0]) / ph[n][2], mp.mpf(ph[n][1]) / ph[n][2])
        F.append(tuple(tuple(mp.mpc(a * U[n][i] * V[n][j]) for j in (0, 1)) for i in (0, 1)))
        B.append(tuple(tuple(a * V[n][i] * U[n][j] * z for j in (0, 1)) for i in (0, 1)))
    return F, B


def direction(M, side):
    """実部をとった 2×2 のグラム行列の大きい方の固有ベクトルの角と割合（もとの読出しと同じ）"""
    g = [[sum(mp.re((M[i][k] * mp.conj(M[j][k])) if side == 0 else (M[k][i] * mp.conj(M[k][j]))) for k in (0, 1)) for j in (0, 1)] for i in (0, 1)]
    a, b, c = g[0][0], g[0][1], g[1][1]; r = mp.sqrt((a - c) ** 2 / 4 + b * b)
    return mp.atan2(b, (a - c) / 2) / 2, ((a + c) / 2 + r) / (a + c)


def read(S):
    F, B = S; (a1, f1), (a2, f2) = direction(F[0], 0), direction(F[1], 0); (b1, f3), (b2, f4) = direction(F[0], 1), direction(F[1], 1)
    d = lambda x, y: float(mp.degrees(mp.acos(min(mp.mpf(1), abs(mp.cos(x - y))))))
    s = [n2(F[n]) + n2(B[n]) for n in (0, 1)]
    om = [float(mp.degrees(mp.arg(sum(mm(F[n], B[n])[i][i] for i in (0, 1))))) for n in (0, 1)]
    return d(a1, a2), d(b1, b2), float(s[0] / (s[0] + s[1])), float(min(f1, f2, f3, f4)), *om


def track(name, deg, steps, marks, **k):
    S = start(deg, **k); line, path = [], []
    for t in range(steps + 1):
        if t in marks or t % 10 == 0 or t < 40:
            r = read(S); path.append((t, *r)); ROWS.append(f"{name}\t{deg}\t{t}\t" + "\t".join(f"{x:.8f}" for x in r))
            if t in marks:
                line.append(f"{t}: {r[0]:.4f} {r[2]:.3f} {r[3]:.4f}")
        if t < steps:
            S = step(S)
    dev = max(abs(p[3] - .5) for p in path); name.startswith('C') and say(f"  (theta0 {deg}: largest |share - 0.5| {dev:.1e})")
    return line, path


def main():
    old = {(int(r[2]), int(r[5])): r[6] for r in list(csv.reader(open(HERE / "results" / "run_two_pairs_whose_site_directions_differ_by_an_angle_theta_between_0_and_90_deg_does_theta_move_by_itself_and_do_both_pairs_stay_20261222.tsv", encoding="utf-8"), delimiter="\t"))[1:] if r[0] == "True" and r[1] == "both" and r[3] == "1" and r[4] == "0"}
    w = ws = 0
    for d in (30, 60, 75, 85):
        S = start(d)
        for t in range(21):
            o = old[d, t].split(); a, b = (float(x) for x in o[0].split("/")); r = read(S if t % 2 == 0 else (S[1], S[0]))
            w = max(w, abs(r[0] - a), abs(r[1] - b)); ws = max(ws, abs(r[2] - float(o[1]))); S = step(S)
    say(f"A. theta of the reduced map against Tri itself, theta0 = 30, 60, 75, 85, steps 0..20: largest difference {w:.4f} deg, of the share of pair 1 {ws:.4f} (the saved values have 2 and 3 decimals)")
    lo, hi = mp.mpf(60), mp.mpf(75)
    for _ in range(30):
        mid = (lo + hi) / 2; S = start(mid)
        for t in range(60):
            S = step(S)
            th = read(S)[0]
            if t > 5 and (th < 5 or th > 75):
                break
        lo, hi = (mid, hi) if th < 45 else (lo, mid)
    say(f"B. threshold for equal strengths and these phases: theta* between {mp.nstr(lo, 11)} and {mp.nstr(hi, 11)} deg")
    mk = (0, 1, 2, 4, 10, 20, 50, 100, 200, 400, 700, 1000)
    say("\nC. tau: theta_L (deg), share of pair 1, share of a pair on one direction")
    for d in (60, 66, 70, 75, 80, 85, 88, 89):
        line, path = track("C", d, 1000, mk); say(f"  theta0 {d}: " + " | ".join(line))
        z = [p for p in path if p[0] >= 100]; up = sum(b[1] < a[1] - 1e-9 for a, b in zip(z, z[1:]))
        say(f"      steps 100..1000: theta goes down {up} times of {len(z)-1}; phases of the pairs range over {min(p[5] for p in z):.0f}..{max(p[5] for p in z):.0f} and {min(p[6] for p in z):.0f}..{max(p[6] for p in z):.0f} deg")
    say("\nD. other starts, theta0 = 85")
    for nm, k in (("strength 1:(1+2^-20)", dict(amp=1 + mp.mpf(2) ** -20)), ("same phases", dict(ph=((3, 4, 5), (3, 4, 5)))), ("phases 8/17 and 20/29", dict(ph=((8, 15, 17), (20, 21, 29)))), ("no phases", dict(ph=((1, 0, 1), (1, 0, 1)))), ("phi = 80", dict(phi=80))):
        line, path = track("D " + nm, 85, 1000, mk, **k); say(f"  {nm}: " + " | ".join(line))


main()
b = str(HERE / "results" / pathlib.Path(__file__).stem)
pathlib.Path(b + ".txt").write_text("\n".join(TXT) + "\n", encoding="utf-8"); pathlib.Path(b + ".tsv").write_text("\n".join(ROWS) + "\n", encoding="utf-8")
