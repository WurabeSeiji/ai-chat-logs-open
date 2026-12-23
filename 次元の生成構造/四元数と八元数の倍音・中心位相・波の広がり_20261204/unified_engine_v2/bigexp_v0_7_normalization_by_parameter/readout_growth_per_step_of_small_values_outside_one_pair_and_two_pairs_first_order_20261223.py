#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：粒の外の席に置いた小さい値が、1 歩で何倍になるか。粒 1 つと粒 2 つ。Tri の 1 次の項だけ。新しい走行はしない。2026-12-23
使う状態: 正式なエンジンが保存した、乱れなしの 0..100 歩（粒 1 つ runs/one_pair_6_runs_20261222/none__none、粒 2 つ runs/one_pair_3_controls_…/none__two_pairs_no_disturbance）。
1 歩の写像: δ' = Tri(δ,T,T) + Tri(T,δ,T) + Tri(T,T,δ)。T は毎歩、二乗和を 1 にして読み、|Tri(T)| で割る。よって倍率は「粒の大きさに対する比が何倍になるか」（1 = 比が変わらない）。
席: 乱れありの走行で乱れを入れた席と同じ（粒の板＋空の板 1 枚、粒の塊の外）。粒 1 つ 656、粒 2 つ 1,168。
読むもの:
  mix     : 外から中、中から外へ 1 次で移る量の最大（0 なら外だけで閉じている）
  1 step  : 1 歩の写像の特異値（最大、1 を超える数、0 でない数）。1 歩だけの伸びで、続くとは限らない
  growth  : 100 歩続けたときの、1 歩あたりの平均の倍率（QR 法。最初の 20 歩は向きをそろえるために捨てる）。向きの数だけ出る
  groups  : 互いに混ざらない席の組ごとの growth（組は、写像の 0 でない成分のつながりで分ける。1e-12 を 0 とみなす）
確認: 写像を定義どおりの和の差分（Tri(T+δ) と Tri(T−δ) の差の、3 次の項を引いたもの）と比べる。乱れありの走行の最初の乱れに写像を続けて掛け、外の割合を実際の走行と比べる。
出力: runs/readout_growth_outside_20261223/summary.txt、growth.tsv、predicted_and_run.tsv
"""
import importlib, pathlib
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
RO = importlib.import_module("readout_five_ways_what_is_left_and_is_it_at_rest_20261222"); H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs" / "readout_growth_outside_20261223"
A, B, C = H / "runs/one_pair_6_runs_20261222", H / "runs/one_pair_none_6000_steps_20261222", H / "runs/one_pair_3_controls_6000_steps_20261223"
CASES = [("one pair", 1, A / "none__none", A / "none__2p14"), ("two pairs", 2, C / "none__two_pairs_no_disturbance", C / "none__two_pairs")]; STEPS, SKIP, N, TXT = 100, 20, 12, []


def say(s):
    TXT.append(s); print(s, flush=True)


def tri(a, b, c):
    return np.einsum("ipq,qjr,rpk->ijk", a, b, c, optimize=True)


def state(d, t):
    n, I, s, L, _, _ = RO.load(d / "states" / f"state_tau_{t:06d}.tri2"); T = RO.arr(n, I, s, L); return T / np.linalg.norm(T)


def jac(T):
    """J[(i,j,k),(a,b,c)]。3 つの項をそのまま足す"""
    e = np.eye(N); J = np.einsum("ia,cjr,rbk->ijkabc", e, T, T, optimize=True) + np.einsum("jb,ipa,cpk->ijkabc", e, T, T, optimize=True) + np.einsum("kc,ibq,qja->ijkabc", e, T, T, optimize=True); return J.reshape(N ** 3, N ** 3) / np.linalg.norm(tri(T, T, T))


def rates(Js):
    """1 歩あたりの平均の倍率（大きい順）"""
    n = Js[0].shape[0]; Q = np.linalg.qr(np.cos(np.sqrt(2) * np.arange(n * n)).reshape(n, n) + np.eye(n))[0]; S = np.zeros(n)
    for t, J in enumerate(Js):
        Q, R = np.linalg.qr(J @ Q)
        if t >= SKIP:
            S += np.log(np.maximum(np.abs(np.diag(R)), 1e-300))
    return np.sort(np.exp(S / (len(Js) - SKIP)))[::-1]


def count(r):
    """倍率を小数 3 桁でまとめて数える（1e-3 未満は 0）"""
    v, c = np.unique(np.round(np.where(r < 1e-3, 0, r), 3), return_counts=True); return ", ".join(f"{a:.3f} x{b}" for a, b in zip(v[::-1], c[::-1]))


def main():
    OUT.mkdir(parents=True, exist_ok=True); tsv, prd = ["case\tgroup\tseats\trank\tgrowth_per_step"], ["case\ttau\toutside_first_order\toutside_in_the_run"]
    for name, m, d, dd in CASES:
        g = np.indices((N,) * 3); j, a, c = g[1], g[0] // 4, g[2] // 4; used = j < 4 * m + 1; ins = (j < 4 * m) & np.where(j % 4 < 2, (a == 0) & (c == 1), (a == 1) & (c == 0)); swp = (j < 4 * m) & np.where(j % 4 < 2, (a == 1) & (c == 0), (a == 0) & (c == 1))
        core = lambda t: (ins if t % 2 == 0 else swp).ravel(); out = lambda t: np.flatnonzero(used.ravel() & ~core(t)); Ts = [state(d, t) for t in range(STEPS + 1)]
        say(f"\n{name}: seats outside {len(out(0))}, in the pair {core(0).sum()}; value outside the pair in the states used (largest) {max(np.abs(T.ravel()[~core(t)]).max() for t, T in enumerate(Ts)):.1e}")
        e = np.cos(np.sqrt(3) * np.arange(N ** 3)).reshape((N,) * 3); T = Ts[7]; J = jac(T); x = ((tri(T + e, T + e, T + e) - tri(T - e, T - e, T - e)) / 2 - tri(e, e, e)).ravel() / np.linalg.norm(tri(T, T, T)); err = np.abs(J @ e.ravel() - x).max() / np.abs(x).max(); say(f"  check, map against the difference of two sums by the definition: {err:.1e}"); assert err < 1e-12
        chain = max(min(np.linalg.norm(tri(Ts[t], Ts[t], Ts[t]) / np.linalg.norm(tri(Ts[t], Ts[t], Ts[t])) - s * Ts[t + 1]) for s in (1, -1)) for t in range(STEPS)); say(f"  check, Tri of each saved state against the next saved state (largest): {chain:.1e}"); assert chain < 1e-12
        Js, mix = [], [0, 0]
        for t in range(STEPS):
            J = jac(Ts[t]); o, o2 = out(t), out(t + 1); i, i2 = np.flatnonzero(core(t)), np.flatnonzero(core(t + 1)); Js.append(J[np.ix_(o2, o)]); mix = [max(mix[0], np.abs(J[np.ix_(i2, o)]).max()), max(mix[1], np.abs(J[np.ix_(o2, i)]).max())]
        say(f"  mix: outside to pair {mix[0]:.1e}, pair to outside {mix[1]:.1e}")
        sv = [np.linalg.svd(J, compute_uv=False) for J in Js]; say(f"  1 step: largest factor {min(s[0] for s in sv):.4f}..{max(s[0] for s in sv):.4f}; directions above 1.000001: {min((s > 1.000001).sum() for s in sv)}..{max((s > 1.000001).sum() for s in sv)}; not zero (above 1e-12): {min((s > 1e-12).sum() for s in sv)}..{max((s > 1e-12).sum() for s in sv)}")
        r = rates(Js); say(f"  growth per step over steps {SKIP}..{STEPS}: {count(r)}")
        # 組：偶数歩の席と奇数歩の席を別の点とし、写像の 0 でない成分でつなぐ
        n = len(out(0)); P = [sum((np.abs(J) > 1e-12) for J in Js[p::2]) > 0 for p in (0, 1)]; G = np.zeros((2 * n, 2 * n), bool); G[n:, :n] = P[0]; G[:n, n:] |= P[1]; k, lab = connected_components(csr_matrix(G), directed=False); o0, o1 = out(0), out(1); groups = {}
        for q in range(k):
            s0, s1 = np.flatnonzero(lab[:n] == q), np.flatnonzero(lab[n:] == q)
            if len(s0) == 0 or len(s1) == 0:
                key = ("no partner",); groups.setdefault(key, [0, np.zeros(0)]); groups[key][0] += len(s0); continue
            assert len(s0) == len(s1), (len(s0), len(s1)); rr = rates([J[np.ix_(s1, s0)] if t % 2 == 0 else J[np.ix_(s0, s1)] for t, J in enumerate(Js)]); f = lambda o, s: " ".join(sorted({f"{'plate of a pair' if v // 12 % 12 < 4 * m else 'empty plate'}:{v // 144 // 4}>{v % 12 // 4}" for v in o[s]}))
            key = (f(o0, s0), count(rr)); groups.setdefault(key, [0, rr, 0]); groups[key][0] += len(s0); groups[key][2] += 1; tsv += [f"{name}\t{f(o0, s0)}\t{len(s0)}\t-\t{v:.9g}" for v in rr if v > 1e-3]
        for key, v in sorted(groups.items(), key=lambda z: -(z[1][1].max() if len(z[1][1]) else 0)):
            say(f"    group {key[0]}: seats {v[0]}" + (f" in {v[2]} group(s); growth in one group: {key[1]}" if len(key) > 1 else ""))
        # 式との比較：帰りの塊どうしの角 Δ（粒 2 つの始めの位相から cos Δ = 3/5·5/13 + 4/5·12/13 = 63/65。粒 1 つは Δ = 0）なら、育つ倍率は 1/cos Δ
        w = 1.0 if m == 1 else 65 / 63; z = [float(l.split("\t")[-1]) for l in tsv[1:] if l.startswith(name + "\t")]; say(f"  against 1/cos(difference of the phases of the pairs) = {w:.9f}: largest growth {max(z):.9f}, number of directions within 1e-6 of it {sum(abs(v - w) < 1e-6 for v in z)}; all others between {min(z):.9f} and {max([v for v in z if m == 1 or abs(v - w) >= 1e-6]):.9f}")
        # 乱れありの走行の最初の乱れに写像を続けて掛ける
        X = state(dd, 0); v = X.ravel()[out(0)] / np.linalg.norm(X.ravel()[core(0)]); worst = {}
        for t in range(STEPS + 1):
            Y = state(dd, t); p = float(v @ v / (1 + v @ v)); w = float((Y.ravel()[out(t)] ** 2).sum()); prd.append(f"{name}\t{t}\t{p:.9g}\t{w:.9g}")
            if t in (0, 1, 2, 5, 10, 20, 50, 80, 100):
                say(f"  step {t:3d}: outside share, first order {p:.4e}, run with 2^-14 {w:.4e}, ratio {w / p:.4f}")
            if t < STEPS:
                v = Js[t] @ v
    for f, z in (("summary.txt", TXT), ("growth.tsv", tsv), ("predicted_and_run.tsv", prd)):
        (OUT / f).write_text("\n".join(z) + "\n")


if __name__ == "__main__":
    main()
