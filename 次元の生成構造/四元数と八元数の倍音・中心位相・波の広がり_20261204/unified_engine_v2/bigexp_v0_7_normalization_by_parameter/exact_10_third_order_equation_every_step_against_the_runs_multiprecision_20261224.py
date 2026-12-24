#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つの形の変化の 3 次の式を、多倍長で 1 歩ずつ進め、走行から読んだ値（exact_2）と毎歩比べる。2026-12-24
部品と記号は exact_lib_one_pair_fixed_point_20261224.py。座標 S = P(φ) + x、x = E_red(φ) c + d。c は形の変化 104 個（1 次の量）、d はそれ以外（2 次の量）。
1 歩は J(φ) x + q(φ; x) + k(x) で終わる（4 次以上の項は、1 歩の式そのものには無い）。乱れの 4 乗以上を落とすと（ψ = 3φ_n）:
  y1 = E_red(ψ) Λ c      y2 = J d + q(E_red c)      y3 = 2 B(E_red c, d) + k(E_red c)      （B は q の 2 つの乱れを別々にしたもの。k は x が 3 つの Tri）
  付け替え p（2 次の量）: 次の歩の x が付け替えの向きを含まないように、y2 から 1 次の連立方程式で決める
  c_(n+1) = Λ c + F_red(ψ) y2 + F_red(ψ) [ y3 + (p が y1 を動かす分) ] + δ F_red'(ψ) y1      δ = 位相の直し（p の位相の成分）
  d_(n+1) = y2 + V(ψ) p - E_red(ψ) F_red(ψ) y2
  最初の 1 歩: x_0 は、次の 1 歩で 0 になる向きも 1 次の量なので、全体を q と k に入れる（y2 = q(x_0), y3 = k(x_0)）。
式の種類（引数）:
  full      上の式の全部。付け替えの決め方は regular
  reading   上の式の全部。付け替えの決め方は exact_2 の読出しと同じ（W^T W + NN。sin 24ψ = 0 で 2 方向が決まらず、その近くで p が大きくなる）
  only104   c_(n+1) = Λ c + F_red(ψ) [ q(E_red c) + k(E_red c) ]。d と付け替えの補正を入れない（3 次としては不完全。104 個だけで足りるかを見るためのもの）
  regular の決め方: 決まらない 2 方向を含む組（基底の生成子。exact_7 で行列式が 0 になる組）にだけ、W^T W + NN に単位行列を足す。付け替えの向きを完全には除かず、残りは d に入れて次の歩へ運ぶ（J d の項）。Tri は付け替えと交換するので、どちらの決め方も正しい。違いは 4 次以上にだけ出る。
使う値は x_0 と、走行が通った位相 φ_n だけ。合わせた数、位相の平均、捨てる境は無い。
比べる量（|P| = 4 で割った大きさ。付け替え・位相・大きさの向きは除く）: run, third, difference（向きも含めた差）。one_step（reading のときだけ）= 走行の c_(n-1), c_n から 1 歩だけ進めた値と、走行の c_(n+1) の差。4 乗で小さくならなければ、式が間違っている。
止める条件: 大きさが 10 を超えたら発散として止める。100 歩ごとに全部の値を控え、途中で止まったら続きから始める。
引数: 乱れ B 種類 [位相を借りる走行（同じなら省略か同じ名前）] [x_0 の倍率 1 + 2^-m の m。0 はそのまま] [最後の歩（試し用）]
出力: runs/exact_one_pair_20261224/third_order_<種類>_<乱れ>_phases_<走行>_B<B>[_x0_2m<m>][_to<歩>]/ の steps.tsv, summary.json, state.json.gz（最後の控え）
"""
import gzip, hashlib, importlib, json, os, pathlib, sys, time
import numpy as np
E3 = importlib.import_module("exact_3_second_order_equation_every_step_against_the_runs_multiprecision_20261224"); X = E3.X; NP, N, D, NPAR, OUT = X.NP, X.N, X.D, X.NPAR, E3.OUT; LIMIT = 10; hx = lambda v: format(int(v), "x"); unhex = lambda v: np.array([int(a, 16) for a in v], object)


class Third:
    def __init__(s, L, kind):
        s.L, s.kind = L, kind; s.dF = dict(L.F, a=-L.F["k"] * L.F["b"], b=L.F["k"] * L.F["a"]); at = X.PAR.index((0, 2)); s.sing = next(g for g in L.gW if at in g)

    def frame(s, y2, t):
        """付け替え p（位相 ψ の表 t）"""
        L = s.L; t3 = s.trig3; V = L.dense(L.V, L.at(L.V, t, False)[0], NPAR); Jv = L.at(L.J, t, False)[0]; W = np.zeros((D, NPAR), object)
        for r, c, v in zip(L.J["r"], L.J["c"], Jv):
            z = np.flatnonzero(V[c]); W[r, z] = W[r, z] + v * V[c, z]
        W = W >> L.B; c = L.read_c(y2, t); y = L.app(L.J, Jv, y2, D) - L.from_c((c[0] * L.lam, c[1] * L.lam), t3)[0]; keep = L.NN
        if s.kind == "full":
            L.NN = L.NN.copy()
            for g in s.sing: L.NN[g, g] += L.one
        try: fac = L.factor(W, L.gW)
        finally: L.NN = keep
        return V, -L.solve(fac, L.dot(W.T, y)), c

    def step(s, c, d, phi, x0=None):
        """(c, d) から次の歩の (c, d)。位相 phi は今の歩のもの"""
        L = s.L; t, t3 = L.trig(phi), L.trig(3 * phi); s.trig3 = L.trig(9 * phi); P = L.pair(t); sh = lambda v: v.reshape(NP, N, N); lam = (c[0] * L.lam, c[1] * L.lam); a = sh(x0 if x0 is not None else L.from_c(c, t)[0])
        y2 = L.quad(a, P); y3 = L.tri((a, a, a))
        if x0 is None and s.kind != "only104": b = sh(d); y3 = y3 + L.tri((a, b, P), (b, a, P), (a, P, b), (b, P, a), (P, a, b), (P, b, a))
        y2, y3 = L.post(y2, t).ravel(), L.post(y3, t).ravel()
        if s.kind == "only104": k = L.read_c(y2 + y3, t3); return (lam[0] + k[0], lam[1] + k[1]), None
        if x0 is None: y2 = y2 + L.app(L.J, L.at(L.J, t, False)[0], d, D)
        V, p, c2 = s.frame(y2, t3); y1 = sh(L.from_c(lam, t3)[0]); Xg = np.zeros((N, N), object); A = np.zeros((NP, NP), object)
        for (i, j), v in zip(X.PAR, p): Xg[i, j] = v
        for (i, j), v in zip(X.IU, p[len(X.PAR):]): A[i, j], A[j, i] = v, -v
        mv = np.array([L.dot(Xg, M) - L.dot(M, Xg) for M in y1]) + (np.dot(A, y1.reshape(NP, -1)).reshape(NP, N, N) >> L.B) + ((y1 * int(p[-1])) >> L.B); c3 = L.read_c(y3 + mv.ravel(), t3); y1 = y1.ravel(); u, v = L.at(s.dF, t3); de = -(int(p[-2]) >> 2); c4 = (L.app(s.dF, u, y1, L.M) * de) >> L.B, (L.app(s.dF, v, y1, L.M) * de) >> L.B
        return tuple(lam[i] + c2[i] + c3[i] + c4[i] for i in (0, 1)), y2 + L.dot(V, p) - L.from_c(c2, t3)[0]


def main(nm, B, kind, other, m, top):
    t0 = time.time(); L = X.Lib(B); T = Third(L, kind); own, cs, x0, _ = E3.load(nm, B, ""); same = other == nm; phi = own if same else E3.load(other, B, "")[0]; last = min(len(phi), len(own)) - 1; last = min(last, top) if top else last; d_ = OUT / (f"third_order_{kind}_{nm}_phases_{other}_B{B}" + (f"_x0_2m{m}" if m else "") + (f"_to{top}" if top else "")); d_.mkdir(parents=True, exist_ok=True)
    x0 = x0 + (x0 >> m) if m else x0; begin = 0; back = d_ / "state.json.gz"; stop = "reached the last step"; first = L.read_c(x0, L.trig(phi[0])); c, d = first, None; sha = {q.name: hashlib.sha256(q.read_bytes()).hexdigest() for q in (pathlib.Path(__file__).resolve(), pathlib.Path(E3.__file__), pathlib.Path(X.__file__), pathlib.Path(X.X1.__file__), X.BASIS)}; resumed = []
    if back.exists():
        q = json.loads(gzip.open(back).read()); assert q["sha256"] == sha, "the programs have changed since the calculation was stopped"; begin = q["step"]; c = unhex(q["c"][0]), unhex(q["c"][1]); d = unhex(q["d"]) if q["d"] else None; resumed = q["resumed"] + [begin]; ls = (d_ / "steps.tsv").read_text().splitlines(True)[:begin + 1]; assert len(ls) == begin + 1; (d_ / "steps.tsv").write_text("".join(ls))
    run = one = mem = None                                          # one, mem: 1 歩の確かめ用（走行の c から 1 歩進めた c と d）
    if begin and q["mem"]: one = unhex(q["one"][0]), unhex(q["one"][1]); mem = unhex(q["mem"])
    if same:
        for n in range(begin): next(cs)
    with open(d_ / "steps.tsv", "a" if begin else "w") as out:
        if not begin: out.write("tau\trun\tthird\tdifference\tone_step\n")
        for n in range(begin, last + 1):
            if n % 100 == 0 and n != begin:
                out.flush(); os.fsync(out.fileno()); u = d_ / "writing.tmp"
                with gzip.GzipFile(u, "wb", mtime=0) as g: g.write(json.dumps(dict(step=n, B=B, c=[list(map(hx, v)) for v in c], d=list(map(hx, d)) if d is not None else None, one=[list(map(hx, v)) for v in one] if one else None, mem=list(map(hx, mem)) if mem is not None else None, resumed=resumed, sha256=sha)).encode())
                os.replace(u, back)
            t = L.trig(phi[n]); rest = L.rest_solver(t); size = rest(L.from_c(c, t)[0]); v = [n, None, size, None, None]
            if same: run = next(cs); v[1] = rest(L.from_c(run, t)[0]); v[3] = rest(L.from_c((run[0] - c[0], run[1] - c[1]), t)[0]); v[4] = rest(L.from_c((run[0] - one[0], run[1] - one[1]), t)[0]) if one else None
            out.write("\t".join("" if a is None else f"{a:.12g}" if i else str(a) for i, a in enumerate(v)) + "\n")
            if n % 100 == 0: print(n, f"{time.time() - t0:.0f} s", v, flush=True)
            if size > LIMIT: stop = f"the third-order equation passed {LIMIT} times the size of the pair at step {n}"; break
            if n < last:
                s0 = x0 if n == 0 else None; c, d = T.step(c, d, phi[n], s0)
                if kind == "reading" and same and not m: one, mem = T.step(run, mem, phi[n], s0)
    s = dict(run=nm, kind=kind, phases_of=other, B=B, x0_factor=f"1 + 2^-{m}" if m else "1", steps=n, stop=stop, continued_from_steps=resumed, size_of_the_group_with_the_two_directions=len(T.sing), sec=round(time.time() - t0), sha256=sha); (d_ / "summary.json").write_text(json.dumps(s, indent=1) + "\n"); print(json.dumps(s))


if __name__ == "__main__":
    a = sys.argv; main(a[1], int(a[2]), a[3], a[4] if len(a) > 4 else a[1], int(a[5]) if len(a) > 5 else 0, int(a[6]) if len(a) > 6 else 0)
