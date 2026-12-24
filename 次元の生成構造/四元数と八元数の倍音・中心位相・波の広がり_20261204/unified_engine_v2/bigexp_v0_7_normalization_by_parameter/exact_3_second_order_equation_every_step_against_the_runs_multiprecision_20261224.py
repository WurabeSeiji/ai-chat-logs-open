#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つの形の変化の 2 次の式を、多倍長で 1 歩ずつ進め、走行から読んだ値（exact_2）と毎歩比べる。2026-12-24
式:  c_(n+1) = Λ c_n + F_red(3φ_n) q(φ_n; E_red(φ_n) c_n)。
  E_red, F_red, Λ は exact_1 が分数で求めたもの。q は 1 歩の 2 次の項そのもの。合わせた数、位相の平均、捨てる境は無い。
  最初の 1 歩だけは、x_0 の全体（次の 1 歩で 0 になる向きも含む）を q に入れる。2 歩目から後は、その向きは乱れの 2 次の量なので、落としても 1 歩で落ちるのは 3 次以上。
  使う値は、x_0 と位相 φ_n だけ。走行の c_n は式に入れない。
比べる量（どれも、付け替え・位相・大きさの向きを除いた残りを |P| = 4 で割った大きさ）:
  run     = E_red(φ_n) c_n（走行）      second  = 同じ量（2 次の式）      first = 1 次だけの式 c_n = Λ^n c_0 と走行の差
  difference = 走行の c_n と 2 次の式の c_n の差      one_step = 走行の c_n から 1 歩だけ 2 次の式で進めた値と、走行の c_(n+1) の差（2 次で打ち切ったために 1 歩で落ちる分。乱れの 3 乗で小さくなるはず）
止める条件: 2 次の式の大きさが 10（粒の 10 倍）を超えたら、そこで止める（発散として記録する）。
引数: 乱れ B 位相を借りる走行（省略で同じ走行） 読出しの歩数の上限（試し用）
出力: runs/exact_one_pair_20261224/second_order_<乱れ>_phases_<走行>_B<B>[_to<歩>]/steps.tsv と summary.json
"""
import gzip, hashlib, importlib, json, pathlib, sys, time
import numpy as np
X = importlib.import_module("exact_lib_one_pair_fixed_point_20261224"); NP, N, D, H = X.NP, X.N, X.D, X.H; OUT = H / "runs/exact_one_pair_20261224"; LIMIT = 10


def load(nm, B, suf):
    """位相と c（1 歩ずつ）"""
    d = OUT / f"read_{nm}_B{B}{suf}"; s = json.loads((d / "summary.json").read_text()); assert s["B"] == B; phi = [int(l.split("\t")[1], 16) for l in (d / "steps.tsv").read_text().splitlines()[1:]]

    def cs():
        want = 0
        for b in sorted(d.glob("changes_of_form_*.tsv.gz")):
            with gzip.open(b, "rt") as g:
                for l in g:
                    t, a, b_ = l.rstrip("\n").split("\t"); assert int(t) == want; want += 1; yield tuple(np.array([int(v, 16) for v in p.split()], object) for p in (a, b_))
    x0 = np.array([int(v, 16) for v in (d / "x0.txt").read_text().split("\n")[2:] if v], object); return phi, cs(), x0, s


def main(nm, B, other, suf):
    t0 = time.time(); L = X.Lib(B); phi_own, cs, x0, sr = load(nm, B, suf); same = other == nm; phi = phi_own if same else load(other, B, suf)[0]; last = min(len(phi), len(phi_own)) - 1; d = OUT / f"second_order_{nm}_phases_{other}_B{B}{suf}"; d.mkdir(parents=True, exist_ok=True); stop = "reached the last step"
    lam = lambda c: (c[0] * L.lam, c[1] * L.lam); add = lambda a, b, s=1: (a[0] + s * b[0], a[1] + s * b[1]); kick = lambda x, t, t3: L.read_c(L.post(L.quad(x.reshape(NP, N, N), L.pair(t)), t).ravel(), t3); worst = 0
    with open(d / "steps.tsv", "w") as out:
        out.write("tau\trun\tsecond\tdifference\tdifference_first_order_only\tone_step\n"); run = next(cs); c = c1 = run; one = None
        for n in range(last + 1):
            t = L.trig(phi[n]); t3 = L.trig(3 * phi[n]); rest = L.rest_solver(t); xm = L.from_c(c, t)[0]; size = rest(xm); v = [n, None, size, None, None, None]
            if same:
                xr = L.from_c(run, t)[0]; v = [n, rest(xr), size, rest(L.from_c(add(run, c, -1), t)[0]), rest(L.from_c(add(run, c1, -1), t)[0]), rest(L.from_c(add(run, one, -1), t)[0]) if one else None]
            out.write("\t".join("" if a is None else f"{a:.12g}" if i else str(a) for i, a in enumerate(v)) + "\n")
            if size > LIMIT: stop = f"the second-order equation passed {LIMIT} times the size of the pair at step {n}"; break
            if n < last:
                xm = x0 if n == 0 else xm; xr = x0 if n == 0 else xr if same else None; km = kick(xm, t, t3); one = add(lam(run), km if n == 0 else kick(xr, t, t3)) if same else None; c = add(lam(c), km); c1 = lam(c1); run = next(cs) if same else None
            if n % 100 == 0: out.flush(); print(n, f"{time.time() - t0:.0f} s", v, flush=True)
    s = dict(run=nm, phases_of=other, B=B, steps=n, stop=stop, sec=round(time.time() - t0), sha256={q.name: hashlib.sha256(q.read_bytes()).hexdigest() for q in (pathlib.Path(__file__).resolve(), pathlib.Path(X.__file__), pathlib.Path(X.X1.__file__), X.BASIS)}); (d / "summary.json").write_text(json.dumps(s, indent=1) + "\n"); print(json.dumps(s))


if __name__ == "__main__":
    a = sys.argv; main(a[1], int(a[2]), a[3] if len(a) > 3 else a[1], f"_to{a[4]}" if len(a) > 4 else "")
