#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行の状態から、一番近い「粒 1 つの状態」までの距離を多倍長で求める。2026-12-24
理由: exact_2 の付け替えの条件（J x = E_red(3φ) Λ F_red x）は、次の歩の位相 3φ で粒の付け替えの向きが 2 つ減る所（sin 24φ = 0）で決まらない。2^-10 はそこで止まった。ここで求める距離は、向きが減っても値が決まる。
量: 状態 T_n をその大きさで割って 4 倍したもの（|P| = 4 にそろえる）を Y として、d = min |Y - s o (g P(φ) g^-1)| / 4。動かすのは g（12 × 12、逆行列を持つ）、o（板 5 枚の回転）、s、φ。基底は走行のもののまま。
求め方: 傾きは多倍長（整数 × 2^-B）で計算する。1 回に動かす量を決める行列だけは倍精度で、正の数 mu を足す。これは道筋だけに効き、傾きが 0 になる点には効かない。距離が小さくなる動きだけを採る。
止める条件: 傾きの最大の成分が 2^-(B-GUARD) より小さい。ITER 回で届かなければ、届かなかったと表に書く。求まるのは、前の歩の答えを 1 歩進めた所から下った極小で、全体の最小とは証明していない。
出発点: exact_2 の控え coordinates_<最初の歩>。次の歩からは、前の答えを 1 歩の厳密な式 P(φ) -> P(3φ) で進めた所。
確かめ: 同じ歩の exact_2 の rest（付け替えを 1 次で除いた残り）を並べて書く。状態ファイルの SHA-256 は毎歩確かめる。
引数: 乱れ B 最初の歩（100 の倍数） 最後の歩
出力: runs/exact_one_pair_20261224/distance_<乱れ>_B<B>_<最初>_<最後>/ の steps.tsv, summary.json
"""
import gzip, hashlib, importlib, json, pathlib, sys, time
import numpy as np
E2 = importlib.import_module("exact_2_read_the_phase_and_the_changes_of_form_from_every_state_multiprecision_20261224"); X = E2.X; NP, N, D, NPAR = X.NP, X.N, X.D, X.NPAR; ITER = 3000; GUARD = 100


def main(nm, B, a, z):
    t0 = time.time(); L = X.Lib(B); R = E2.Reader(L, E2.RUN / f"none__{nm}"); src = E2.OUT / f"read_{nm}_B256"; q = json.loads(gzip.open(src / f"coordinates_{a:06d}.json.gz").read()); sh0 = q["B"] - B; assert sh0 >= 0; arr = lambda k, *s: np.array([int(v, 16) >> sh0 for v in q[k]], object).reshape(s)
    old = {int(l.split("\t")[0]): l.split("\t")[3] for l in (src / "steps.tsv").read_text().splitlines()[1:]}; G, Gi, O, f = arr("Gi", N, N), arr("G", N, N), arr("O", NP, NP).T, int(q["phi"], 16) >> sh0; d = E2.OUT / f"distance_{nm}_B{B}_{a}_{z}"; d.mkdir(exist_ok=True)
    fl = lambda M: np.array([L.fl(v) for v in M.ravel()]).reshape(M.shape); tr = lambda M, A, C, W: np.dot(W, np.array([L.dot(L.dot(A, m), C) for m in M]).reshape(NP, -1)).reshape(NP, N, N) >> B; sc = L.one; NNf = fl(L.NN); bad = []; most = 0
    model = lambda G, Gi, O, sc, f: (tr(L.pair(L.trig(f)), G, Gi, O) * sc) >> B; sq = lambda r: int(np.dot(r.ravel(), r.ravel())) >> B
    with open(d / "steps.tsv", "w") as out:
        out.write("tau\tdistance_to_the_nearest_one_pair_state\trest_in_exact_2\titerations\tlargest_component_of_the_slope\tsin_8phi\tsize_s\tlargest_entry_of_g\treached\n")
        for n in range(a, z + 1):
            T, _ = R(n); w = L.fix(4 / L.mp.sqrt(L.mp.ldexp(L.mp.mpf(int(np.dot(T.ravel(), T.ravel()))), -2 * B))); Y = (T * w) >> B
            r = Y - model(G, Gi, O, sc, f); e = sq(r); mu = 1e-3; ok = False; fresh = True
            for it in range(ITER):
                if fresh:
                    t = L.trig(f); V = L.dense(L.V, L.at(L.V, t, False)[0], NPAR); g = L.dot(V.T, ((tr(r, G.T, Gi.T, O.T) * sc) >> B).ravel()); m = int(abs(g).max())
                    if m < 1 << GUARD: ok = True; break
                    Vf = fl(V).reshape(NP, N, N, NPAR); Wf = (np.einsum("jl,ia,labn,bk->jikn", fl(O), fl(G), Vf, fl(Gi), optimize=True) * L.fl(sc)).reshape(D, NPAR); H = Wf.T @ Wf + NNf; scale = m; gf = np.array([float(L.mp.mpf(int(v)) / scale) for v in g])
                p = np.array([int(L.mp.nint(L.mp.mpf(v) * scale)) for v in np.linalg.solve(H + mu * np.eye(NPAR), gf)], object); Xg = np.zeros((N, N), object); A = np.zeros((NP, NP), object)
                for (i, j), v in zip(X.PAR, p): Xg[i, j] = v
                for (i, j), v in zip(X.IU, p[len(X.PAR):]): A[i, j], A[j, i] = v, -v
                n1 = L.dot(G, L.exp(Xg)), L.dot(L.exp(-Xg), Gi), L.dot(O, L.exp(A)), (sc * (L.one + int(p[-1]))) >> B, f + (int(p[-2]) >> 2); r1 = Y - model(*n1); e1 = sq(r1); fresh = e1 <= e + (1 << 12)
                if fresh: (G, Gi, O, sc, f), r, e, mu = n1, r1, e1, max(mu / 4, 1e-15)
                else: mu *= 8
            if not ok: bad.append(n)
            most = max(most, it); t = L.trig(f); dist = L.fl(L.fix(L.mp.sqrt(L.mp.ldexp(L.mp.mpf(e), -B)) / 4)); out.write(f"{n}\t{dist:.12g}\t{old.get(n, '')}\t{it}\t{L.fl(m):.3g}\t{L.fl(t[1][8]):.6g}\t{L.fl(sc):.9g}\t{L.fl(abs(G).max()):.6g}\t{'yes' if ok else 'no'}\n"); out.flush()
            if n % 10 == 0 or not ok: print(n, f"{time.time() - t0:.0f} s", f"{dist:.6g}", old.get(n), it, ok, flush=True)
            qf = L.frame(t); G, Gi, O = L.dot(G, qf.T), L.dot(qf, Gi), O.copy(); O[:, 0] = -O[:, 0]; f = 3 * f % L.pi2
    (d / "summary.json").write_text(json.dumps(dict(run=nm, B=B, first=a, last=z, not_reached=bad, most_iterations=most, sec=round(time.time() - t0), sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (pathlib.Path(__file__).resolve(), pathlib.Path(E2.__file__), pathlib.Path(X.__file__), pathlib.Path(X.X1.__file__), X.BASIS)}), indent=1) + "\n")


if __name__ == "__main__": main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
