#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行 run_4 の毎歩の状態から、位相 φ_n と形の変化 c_n（104 個）を多倍長で読む。あわせて、1 次・2 次・3 次の全部の項の和が毎歩の状態を再現することを確かめる。2026-12-24
部品と、付け替えの決め方は exact_lib_one_pair_fixed_point_20261224.py。
読み方: 保存した状態 T_n を毎歩そのまま使う（間の歩を埋めない）。S_n = s_n × o_n (g_n T_n g_n^-1)。g, o, s は毎歩の付け替えの積み重ね。次の歩の大きさは s_(n+1) = s_n^3 / 2 で、これも合わせた数ではない。
確かめ 1（毎歩）: P(3φ_n) + J(φ_n) x_n + q(φ_n; x_n) + k(φ_n; x_n) と、状態 T_(n+1) から作った同じ量の差。0 でなければならない（桁の限りまで）。1 か所でも 2^-(B-40) を超えたら止まる。
確かめ 2（毎歩）: 読んだ状態ファイルの SHA-256 が、走行のときの一覧と同じ。板は 5 枚だけ。
確かめ 3（毎歩）: E_red c の実部を F_red で読むと c に戻る（E_red の係数は複素数。実部を取っても、変わるのは付け替えの向きだけ）。
止める条件: 付け替えを決める繰り返しが 2,000 回で収まらないか、直す量が 1 を超えたら、「粒の座標で読めない」としてその歩で止める。
引数: 乱れ（2p14 など） B（小数のビット数） 歩数の上限
出力: runs/exact_one_pair_20261224/read_<乱れ>_B<B>[_to<歩>]/ の steps.tsv（毎歩の位相・残り・確かめの値）、x0.txt（付け替えを決めた後の最初の乱れ）、changes_of_form_<歩>.tsv.gz（c_n 全部、100 歩ごと。1 行 = 歩、実部 104、虚部 104。16 進の固定小数点。大きいので Git に入れない）、summary.json、coordinates_<歩>.json.gz（100 歩ごとの全部の値。途中で止まったときは、もう一度実行すると最後の控えから続ける）、corrections_at_the_stop.txt（止まったときの、毎回の直す量）
"""
import gzip, hashlib, importlib, json, os, pathlib, sys, time
import numpy as np
ITER = 2000; X = importlib.import_module("exact_lib_one_pair_fixed_point_20261224"); NP, N, D, NPAR, PAR, IU, H = X.NP, X.N, X.D, X.NPAR, X.PAR, X.IU, X.H; RUN = H / "runs/one_pair_four_strengths_every_step_20261224"; OUT = H / "runs/exact_one_pair_20261224"


class Reader:
    def __init__(s, lib, d):
        s.L, s.d = lib, d; s.sha = dict(l.split("\t") for l in (d / "states_sha256.tsv").read_text().splitlines()[1:]); s.first = None

    def __call__(s, n):
        """状態 n。(固定小数点の配列 [板, i, k], 2 のべき e) で、T = 配列 × 2^-B × 2^e。ファイルの値には全体に共通の 2^E（E_DEC）が別に付いている"""
        f = s.d / f"states/state_tau_{n:06d}.tri2"; b = f.read_bytes(); assert hashlib.sha256(b).hexdigest() == s.sha[f.name], f"{f.name}: SHA-256 differs"; L = b.decode().split("\n"); assert L[2] == "N 12" and L[4] == f"TAU {n}" and L[7] == "FORMAT BIGEXP_HEX"; keep = s.L.B // 4 + 24; v = []; E = int(L[5].split()[1])
        for l in L[8:]:
            if not l: continue
            i, j, k, m, e = l.split(); j = int(j); assert j < NP, "a sixth plate has a value"
            if m == "0": continue
            g = -1 if m[0] == "-" else 1; h, x = m.lstrip("-")[2:].split("@"); h = h[:keep]; v.append((j, int(i), int(k), g * int(h, 16), 4 * (int(x) - len(h)) + int(e), 4 * int(x) + int(e)))
        top = max(t[5] for t in v); T = np.zeros((NP, N, N), object)
        for j, i, k, m, e, _ in v:
            sh = e - top + s.L.B; T[j, i, k] = m << sh if sh >= 0 else m >> -sh
        return T, top + E


def fix_frame(L, S, f):
    """付け替えを決める。S と φ から、条件 J x = E_red(3φ) Λ F_red x を満たす S, φ と、使った g, g^-1, o, s"""
    I = lambda n: np.array([[int(i == j) for j in range(n)] for i in range(n)], object) * L.one; G, Gi, O, sc = I(N), I(N), I(NP), L.one; t = L.trig(f); V = L.dense(L.V, L.at(L.V, t, False)[0], NPAR); Jv = L.at(L.J, t, False)[0]; W = np.zeros((D, NPAR), object)
    for r, c, v in zip(L.J["r"], L.J["c"], Jv):
        z = np.flatnonzero(V[c]); W[r, z] = W[r, z] + v * V[c, z]
    W = W >> L.B; fac = L.factor(W, L.gW); tol = 1 << 24; best = None; first = None; hist = []
    for it in range(ITER):
        t = L.trig(f); x = (S - L.pair(t)).ravel(); t3 = L.trig(3 * f); c = L.read_c(x, t); lc = (c[0] * L.lam, c[1] * L.lam); y = L.app(L.J, L.at(L.J, t, False)[0], x, D) - L.from_c(lc, t3)[0]; p = -L.solve(fac, L.dot(W.T, y)); m = int(max(abs(p))); first = m if first is None else first
        hist.append(L.fl(m))
        if m > L.one: return hist
        if m < tol and best is not None and 2 * m > best: return S, f, x, c, G, Gi, O, sc, it, m, first, hist          # 桁の底: 直す量が 2^-(B-24) より小さく、しかも前の半分にならない
        best = m if best is None else min(best, m); Xg = np.zeros((N, N), object); A = np.zeros((NP, NP), object)
        for (a, b), v in zip(PAR, p): Xg[a, b] = v
        for (i, j), v in zip(IU, p[len(PAR):]): A[i, j], A[j, i] = v, -v
        g, gi, o = L.exp(Xg), L.exp(-Xg), L.exp(A); f = f - (int(p[-2]) >> 2); k = L.one + int(p[-1]); S = act(L, S, g, gi, o, k); G, Gi, O, sc = L.dot(g, G), L.dot(Gi, gi), L.dot(o, O), (sc * k) >> L.B
    return hist


def act(L, S, g, gi, o, k):
    Y = np.array([L.dot(L.dot(g, M), gi) for M in S]); return (np.dot(o, Y.reshape(NP, -1)).reshape(NP, N, N) * k) >> (2 * L.B)


def main(nm, B, top):
    t0 = time.time(); assert (RUN / f"none__{nm}/done.json").exists(), "the run is not finished"; L = X.Lib(B); R = Reader(L, RUN / f"none__{nm}"); last = min(top, len(R.sha) - 1); d = OUT / (f"read_{nm}_B{B}" + ("" if last == 6000 else f"_to{last}")); d.mkdir(parents=True, exist_ok=True); lim = 1 << 40; hx = lambda v: format(int(v), "x"); print(f"{nm} B={B} to {last}; preparation {time.time() - t0:.1f} s", flush=True)
    T, e = R(0); S = T << e if e >= 0 else T >> -e; f = L.phi0; G = Gi = np.array([[int(i == j) for j in range(N)] for i in range(N)], object) * L.one; O = np.array([[int(i == j) for j in range(NP)] for i in range(NP)], object) * L.one; sm, se = L.one, 0; stop = "reached the last step"; worst = (0, 0); wim = 0; mxit = 0; slow = []; pre = None; delta = 0
    f %= L.pi2; block = []; begin = 0

    def keep():
        """歩 n に入る前の全部の値と、それまでの c を書く。止まっても、ここから続けられる"""
        if block:
            with gzip.GzipFile(d / f"changes_of_form_{block[0][0]:06d}.tsv.gz", "wb", mtime=0) as g: g.write("".join(b for _, b in block).encode())
            block.clear()
        q = dict(B=B, step=n, phi=hx(f), S=list(map(hx, S.ravel())), G=list(map(hx, G.ravel())), Gi=list(map(hx, Gi.ravel())), O=list(map(hx, O.ravel())), sm=hx(sm), se=hx(se), diff=hx(diff), worst=[hx(worst[0]), worst[1]], wim=hx(wim), mxit=mxit, slow=slow, resumed=resumed); u = d / "writing.tmp"
        with gzip.GzipFile(u, "wb", mtime=0) as g: g.write(json.dumps(q).encode())
        os.replace(u, d / f"coordinates_{n:06d}.json.gz")
    diff = 0; resumed = []; back = sorted(d.glob("coordinates_*.json.gz"))
    if back:
        q = json.loads(gzip.open(back[-1]).read()); arr = lambda k, *sh: np.array([int(v, 16) for v in q[k]], object).reshape(sh); assert q["B"] == B; begin = q["step"]; f = int(q["phi"], 16); S, G, Gi, O = arr("S", NP, N, N), arr("G", N, N), arr("Gi", N, N), arr("O", NP, NP); sm, se, diff, wim = (int(q[k], 16) for k in ("sm", "se", "diff", "wim")); worst = (int(q["worst"][0], 16), q["worst"][1]); mxit = q["mxit"]; slow = q["slow"]; resumed = q["resumed"] + [begin]
        L0 = (d / "steps.tsv").read_text().splitlines(True)[:begin + 1]; assert len(L0) == begin + 1 and L0[-1].startswith(f"{begin - 1}\t"); (d / "steps.tsv").write_text("".join(L0)); print("continue from step", begin, flush=True)
    with open(d / "steps.tsv", "a" if begin else "w") as out:
        if not begin: out.write("tau\tphi_hex_fixed_point\tphase_moved_beyond_3phi\trest_of_the_state\trest_read_by_the_104\tsize_of_first_correction_of_frame\titerations\tlast_correction\tall_terms_against_the_state\tlargest_entry_of_g\tsin_4phi\n")
        for n in range(begin, last + 1):
            if n % 100 == 0 and n != begin: out.flush(); os.fsync(out.fileno()); keep()
            r = fix_frame(L, S, f)
            if len(r) != 12 or isinstance(r, list): stop = f"the frame of the pair cannot be fixed at step {n}"; (d / "corrections_at_the_stop.txt").write_text("\n".join(f"{v:.6g}" for v in r) + "\n"); break
            f3 = f; S, f, x, c, g, gi, o, k, it, m, first, hist = r; G, Gi, O, sm = L.dot(g, G), L.dot(Gi, gi), L.dot(o, O), (sm * k) >> B; t = L.trig(f); rest = L.rest_solver(t); xc = L.from_c(c, t)[0]; wim = max(wim, max(int(abs(a - b).max()) for a, b in zip(L.read_c(xc, t), c))); mxit = max(mxit, it)
            if n == 0: diff = 0; (d / "x0.txt").write_text(f"B {B}\nphi {hx(f)}\n" + "\n".join(map(hx, x)) + "\n")
            row = [n, hx(f % L.pi2), f"{L.fl((f - f3 + L.pi2 // 2) % L.pi2 - L.pi2 // 2) if n else 0:.12g}", f"{rest(x):.12g}", f"{rest(xc):.12g}", f"{L.fl(first):.6g}", it, f"{L.fl(m):.3g}"]; block.append((n, f"{n}\t" + " ".join(map(hx, c[0])) + "\t" + " ".join(map(hx, c[1])) + "\n")); diff = 0
            if n < last:
                P = L.pair(t); X3 = x.reshape(NP, N, N); t3 = L.trig(3 * f); lin = L.app(L.J, L.at(L.J, t, False)[0], x, D).reshape(NP, N, N); full = L.pair(t3) + lin + L.post(L.quad(X3, P) + L.tri((X3, X3, X3)), t)
                q = L.frame(t); G, Gi = L.dot(q, G), L.dot(Gi, q.T); O = O.copy(); O[0] = -O[0]; sm, se = (sm * sm * sm) >> (2 * B + 1), 3 * se; T, e = R(n + 1); Y = np.array([L.dot(L.dot(G, M), Gi) for M in T]); Y = np.dot(O, Y.reshape(NP, -1)).reshape(NP, N, N) >> B; sh = e + se; Y = Y * sm; Y = Y << (sh - B) if sh >= B else Y >> (B - sh); z = sm.bit_length() - B; sm = sm >> z if z >= 0 else sm << -z; se += z; diff = int(np.abs(Y - full).max()); S = Y; f = 3 * f % L.pi2          # 一周分は毎歩引く（引かないと桁が足りなくなる）
                if diff > worst[0]: worst = (diff, n + 1)
                assert diff < lim, f"step {n + 1}: all terms do not give the state: {L.fl(diff):.3g}"
            out.write("\t".join(map(str, row + [f"{L.fl(diff):.3g}", f"{L.fl(np.abs(G).max()):.6g}", f"{L.fl(t[1][4]):.6g}"])) + "\n")
            if it > 100: slow.append(dict(step=n, sin_4phi=L.fl(t[1][4]), corrections=hist))
            if n % 100 == 0: out.flush(); print(n, f"{time.time() - t0:.0f} s, rest {row[3]}, iterations {it}, worst difference {L.fl(worst[0]):.2g}", flush=True)
    if block: w = block[0][0]; g = gzip.GzipFile(d / f"changes_of_form_{w:06d}.tsv.gz", "wb", mtime=0); g.write("".join(b for _, b in block).encode()); g.close()
    s = dict(run=nm, B=B, last_step_asked=last, steps_read=n + 1 if stop.startswith("reached") else n, stop=stop, all_terms_against_the_state_largest_difference=L.fl(worst[0]), at_step=worst[1], F_red_of_E_red_c_against_c_largest_difference=L.fl(wim), most_iterations=mxit, continued_from_steps=resumed, steps_with_more_than_100_iterations=slow, sec=round(time.time() - t0), sha256={q.name: hashlib.sha256(q.read_bytes()).hexdigest() for q in (pathlib.Path(__file__).resolve(), pathlib.Path(X.__file__), pathlib.Path(X.X1.__file__), X.BASIS)}); (d / "summary.json").write_text(json.dumps(s, indent=1) + "\n"); print(json.dumps(s))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 6000)
