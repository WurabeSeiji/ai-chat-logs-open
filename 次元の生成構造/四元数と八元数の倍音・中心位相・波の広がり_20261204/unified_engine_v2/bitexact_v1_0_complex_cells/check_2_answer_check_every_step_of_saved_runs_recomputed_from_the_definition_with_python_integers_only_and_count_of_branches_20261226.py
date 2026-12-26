#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 2（bitexact_v1_0）：答え合わせ。走行系が保存した全部の歩を、定義から Python の整数だけで計算し直して、全マス・全桁で比べる。2026-12-26
走行は行わない。保存済みの走行フォルダ（既定: runs/check_1_n8_same_30_runs_as_v0_8_20261226/ の 30 本）を読むだけ。

何と何を比べるか:
  走行系が保存した τ 歩目の状態ファイルを読み、tri_bitexact_complex_engine.cpp の冒頭の注釈（1〜4 節）に書いた定義だけに従って τ+1 歩目を計算し、
  走行系が保存した τ+1 歩目のファイルと比べる（見出しの E と 0 でないマスの数、全マスの実部・虚部の仮数と指数。整数として等しいか）。τ = 0 〜 999 の全部。
  1 歩ごとに走行系のファイルから出発するので、どの歩で合わなくなったかがそのまま分かる（合わない歩の先へ誤りを持ち越さない）。

この計算の作り（走行系と同じ書き方をしない所）:
  使うのは Python の整数（上限のない整数）だけ。GMP、mpmath、倍精度、分数は使わない。乱数は使わない。
  数は (m, e)、値 = m × 2^e。m = 0 か、|m| がちょうど P ビット。P は状態ファイルの MANTISSA_BITS。
  切り捨て tr(m, e): |m| が P ビットより長ければ下の桁を捨てる（|m| >> s。符号は別に持つので 0 の方向）、短ければ左に寄せる。
  足し算: 二つの項を小さい方の指数にそろえ（左シフトだけ。何も捨てない）、整数として足してから tr。
     走行系にある場合分け（小さい側が P + 3 ビット以上下なら、小さい側を最下位の ±1 で置き換える）は使わない。その場合に当たる足し算の回数を数える
     （走行系の注釈の証明が正しければ、当たっても結果は同じはず。当たった回数が 0 なら、その場合分けはこの走行では試されていない）。
  割り算 x ÷ d: (|x.m| << (2P + 5)) // d.m を作ってから tr（走行系は P + 1 ビットだけ寄せる。寄せる量が違っても、厳密な商の切り捨ては同じになる）。
  平方根: s を 2P + 4 か 2P + 5 のうち (e − s) が偶数になる方にとり、isqrt(m << s) を作ってから tr（走行系は P か P + 1）。
  Tri の和の順番は定義どおり: 第 1 段 W_iqrk = Σ_p A_ipq C_rpk（p の昇順）、第 2 段 out_ijk に W_iqrk B_qjr を q の昇順・その中を r の昇順で足す。
  正規化 none・whole・block8・cell・triangle も定義どおり（塊の中の和は (i, j, k) の昇順）。
数えるもの（走行ごとに合計。どの分岐が試されたかを見るため）:
  足し算の回数、そのうち走行系の「置き換える場合」に当たる回数、結果が厳密に 0 になった回数（打ち消し）、
  割り算の回数と、走行系の商が P + 1 ビット／P + 2 ビットになる回数、平方根の回数と、走行系が s = P をとる回数／s = P + 1 をとる回数、
  和が厳密に 0 の塊の数、0 のマスの数（各歩の出発状態）。
追加の照合 W: N = 8 では block8 の塊は 1 個で whole と同じ計算になる。同じ初期値・同じ出発状態の whole と block8 の走行で、状態ファイルの SHA-256 が全部の歩で同じかを比べる。
この照合の限界: この計算も走行系と同じ人が、同じ注釈から書いた。注釈の定義そのものの読み違いは、両方に同じように入る。
【変更の記録 2026-12-26】最初の起動は、triangle の最初の走行で止まった（ログ: logs/all_first_attempt_…txt）。このプログラムの step() に、triangle のとき計算結果を返す行が抜けていた
  （走行系の不一致ではなく、このプログラムの書き落とし）。その 1 行を足した。それまでに済んだ 9 本（種ありの block8・cell・none の各 3 本）の結果は、関係する行が変わらないのでそのまま使う。
出力: runs/check_2_answer_check_20261226/（per_run/<走行>.tsv = 歩ごとの結果と回数、result.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する）: nohup python3 <このファイル> all [procs=8] > runs/check_2_answer_check_20261226/logs/all.txt 2>&1 &
"""
import hashlib, json, os, pathlib, signal, sys, time
from math import isqrt
from multiprocessing import Pool

HERE = pathlib.Path(__file__).resolve().parent; RUNS = HERE / "runs" / "check_1_n8_same_30_runs_as_v0_8_20261226"; OUT = HERE / "runs" / "check_2_answer_check_20261226"
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE)
sys.set_int_max_str_digits(0)
P = 0; Z = (0, 0); ZC = (Z, Z)
KEYS = ("additions", "additions_engine_would_replace_the_small_term", "additions_result_exactly_zero", "divisions", "divisions_engine_quotient_P_plus_1_bits", "divisions_engine_quotient_P_plus_2_bits",
        "roots", "roots_engine_shift_P", "roots_engine_shift_P_plus_1", "groups_with_sum_exactly_zero", "cells_zero_at_start_of_step")
CNT = dict.fromkeys(KEYS, 0)


def tr(m, e):
    """厳密な値 m × 2^e → 先頭 P ビットを残して 0 の方向へ切り捨てた (m, e)"""
    if m == 0:
        return Z
    a = -m if m < 0 else m; b = a.bit_length()
    if b > P:
        a >>= b - P; e += b - P
    elif b < P:
        a <<= P - b; e -= P - b
    return (-a if m < 0 else a, e)


def sum2(x1, e1, x2, e2):
    """tr(x1 × 2^e1 + x2 × 2^e2)。x1, x2 は任意の整数。何も捨てずにそろえて足す"""
    if x1 == 0:
        return tr(x2, e2)
    if x2 == 0:
        return tr(x1, e1)
    CNT["additions"] += 1; t1 = e1 + x1.bit_length(); t2 = e2 + x2.bit_length()
    if (e1 - t2 if t1 >= t2 else e2 - t1) >= P + 3:
        CNT["additions_engine_would_replace_the_small_term"] += 1
    r = tr((x1 << (e1 - e2)) + x2, e2) if e1 >= e2 else tr(x1 + (x2 << (e2 - e1)), e1)
    if r[0] == 0:
        CNT["additions_result_exactly_zero"] += 1
    return r


add = lambda x, y: y if x[0] == 0 else (x if y[0] == 0 else sum2(x[0], x[1], y[0], y[1]))
cadd = lambda a, b: (add(a[0], b[0]), add(a[1], b[1]))


def cmul(a, b):
    """(ar + i ai)(br + i bi)、共役なし。実部 tr(ar br − ai bi)、虚部 tr(ar bi + ai br)"""
    (arm, are), (aim, aie) = a; (brm, bre), (bim, bie) = b
    return (sum2(arm * brm, are + bre, -(aim * bim), aie + bie), sum2(arm * bim, are + bie, aim * brm, aie + bre))


abs2 = lambda z: sum2(z[0][0] * z[0][0], 2 * z[0][1], z[1][0] * z[1][0], 2 * z[1][1])


def div(x, d):
    """tr(x ÷ d)、d > 0"""
    if x[0] == 0:
        return Z
    assert d[0] > 0; a = -x[0] if x[0] < 0 else x[0]; CNT["divisions"] += 1
    CNT["divisions_engine_quotient_P_plus_1_bits" if ((a << (P + 1)) // d[0]).bit_length() == P + 1 else "divisions_engine_quotient_P_plus_2_bits"] += 1
    K = 2 * P + 5; q = (a << K) // d[0]; return tr(-q if x[0] < 0 else q, x[1] - d[1] - K)


def root(a):
    """tr(√a)、a > 0"""
    assert a[0] > 0; CNT["roots"] += 1; CNT["roots_engine_shift_P" if (a[1] % 2) == (P % 2) else "roots_engine_shift_P_plus_1"] += 1
    s = 2 * P + 4 if (a[1] - (2 * P + 4)) % 2 == 0 else 2 * P + 5; return tr(isqrt(a[0] << s), (a[1] - s) // 2)


def tri3(A, B, C, N):
    """Tri3(A, B, C)_ijk = Σ_pqr A_ipq B_qjr C_rpk、定義の順番で"""
    out = [ZC] * (N * N * N)
    for i in range(N):
        for q in range(N):
            W = [ZC] * (N * N)
            for p in range(N):
                a = A[(i * N + p) * N + q]
                if a == ZC:
                    continue
                for r in range(N):
                    for k in range(N):
                        c = C[(r * N + p) * N + k]
                        if c != ZC:
                            W[r * N + k] = cadd(W[r * N + k], cmul(a, c))
            for r in range(N):
                for k in range(N):
                    w = W[r * N + k]
                    if w == ZC:
                        continue
                    for j in range(N):
                        b = B[(q * N + j) * N + r]
                        if b != ZC:
                            out[(i * N + j) * N + k] = cadd(out[(i * N + j) * N + k], cmul(w, b))
    return out


def divide_by_group(X, N, group, G):
    """各マスを、その塊の |z|² の和の平方根で割る。塊の和は (i, j, k) の昇順"""
    S = [Z] * G
    for i in range(N):
        for j in range(N):
            for k in range(N):
                z = X[(i * N + j) * N + k]
                if z != ZC:
                    g = group(i, j, k); S[g] = add(S[g], abs2(z))
    R = []
    for s in S:
        if s[0] == 0:
            CNT["groups_with_sum_exactly_zero"] += 1; R.append(Z)
        else:
            R.append(root(s))
    out = list(X)
    for i in range(N):
        for j in range(N):
            for k in range(N):
                x = (i * N + j) * N + k
                if X[x] != ZC:
                    d = R[group(i, j, k)]; out[x] = (div(X[x][0], d), div(X[x][1], d))
    return out


def step(M, E, N, mode):
    """1 歩。(次の状態, 次の E) を返す"""
    if mode == "triangle":
        SA = divide_by_group(M, N, lambda i, j, k: j * N + k, N * N); SB = divide_by_group(M, N, lambda i, j, k: i * N + k, N * N); SC = divide_by_group(M, N, lambda i, j, k: i * N + j, N * N); U = tri3(SA, SB, SC, N)
    else:
        U = tri3(M, M, M, N)
    assert any(z != ZC for z in U), "all cells zero"
    if mode == "none":
        k = max(p[1] for z in U for p in z if p[0] != 0) + P; return [tuple((p[0], p[1] - k) if p[0] != 0 else Z for p in z) for z in U], 3 * E + k
    assert E == 0
    if mode == "triangle":
        return U, 0
    if mode == "whole":
        return divide_by_group(U, N, lambda i, j, k: 0, 1), 0
    if mode == "block8":
        assert N % 8 == 0; B = N // 8; return divide_by_group(U, N, lambda i, j, k: ((i // 8) * B + j // 8) * B + k // 8, B ** 3), 0
    if mode == "cell":
        D = [(abs2(z), Z) if z != ZC else ZC for z in M]; Q = tri3(D, D, D, N); out = []
        for u, q in zip(U, Q):
            if u == ZC:
                out.append(ZC); continue
            assert q[0][0] > 0 and q[1] == Z; d = root(q[0]); out.append((div(u[0], d), div(u[1], d)))
        return out, 0
    raise ValueError(mode)


def load(p):
    """状態ファイル → (見出し, マスのリスト（整数の (m, e) の組）)"""
    H, L = {}, []
    for l in pathlib.Path(p).read_text().splitlines():
        if l.startswith("#"):
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); H[k] = v
        else:
            L.append(l.split())
    N = int(H["N"]); M = [ZC] * (N * N * N)
    for i, j, k, rm, re, im, ie in L:
        M[(int(i) * N + int(j)) * N + int(k)] = ((int(rm, 16), int(re)), (int(im, 16), int(ie)))
    assert len(L) == int(H["CELLS"]); return H, M


def check_step(a):
    """τ 歩目から τ+1 歩目を計算して、走行系の τ+1 歩目と比べる"""
    global P
    d, mode, t = a; d = pathlib.Path(d); f = lambda s: d / "states" / f"state_tau_{s:06d}.tri3"; H0, M0 = load(f(t)); H1, M1 = load(f(t + 1)); P = int(H0["MANTISSA_BITS"]); N = int(H0["N"])
    for k in KEYS:
        CNT[k] = 0
    CNT["cells_zero_at_start_of_step"] = sum(z == ZC for z in M0); assert all(p[0] == 0 or abs(p[0]).bit_length() == P for z in M0 + M1 for p in z)
    M, E = step(M0, int(H0["E"]), N, mode)
    if H1["MANTISSA_BITS"] != H0["MANTISSA_BITS"] or H1["N"] != H0["N"] or int(H1["TAU"]) != t + 1:
        res = "DIFFERENT header"
    elif E != int(H1["E"]):
        res = "DIFFERENT E"
    else:
        bad = [x for x in range(N ** 3) if M[x] != M1[x]]; res = "same" if not bad else f"DIFFERENT {len(bad)} cells, first {bad[0] // (N * N)} {bad[0] // N % N} {bad[0] % N}"
    return t, res, dict(CNT)


if __name__ == "__main__":
    assert sys.argv[1] == "all"; procs = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 8)
    try:
        os.setsid()
    except OSError:
        pass
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "per_run").mkdir(exist_ok=True); (OUT / "logs" / "pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), "procs", procs, flush=True)
    dirs = sorted(d for d in RUNS.glob("BS__*") if (d / "done.json").exists()); rows = []
    with Pool(procs) as pool:
        for d in dirs:
            q = json.loads((d / "done.json").read_text()); mode, steps = q["normalize"], q["steps"]; out = OUT / "per_run" / f"{d.name}.tsv"; t0 = time.time()
            if not out.exists():
                R = pool.map(check_step, [(str(d), mode, t) for t in range(steps)], chunksize=4)
                tmp = out.with_suffix(".tmp"); tmp.write_text("from_tau\tto_tau\tresult\t" + "\t".join(KEYS) + "\n" + "".join(f"{t}\t{t + 1}\t{res}\t" + "\t".join(str(c[k]) for k in KEYS) + "\n" for t, res, c in R)); tmp.rename(out)
            L = [l.split("\t") for l in out.read_text().splitlines()[1:]]; bad = [l for l in L if l[2] != "same"]
            r = dict(run=d.name, normalize=mode, mantissa_bits=q["mantissa_bits"], steps_checked=len(L), steps_same=len(L) - len(bad), first_step_not_same=("none" if not bad else f"{bad[0][0]} -> {bad[0][1]}: {bad[0][2]}")); r.update({k: sum(int(l[3 + n]) for l in L) for n, k in enumerate(KEYS)}); rows.append(r)
            print(r["run"], f"{r['steps_same']}/{r['steps_checked']} same", r["first_step_not_same"], f"{time.time() - t0:.0f} s", time.strftime("%H:%M:%S"), flush=True)
    # W: whole と block8（N = 8 では同じ計算）
    Wl = []
    for d in dirs:
        if "__whole__" in d.name:
            b = d.parent / d.name.replace("__whole__", "__block8__"); A = (d / "states_sha256.tsv").read_text(); B = (b / "states_sha256.tsv").read_text(); n = len(A.splitlines()) - 1
            Wl.append(f"{d.name} vs {b.name}: " + (f"same ({n} state files)" if A == B else "DIFFERENT first at " + next(x.split("\t")[0] for x, y in zip(A.splitlines(), B.splitlines()) if x != y)))
    Hd = list(rows[0]); (OUT / "result.tsv").write_text("\t".join(Hd) + "\n" + "\n".join("\t".join(str(r[h]) for h in Hd) for r in rows) + "\n")
    tot = {k: sum(r[k] for r in rows) for k in KEYS}; nb = [r for r in rows if r["steps_same"] != r["steps_checked"]]
    (OUT / "summary.txt").write_text(f"runs checked: {len(rows)}, steps checked: {sum(r['steps_checked'] for r in rows)}, steps where the engine and the recomputation from the definition are the same: {sum(r['steps_same'] for r in rows)}\n"
        + ("every step of every run: same\n" if not nb else "NOT the same:\n" + "".join(f"  {r['run']}: {r['first_step_not_same']}\n" for r in nb))
        + "branches met (total over all runs):\n" + "".join(f"  {k}: {v}\n" for k, v in tot.items())
        + "branches never met: " + (", ".join(k for k, v in tot.items() if v == 0) or "none of the counted ones") + "\n"
        + "W (whole vs block8 at N = 8):\n" + "".join(f"  {w}\n" for w in Wl))
    fs = [pathlib.Path(__file__).resolve(), HERE / "tri_bitexact_complex_engine.cpp", OUT / "result.tsv", OUT / "summary.txt"] + sorted((OUT / "per_run").glob("*.tsv"))
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
