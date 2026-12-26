#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 2（bitexact_v1_1）：答え合わせ。走行系が保存した全部の歩を、Python の整数だけで計算し直して、状態ファイルの文字まで比べる。2026-12-26
走行は行わない。保存済みの走行フォルダ（既定: runs/check_1_n8_same_30_runs_20261226/ の 30 本）を読むだけ。照合 3 からも部品として読み込まれる。
【このプログラムは書いただけで、2026-12-26 の時点では一度も実行していない。】

何と何を比べるか:
  走行系が保存した τ 歩目の状態ファイルを読み、下の計算で τ+1 歩目を作り、状態ファイルの文面（見出しから最後の行まで）を自分で組み立てて、
  走行系が保存した τ+1 歩目のファイルと 1 バイトずつ比べる。合わなければ、E・0 でないマスの数・最初に違うマスを書く。
  1 歩ごとに走行系のファイルから出発するので、どの歩で合わなくなったかがそのまま分かる（合わない歩の先へ誤りを持ち越さない）。

計算は tri_bitexact_complex_normalization_by_parameter_engine.cpp（bitexact_v1_1）の演算を 1 つずつ写したもの。写した関数と、その順番:
  数             (m, e)。0 は (0, 0)。0 でなければ |m| はちょうど P ビットで、値 = m × 2^(e − P)（走行系の BigExpFloat と同じ意味の e）。
  nrm(m, e)      厳密な値 m × 2^e（m は任意の整数）→ 上の形。P ビットより長ければ下の桁を捨てる（符号は別に扱うので 0 の方向）。走行系の normalize。
  mul(x, y)      nrm(x.m × y.m, x.e + y.e − 2P)。走行系の bef_mul。
  add(x, y)      x に y を足す（走行系の bef_add_inplace(dst = x, src = y)）。y が 0 なら x、x が 0 なら y。
                 どちらも 0 でなければ、指数の小さい方にそろえて（左シフトだけ。何も捨てない）整数として足してから nrm。
                 走行系にある「指数が P + 3 以上離れていたら小さい側を ±1 で置き換える」分岐は使わない。その場合に当たる回数を数える。
  cmul(a, b)     複素数の積、共役なし。走行系の bec_mul のとおり: どちらかが 0（実部も虚部も 0）なら 0。
                 実部 = add(mul(a.re, b.re), −mul(a.im, b.im))、虚部 = add(mul(a.re, b.im), mul(a.im, b.re))。切り捨ては 1 つの部につき 3 回。
  cadd(a, b)     (add(a.re, b.re), add(a.im, b.im))。走行系の bec_add_inplace。
  tri3(A, B, C)  Σ_pqr A_ipq B_qjr C_rpk。走行系の compute_tri_sparse（A = B = C）と compute_tri_sparse_3 のとおりの順番:
                 i ごと、q の昇順に（A_i･q に 0 でないマスがある q だけ）:
                   第 1 段: p の昇順、その中を (r, k) の昇順に、積 A_ipq × C_rpk を W[r, k] に足す（最初の項はそのまま置き、2 項目からは cadd。1 項足すごとに切り捨て）。
                            B_q･r に 0 でないマスが 1 つも無い r は飛ばす（走行系の has_qr）。
                   第 2 段: (r, k) の昇順に（W[r, k] が 0 なら飛ばす）、j の昇順に、積 W[r, k] × B_qjr を出力の (j, k) に cadd で足す。
                 したがって出力の 1 マスに入る項の順番は、q の昇順、その中を r の昇順。値が 0 になったマスは持たない。
  groups(X, g)   走行系の divide_by_group_size。マスを (i, j, k) の昇順にたどり、塊 g ごとに、実部が 0 でなければ S = add(S, mul(re, re))、
                 続けて虚部が 0 でなければ S = add(S, mul(im, im))（a² + b² を先に作ってから足すのではない）。S が 0 でない塊は R = root(S)。
                 各マスの 0 でない部を div(部, R)。
  root(x)        nrm(isqrt(x.m << s), (x.e − P − s) / 2)。走行系は s = P（e が偶数）か P + 1（e が奇数）。ここでは s にさらに 2P + 4 を足した量だけ寄せる
                 （寄せる量が違っても、厳密な平方根の P ビットへの切り捨ては同じになるはず。走行系と同じ書き方をしない所）。
  div(v, d)      nrm(±(|v.m| << K) // d.m, v.e − d.e − K)。走行系は K = P + 1。ここでは K = 2P + 5（同上）。
  1 歩           triangle: SA・SB・SC = groups(M, 塊 (j, k))・groups(M, 塊 (i, k))・groups(M, 塊 (i, j))、U = tri3(SA, SB, SC)。ほかは U = tri3(M, M, M)。
                 none:     k = U の 0 でない部の e の最大。全部の e から k を引き、E ← 3E + k。
                 whole:    groups(U, 全体で 1 塊)。 block8: groups(U, 8×8×8 の区画)。
                 cell:     Y = M の各マスの「re が 0 でなければ mul(re, re)、im が 0 でなければそれに add(･, mul(im, im))」（走行系の abs2_sparse）、
                           Q = tri3(Y, Y, Y)（実数。同じ順番）、U の各マスを root(Q の同じマス) で割る（走行系の divide_by_root_of_cells）。
  状態ファイル   走行系の save_state_v0_8 のとおり: 虚部が全部 0 なら FORMAT BIGEXP_HEX（1 行 5 項）、そうでなければ BIGEXP_COMPLEX_HEX（1 行 7 項、0 の部は「0 0」）。
                 仮数は「[-]0.<16 進>@0」（P ビットを 4 の倍数ビットに左寄せ、末尾の 0 を除く）、指数は e を 10 進で。
  読み込み       走行系の load_state_v0_8 のとおり: 同じマスの行が 2 回あれば後の行で上書き、値 0 の行は受け付けて持たない、PREC_BITS と NZ は使わない。
                 仮数の文字は [-]H[.H][@[+-]D] をその厳密な値として読む。P ビットより長ければ LongMantissa（走行系はエラーで止まる）。
使うのは Python の整数だけ。GMP、mpmath、倍精度、分数、乱数は使わない。
数えるもの（走行ごとに合計。どの分岐が試されたかを見るため）:
  掛け算の回数、足し算の回数、そのうち走行系の「置き換える場合」（指数の差が P + 3 以上）に当たる回数、結果が厳密に 0 になった回数（打ち消し）、
  割り算の回数と、走行系の商が P + 1 ビット／P + 2 ビットになる回数、平方根の回数と、走行系が s = P をとる回数／s = P + 1 をとる回数、
  和が厳密に 0 の塊の数（マスが 1 つも無い塊を含む）、複素数の積で片方が 0 だった回数は数えない（0 のマスは持たないので起こらない）。
追加の照合 W: N = 8 では block8 の塊は 1 個で whole と同じ計算になる。同じ初期値・同じ出発状態の whole と block8 の走行で、状態ファイルの SHA-256 が全部の歩で同じかを比べる。
この照合の限界: この計算も走行系と同じ者が書いた。演算の順番は走行系のソースを読んで写したので、ソースの読み違いは両方に同じように入る。Tri の定義そのものとの照合ではない。
出力: runs/check_2_answer_check_20261226/（per_run/<走行>.tsv = 歩ごとの結果と回数、result.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する）: nohup python3 <このファイル> all [procs=8] > runs/check_2_answer_check_20261226/logs/all.txt 2>&1 &
"""
import hashlib, json, os, pathlib, signal, sys, time
from math import isqrt
from multiprocessing import Pool

HERE = pathlib.Path(__file__).resolve().parent; RUNS = HERE / "runs" / "check_1_n8_same_30_runs_20261226"; OUT = HERE / "runs" / "check_2_answer_check_20261226"
ENGINE_SOURCE = HERE / "tri_bitexact_complex_normalization_by_parameter_engine.cpp"
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE)
sys.set_int_max_str_digits(0)
P = 0; Z = (0, 0); ZC = (Z, Z)
KEYS = ("multiplications", "additions", "additions_engine_far_case_exponents_P_plus_3_or_more_apart", "additions_result_exactly_zero", "divisions", "divisions_engine_quotient_P_plus_1_bits", "divisions_engine_quotient_P_plus_2_bits",
        "roots", "roots_engine_shift_P", "roots_engine_shift_P_plus_1", "groups_with_sum_exactly_zero", "cells_not_zero_at_start_of_step")
CNT = dict.fromkeys(KEYS, 0)


class LongMantissa(Exception):
    pass


def nrm(m, e):
    """厳密な値 m × 2^e → (m', e')、値 m' × 2^(e' − P)、|m'| はちょうど P ビット。長ければ 0 の方向へ切り捨て"""
    if m == 0:
        return Z
    a = -m if m < 0 else m; L = a.bit_length()
    if L > P:
        a >>= L - P
    elif L < P:
        a <<= P - L
    return (-a if m < 0 else a, e + L)


def mul(x, y):
    if x[0] == 0 or y[0] == 0:
        return Z
    CNT["multiplications"] += 1; return nrm(x[0] * y[0], x[1] + y[1] - 2 * P)


def add(x, y):
    """x に y を足す。厳密な和を作ってから切り捨てる"""
    if y[0] == 0:
        return x
    if x[0] == 0:
        return y
    CNT["additions"] += 1; d = x[1] - y[1]
    if d >= P + 3 or -d >= P + 3:
        CNT["additions_engine_far_case_exponents_P_plus_3_or_more_apart"] += 1
    r = nrm((x[0] << d) + y[0], y[1] - P) if d >= 0 else nrm(x[0] + (y[0] << -d), x[1] - P)
    if r[0] == 0:
        CNT["additions_result_exactly_zero"] += 1
    return r


neg = lambda x: (-x[0], x[1])


def cmul(a, b):
    if a == ZC or b == ZC:
        return ZC
    return (add(mul(a[0], b[0]), neg(mul(a[1], b[1]))), add(mul(a[0], b[1]), mul(a[1], b[0])))


cadd = lambda a, b: (add(a[0], b[0]), add(a[1], b[1]))


def div(v, d):
    """nrm(v ÷ d)、v は 0 でない、d > 0"""
    assert v[0] != 0 and d[0] > 0; a = -v[0] if v[0] < 0 else v[0]; CNT["divisions"] += 1
    CNT["divisions_engine_quotient_P_plus_1_bits" if ((a << (P + 1)) // d[0]).bit_length() == P + 1 else "divisions_engine_quotient_P_plus_2_bits"] += 1
    K = 2 * P + 5; q = (a << K) // d[0]; return nrm(-q if v[0] < 0 else q, v[1] - d[1] - K)


def root(x):
    """nrm(√x)、x > 0"""
    assert x[0] > 0; s = P + 1 if x[1] % 2 else P; CNT["roots"] += 1; CNT["roots_engine_shift_P_plus_1" if x[1] % 2 else "roots_engine_shift_P"] += 1
    s += 2 * P + 4; assert (x[1] - P - s) % 2 == 0; return nrm(isqrt(x[0] << s), (x[1] - P - s) // 2)


def tri3(A, B, C, N, mulf, addf, zero):
    """A・B・C は {(i, j, k): 値}（0 でないマスだけ。三つとも同じマスの集合）。走行系の compute_tri_sparse_3 の順番"""
    assert set(A) == set(B) == set(C); ipq, rpk, qjr, has_q = {}, {}, {}, set()
    for (a, b, c) in sorted(A):                                   # (a, b, c) の昇順 = 走行系の flat の順
        ipq.setdefault((a, c), []).append((b, A[(a, b, c)])); rpk.setdefault(b, []).append((a, c, C[(a, b, c)])); qjr.setdefault((a, c), []).append((b, B[(a, b, c)])); has_q.add(a)
    out = {}
    for i in range(N):
        row = {}
        for q in range(N):
            if q not in has_q or (i, q) not in ipq:
                continue
            acc = {}
            for p, a in ipq[(i, q)]:
                for r, k, c in rpk[p]:
                    if (q, r) not in qjr:
                        continue
                    prod = mulf(a, c)
                    acc[(r, k)] = prod if (r, k) not in acc else addf(acc[(r, k)], prod)
            for (r, k) in sorted(acc):
                av = acc[(r, k)]
                if av == zero:
                    continue
                for j, b in qjr[(q, r)]:
                    row[(j, k)] = addf(row.get((j, k), zero), mulf(av, b))
        for (j, k) in sorted(row):
            if row[(j, k)] != zero:
                out[(i, j, k)] = row[(j, k)]
    return out


def groups(X, G, group):
    """各マスを、その塊の大きさで割る。(割ったあとの配列, {塊: 割った数}) を返す"""
    S = {}
    for c in sorted(X):
        g = group(*c); re, im = X[c]
        if re[0] != 0:
            S[g] = add(S.get(g, Z), mul(re, re))
        if im[0] != 0:
            S[g] = add(S.get(g, Z), mul(im, im))
    R = {g: root(s) for g, s in sorted(S.items()) if s[0] != 0}; CNT["groups_with_sum_exactly_zero"] += G - len(R); out = {}
    for c in sorted(X):
        d = R[group(*c)]; re, im = X[c]; out[c] = (div(re, d) if re[0] != 0 else Z, div(im, d) if im[0] != 0 else Z)
    return out, R


def step(M, E, N, mode):
    """1 歩。(次の状態, 次の E) を返す。Tri が全部 0 なら (None, E)（走行系は all_zero_tri で止まる）"""
    if mode == "triangle":
        SA, _ = groups(M, N * N, lambda i, j, k: j * N + k); SB, _ = groups(M, N * N, lambda i, j, k: i * N + k); SC, _ = groups(M, N * N, lambda i, j, k: i * N + j); U = tri3(SA, SB, SC, N, cmul, cadd, ZC)
    else:
        U = tri3(M, M, M, N, cmul, cadd, ZC)
    if not U:
        return None, E
    if mode == "none":
        k = max(p[1] for z in U.values() for p in z if p[0] != 0); return {c: tuple((p[0], p[1] - k) if p[0] != 0 else Z for p in z) for c, z in U.items()}, 3 * E + k
    assert E == 0, "the engine refuses a start state with E != 0 unless --normalize none"
    if mode == "triangle":
        return U, 0
    if mode == "whole":
        return groups(U, 1, lambda i, j, k: 0)[0], 0
    if mode == "block8":
        assert N % 8 == 0; B = N // 8; return groups(U, B ** 3, lambda i, j, k: ((i // 8) * B + j // 8) * B + k // 8)[0], 0
    if mode == "cell":
        Y = {}
        for c, (re, im) in M.items():
            q = mul(re, re) if re[0] != 0 else Z
            if im[0] != 0:
                q = add(q, mul(im, im))
            Y[c] = q
        Q = tri3(Y, Y, Y, N, mul, add, Z); out = {}
        for c in sorted(U):
            assert c in Q, "the engine stops: cell mode: the sum of squares is zero where Tri is not"; d = root(Q[c]); re, im = U[c]; out[c] = (div(re, d) if re[0] != 0 else Z, div(im, d) if im[0] != 0 else Z)
        return out, 0
    raise ValueError(mode)


HEXD = set("0123456789abcdefABCDEF"); DECD = set("0123456789")


def token(m_tok, e_tok):
    """状態ファイルの仮数と指数の 2 項 → (m, e)。走行系の set_from_hex_tokens のとおり。形が合わなければ ValueError、P ビットより長ければ LongMantissa"""
    if m_tok == "0":
        return Z
    s = m_tok[1:] if m_tok.startswith("-") else m_tok; mant, at, ex = s.partition("@"); ip, _, fp = mant.partition("."); digits = ip + fp
    ed = e_tok[1:] if e_tok.startswith("-") else e_tok; xd = ex[1:] if ex[:1] in ("+", "-") else ex
    if not digits or not set(digits) <= HEXD or not ed or not set(ed) <= DECD or (at and (not xd or not set(xd) <= DECD or len(xd) > 18)):
        raise ValueError(f"token {m_tok[:40]} {e_tok[:40]}")
    m = int(digits, 16)
    if m == 0:
        return Z
    if m.bit_length() - ((m & -m).bit_length() - 1) > P:
        raise LongMantissa(f"{m.bit_length() - ((m & -m).bit_length() - 1)} significant bits")
    return nrm(-m if m_tok.startswith("-") else m, int(e_tok) + 4 * ((int(ex) if at else 0) - len(fp)))


def load(p, prec):
    """状態ファイル → (見出しの辞書, {(i, j, k): (実部, 虚部)}（0 でないマスだけ）)。DEC 形式はここでは読まない（照合 3 が別に読む）"""
    global P
    P = prec; H, M, fmt = {}, {}, None; lines = pathlib.Path(p).read_text().split("\n")
    for n, l in enumerate(lines):
        if not l or l[0] == "#":
            continue
        k, _, v = l.partition(" "); H[k] = v.split()[0] if v.split() else ""
        if k == "FORMAT":
            fmt = H[k]; body = lines[n + 1:]; break
        assert k in ("N", "PREC_BITS", "NZ", "TAU", "E_DEC"), f"the engine stops: Unexpected header key: {k}"
    assert fmt in ("BIGEXP_HEX", "BIGEXP_COMPLEX_HEX"), fmt; N = int(H["N"])
    for l in body:
        a = l.split()
        if not l or l[0] == "#" or len(a) < 3:
            continue
        try:
            i, j, k = int(a[0]), int(a[1]), int(a[2])
        except ValueError:
            continue                                                # 走行系も、先頭の 3 項が整数として読めない行は飛ばす
        assert 0 <= i < N and 0 <= j < N and 0 <= k < N, "the engine stops: Index out of range"
        M[(i, j, k)] = (token(a[3], a[4]), Z) if fmt == "BIGEXP_HEX" else (token(a[3], a[4]), token(a[5], a[6]))
    return H, {c: z for c, z in M.items() if z != ZC}


def mant(m):
    a = -m if m < 0 else m; L = a.bit_length(); h = f"{a << ((4 - L % 4) % 4):x}".rstrip("0"); return ("-0." if m < 0 else "0.") + h + "@0"


def text(N, prec_bits, tau, E, M):
    """走行系の save_state_v0_8 が書く文面"""
    real_only = all(z[1][0] == 0 for z in M.values()); L = ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {prec_bits}", f"TAU {tau}", f"E_DEC {E}", f"NZ {len(M)}", "FORMAT BIGEXP_HEX" if real_only else "FORMAT BIGEXP_COMPLEX_HEX"]
    for (i, j, k) in sorted(M):
        re, im = M[(i, j, k)]
        L.append(f"{i} {j} {k} {mant(re[0])} {re[1]}" if real_only else f"{i} {j} {k} " + " ".join("0 0" if p[0] == 0 else f"{mant(p[0])} {p[1]}" for p in (re, im)))
    return "\n".join(L) + "\n"


state_file = lambda d, t: pathlib.Path(d) / "states" / f"state_tau_{t:06d}.tri2"


def check_step(a):
    """τ 歩目から τ+1 歩目を計算して、走行系の τ+1 歩目のファイルと比べる。a = (走行フォルダ, 正規化, τ, P)"""
    d, mode, t, prec = a; H0, M0 = load(state_file(d, t), prec); N = int(H0["N"])
    for k in KEYS:
        CNT[k] = 0
    CNT["cells_not_zero_at_start_of_step"] = len(M0); M, E = step(M0, int(H0["E_DEC"]), N, mode); got = state_file(d, t + 1)
    if M is None:
        return t, "same (Tri is all zero and the engine wrote no next state)" if not got.exists() else "DIFFERENT: the recomputation gives all zero, the engine wrote a state", dict(CNT)
    if not got.exists():
        return t, "DIFFERENT: the engine wrote no next state", dict(CNT)
    want = text(N, prec, t + 1, E, M); have = got.read_text()
    if want == have:
        return t, "same", dict(CNT)
    H1, M1 = load(got, prec)
    if int(H1["E_DEC"]) != E:
        res = "DIFFERENT E"
    elif set(M1) != set(M):
        res = f"DIFFERENT set of cells not zero ({len(M1)} in the file, {len(M)} recomputed)"
    else:
        bad = [c for c in sorted(M) if M[c] != M1[c]]; res = f"DIFFERENT {len(bad)} cells, first {bad[0][0]} {bad[0][1]} {bad[0][2]}" if bad else "DIFFERENT text only (the values are equal)"
    return t, res, dict(CNT)


def answer_check(pool, d, mode, prec, t0, steps, out):
    """1 本の走行の t0 歩目から steps 歩ぶんに答え合わせを当て、歩ごとの表 out を書く（あれば読むだけ）。要約の辞書を返す"""
    d = pathlib.Path(d); out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        R = pool.map(check_step, [(str(d), mode, t, prec) for t in range(t0, t0 + steps)], chunksize=4)
        tmp = out.with_suffix(".tmp"); tmp.write_text("from_tau\tto_tau\tresult\t" + "\t".join(KEYS) + "\n" + "".join(f"{t}\t{t + 1}\t{res}\t" + "\t".join(str(c[k]) for k in KEYS) + "\n" for t, res, c in R)); tmp.rename(out)
    L = [l.split("\t") for l in out.read_text().splitlines()[1:]]; bad = [l for l in L if not l[2].startswith("same")]
    r = dict(run=rel(d), normalize=mode, prec=prec, steps_checked=len(L), steps_same=len(L) - len(bad), first_step_not_same=("none" if not bad else f"{bad[0][0]} -> {bad[0][1]}: {bad[0][2]}")); r.update({k: sum(int(l[3 + n]) for l in L) for n, k in enumerate(KEYS)}); return r


if __name__ == "__main__":
    assert sys.argv[1] == "all"; procs = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 8)
    try:
        os.setsid()
    except OSError:
        pass
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "logs" / "pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), "engine source sha256", sha(ENGINE_SOURCE), flush=True)
    dirs = sorted(d for d in RUNS.glob("BS__*") if (d / "done.json").exists()); rows = []
    with Pool(procs) as pool:
        for d in dirs:
            q = json.loads((d / "done.json").read_text()); t0 = time.time(); r = answer_check(pool, d, q["normalize"], q["prec"], 0, q["steps"], OUT / "per_run" / f"{d.name}.tsv"); rows.append(r)
            print(r["run"], f"{r['steps_same']}/{r['steps_checked']} same", r["first_step_not_same"], f"{time.time() - t0:.0f} s", time.strftime("%H:%M:%S"), flush=True)
    Wl = []                                                        # W: whole と block8（N = 8 では同じ計算）
    for d in dirs:
        if "__whole__" in d.name:
            b = d.parent / d.name.replace("__whole__", "__block8__"); A = (d / "states_sha256.tsv").read_text(); B = (b / "states_sha256.tsv").read_text(); n = len(A.splitlines()) - 1
            Wl.append(f"{d.name} vs {b.name}: " + (f"same ({n} state files)" if A == B else "DIFFERENT first at " + next(x.split("\t")[0] for x, y in zip(A.splitlines(), B.splitlines()) if x != y)))
    Hd = list(rows[0]); (OUT / "result.tsv").write_text("\t".join(Hd) + "\n" + "\n".join("\t".join(str(r[h]) for h in Hd) for r in rows) + "\n")
    tot = {k: sum(r[k] for r in rows) for k in KEYS}; nb = [r for r in rows if r["steps_same"] != r["steps_checked"]]
    (OUT / "summary.txt").write_text(f"runs checked: {len(rows)}, steps checked: {sum(r['steps_checked'] for r in rows)}, steps where the state file of the engine and the recomputation are the same: {sum(r['steps_same'] for r in rows)}\n"
        + ("every step of every run: same\n" if not nb else "NOT the same:\n" + "".join(f"  {r['run']}: {r['first_step_not_same']}\n" for r in nb))
        + "branches met (total over all runs):\n" + "".join(f"  {k}: {v}\n" for k, v in tot.items())
        + "branches never met: " + (", ".join(k for k, v in tot.items() if v == 0) or "none of the counted ones") + "\n"
        + "W (whole vs block8 at N = 8):\n" + "".join(f"  {w}\n" for w in Wl))
    fs = [pathlib.Path(__file__).resolve(), ENGINE_SOURCE, OUT / "result.tsv", OUT / "summary.txt"] + sorted((OUT / "per_run").glob("*.tsv"))
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
