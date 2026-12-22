#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""検証：正規化を引数で切り替えるエンジン v0_7。2026-12-22
1. 5 つのしかたを、独立に書いた計算（mpmath 2048 ビット、行列の形）と比べる。N = 8（詰めた状態に種）20 歩、N = 16（区画が 8 個ある詰めた状態に種、区画ごとに大きさを変えたもの）6 歩。
2. cell と triangle を、定義の式どおりの 6 重の和（N = 4、不ぞろいな整数の配列、3 歩）と比べる。
3. none が v0_5 と、状態も軌跡もバイト単位で同じ（N = 8、300 歩）。
4. none と whole は、共通の 1 つの数を除いて同じ（形の差）。N = 8 では whole と block8 が同じ。
5. スレッド 1 と 8 が同じ。100 歩で保存して再開した走行が、通しと同じ（5 つとも）。
6. 規則を変える引数と、--normalize なしで止まる。
基準: 512 ビット。差は 2^(-500 + 1.6 τ) 以下。出力: runs/check_engine_v0_7_20261222.txt
"""
import hashlib, itertools, pathlib, subprocess, sys, tempfile
import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent; UE = HERE.parent
sys.path.insert(0, str(UE / "bigexp_v0_1")); sys.dont_write_bytecode = True
import tri_bigexp_io as io

EXE = HERE / "tri_normalization_by_parameter_engine"; V5 = UE / "bigexp_v0_5_sparse_seed_every_step_on_chosen_cells" / "tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine"
MODES = ("none", "whole", "block8", "cell", "triangle"); PREC = 2048; mp.mp.prec = PREC
A1 = (1, 1, 1, -1, -1, -1, 1, -1); TXT, OK = [], []


def say(ok, s):
    OK.append(ok); TXT.append(("OK  " if ok else "BAD ") + s); print(TXT[-1], flush=True)


def write(p, T):
    N = len(T); L = [(i, j, k) for i, j, k in np.ndindex(N, N, N) if T[i, j, k] != 0]
    with open(p, "w") as f:
        f.write(f"# TRI_BIGEXP_STATE_V1\nN {N}\nPREC_BITS 512\nTAU 0\nE_DEC 0\nNZ {len(L)}\nFORMAT BIGEXP_HEX\n")
        for i, j, k in L:
            m, e = mp.frexp(abs(T[i, j, k])); h = int(mp.floor(mp.ldexp(m, 512))); f.write(f"{i} {j} {k} {'-' if T[i, j, k] < 0 else ''}0.{h:0128x}@0 {int(e)}\n")


def load(p):
    s = io.load_bigexp_state_mpmath(str(p), prec_bits=PREC); mp.mp.prec = PREC; N = s["N"]; T = np.full((N, N, N), mp.mpf(0), dtype=object)
    for c, (m, e) in s["entries"].items():
        T[c] = mp.ldexp(m, e)
    return T, s["E"]


def loop(A, B, C):
    N = len(A); O = np.empty_like(A)
    for j in range(N):
        O[:, j, :] = sum(A[:, p, :].dot(B[:, j, :]).dot(C[:, p, :]) for p in range(N))
    return O


nrm = lambda v: mp.sqrt(sum(x * x for x in np.ravel(v)))


def step(T, mode):
    N = len(T)
    if mode == "triangle":
        A, B, C = T.copy(), T.copy(), T.copy()
        for x, y in np.ndindex(N, N):
            for M, ix in ((A, np.s_[:, x, y]), (B, np.s_[x, :, y]), (C, np.s_[x, y, :])):
                n = nrm(M[ix])
                if n:
                    M[ix] = M[ix] / n
        return loop(A, B, C)
    P = loop(T, T, T)
    if mode == "whole":
        return P / nrm(P)
    if mode == "block8":
        for a in itertools.product(range(0, N, 8), repeat=3):
            ix = tuple(slice(x, x + 8) for x in a); n = nrm(P[ix])
            if n:
                P[ix] = P[ix] / n
    if mode == "cell":
        S = loop(T * T, T * T, T * T); P = np.array([p / mp.sqrt(s) if p != 0 else p for p, s in zip(P.ravel(), S.ravel())], dtype=object).reshape(P.shape)
    return P


def literal(T, mode):
    N = len(T); O = np.full((N, N, N), mp.mpf(0), dtype=object); R = range(N)
    for i, j, k in np.ndindex(N, N, N):
        s = q = mp.mpf(0)
        for p, x, r in np.ndindex(N, N, N):
            t = T[i, p, x] * T[x, j, r] * T[r, p, k]
            if mode == "triangle":
                d = mp.sqrt(sum(T[a, p, x] ** 2 for a in R)) * mp.sqrt(sum(T[x, b, r] ** 2 for b in R)) * mp.sqrt(sum(T[r, p, c] ** 2 for c in R)); s += t / d if d else 0
            else:
                s += t; q += t * t
        O[i, j, k] = s if mode == "triangle" else (s / mp.sqrt(q) if s else s)
    return O


def run(d, mode, steps, init, save, *o, exe=EXE):
    r = subprocess.run([str(exe), "--out-dir", str(d), "--prec", "512", "--steps", str(steps), "--init-file", str(init), "--save-steps", save, *(["--normalize", mode] if mode else []), *map(str, o)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


sh = lambda d: {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted((d / "states").glob("*.tri2"))}
bits = lambda x: float(mp.log(x, 2)) if x else -9999.0


def packed(N, blocks=False):
    T = np.array([[[mp.mpf(A1[4 * (i % 2) + 2 * (j % 2) + k % 2]) for k in range(N)] for j in range(N)] for i in range(N)], dtype=object)
    for n, c in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
        T[c] *= 1 + mp.mpf(1) / 2 ** (4 + n)
    if blocks:
        for a in itertools.product(range(0, N, 8), repeat=3):
            T[tuple(slice(x, x + 8) for x in a)] *= 1 + mp.mpf(a[0] // 8 + 2 * (a[1] // 8) + 4 * (a[2] // 8)) / 64
    return T


def main():
    with tempfile.TemporaryDirectory() as td:
        td = pathlib.Path(td)
        for N, n, T0 in ((8, 20, packed(8)), (16, 6, packed(16, True))):
            write(td / f"i{N}", T0)
            for m in MODES:
                run(td / f"{N}{m}", m, n, td / f"i{N}", f"0..{n}"); T, _ = load(td / f"i{N}"); w, last = -9999.0, 0
                for t in range(n + 1):
                    A, E = load(td / f"{N}{m}" / "states" / f"state_tau_{t:06d}.tri2"); B = T
                    if m == "none":     # 共通の 2 のべきを除く（最大の値でそろえる）
                        A = A / max(abs(x) for x in A.ravel()); B = B / max(abs(x) for x in B.ravel())
                    last = bits(max(abs(x - y) for x, y in zip(A.ravel(), B.ravel())) / max(abs(x) for x in B.ravel())); w = max(w, last - 1.6 * t); T = step(T, m)
                say(w < -500, f"1. N = {N}, {m:8s}: relative difference from the independent calculation at step {n}: 2^{last:.1f}")
        T4 = np.array([mp.mpf(((7 * x * x + 3 * x) % 11) - 5) for x in range(64)], dtype=object).reshape(4, 4, 4); write(td / "i4", T4)
        for m in ("cell", "triangle"):
            run(td / f"4{m}", m, 3, td / "i4", "0..3"); T, _ = load(td / "i4"); w = -9999.0
            for t in range(4):
                A, _ = load(td / f"4{m}" / "states" / f"state_tau_{t:06d}.tri2"); w = max(w, bits(max(abs(x - y) for x, y in zip(A.ravel(), T.ravel())))); T = literal(T, m) if t < 3 else T
            say(w < -490, f"2. N = 4, {m:8s}: against the definition written as six sums, 3 steps: largest difference 2^{w:.1f}")
        run(td / "a", "none", 300, td / "i8", "0..300"); run(td / "b", None, 300, td / "i8", "0..300", exe=V5); a, b = sh(td / "a"), sh(td / "b")
        say(a == b and len(a) == 301 and (td / "a" / "trajectory.tsv").read_text() == (td / "b" / "trajectory.tsv").read_text(), f"3. none = v0_5: {len(a)} state files and the trajectory, byte for byte")
        for N, n in ((8, 20), (16, 6)):
            x = lambda m: load(td / f"{N}{m}" / "states" / f"state_tau_{n:06d}.tri2")[0]; P, W, K = x("none"), x("whole"), x("block8")
            d = bits(max(abs(u - v) for u, v in zip((P / nrm(P)).ravel(), (W / nrm(W)).ravel()))); e = max(abs(u - v) for u, v in zip(W.ravel(), K.ravel()))
            say(d < -460 and ((e == 0) if N == 8 else (e > mp.mpf(10) ** -6)), f"4. N = {N}: none and whole have the same shape (difference 2^{d:.1f}); whole and block8 " + ("are the same bits" if N == 8 else f"differ (2^{bits(e):.1f}), as they should"))
        for m in MODES:
            run(td / f"c{m}", m, 200, td / "i8", "0,100..200", "--threads", 8); run(td / f"d{m}", m, 200, td / "i8", "0,100..200", "--threads", 1); run(td / f"e{m}", m, 100, td / f"c{m}" / "states" / "state_tau_000100.tri2", "100..200")
            c, d, e = sh(td / f"c{m}"), sh(td / f"d{m}"), sh(td / f"e{m}"); say(c == d and len(e) == 101 and all(c[k] == v for k, v in e.items()), f"5. {m:8s}: threads 1 = 8, and resumed at step 100 = continuous ({len(e)} files)")
        q = [subprocess.run([str(EXE), "--out-dir", str(td / "z"), "--steps", "1", "--init-file", str(td / "i8"), *o], capture_output=True).returncode for o in ((), ("--normalize", "x"), ("--normalize", "whole", "--kappa", "1/2"), ("--normalize", "none", "--complex"), ("--normalize", "none", "--seed-all-every-step", "1/9"))]
        say(all(q), "6. stops without --normalize, with an unknown way, and with options that change the rule")
    TXT.append(f"ALL: {all(OK)} ({len(OK)} checks)"); print(TXT[-1]); (HERE / "runs").mkdir(exist_ok=True); (HERE / "runs" / "check_engine_v0_7_20261222.txt").write_text("\n".join(TXT) + "\n", encoding="utf-8")


main()
