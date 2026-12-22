#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：背景なしで、ずれの違う 32 の巡回を 2 本置く。N = 64、40 歩。2026-12-22
1 本目：i の対 a、k の対 a+1、j の対 0、大きさ 1。2 本目：k の対 a+1+g、j の対 1、大きさ q（1 または 1/64）。どちらも配列 1。g = 1, 2, 4, 8, 16。
式（走行の前に書いた予想）: j の対ごとの 32×32 行列 M_p は全部が 1 つずらす行列 S のべきなので可換で、Tri は M_b → Σ_p M_p M_b M_p = M_b Σ_p M_p²。
  1. 波 k（角 θ）ごとに c1 → c1 (c1²+c2²)、c2 → c2 (c1²+c2²)。比 c2/c1 は変わらない（可換ならいつでも）。
  2. |c1²+c2²| = |1 + q² e^(2igθ)| なので、2gθ ≡ 0 の波だけが残る。角は 180°/g の倍数（32 本の中にあるもの）。
     g = 1: 0,180（止まる）。g = 2: 90° おき（2 歩で戻る）。g = 4: 45° おき（2 歩）。g = 8: 22.5° おき（4 歩で一巡）。g = 16: 32 本全部（崩れず、8 歩で一巡）。
  3. ただし 1 マスを (1 + 2^-30) 倍にすると、波の強さの差が毎歩 3 倍に育ち、g = 16 でも 20 歩前後で崩れる。
     → 結果：この予想は外れた。列の上の 1 マスの変更は全部の波の強さに同じだけ効く（v_k⁺ E v_k ÷ c_k が k によらない）ので、差がつかない。
  4. （3 の結果を見たあとの予想）列から外れた空きマス（i の対 0、k の対 3、j の対 0 の 1 マス）に 2^-30 を入れると、波 k への効き方が cos(2θ_k) と角によるので、差が 3 倍ずつ育って崩れる。
計算: もとの 64×64×64 の Tri（倍精度、毎歩 2 のべき乗でそろえる）。乱数なし。
読出し: 1 本目と 2 本目の板の波ごとの強さ（最大の半分より大きい波の角）、比 c2/c1 の τ = 0 からの変化（残っている波で）、n 歩後の自分との一致が初めて 1 になる n。
出力: results/<このファイル名>.txt
"""
import importlib.util, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("prev", HERE / "run_n64_32_cycle_of_2x2x2_arrays_placed_in_the_empty_cells_of_the_sparse_state_or_replacing_cells_of_the_packed_state_size_ratio_equal_or_balanced_24_steps_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
NP, STEPS = 32, 40
V = np.exp(2j * np.pi * np.outer(np.arange(NP), np.arange(NP)) / NP) / np.sqrt(NP)
TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def waves(T, j, tau):
    X = np.einsum("aibjck,ijk->abc", T.reshape(NP, 2, NP, 2, NP, 2), R.A1 if tau % 2 == 0 else R.A3)[:, j] / 8
    return np.einsum("ak,ac,ck->k", V.conj(), X, V)


def main():
    for speck, where in ((0, "none"), (2.0 ** -30, "on"), (2.0 ** -30, "off")):
        say({"none": "== no change", "on": "== one cell of the first cycle times (1 + 2^-30)", "off": "== 2^-30 put into one empty cell off the cycle (i 0, j 0, k 6)"}[where])
        for q in (1.0, 1 / 64):
            for g in (1, 2, 4, 8, 16):
                T = R.cyc(1, 0, R.A1) + q * R.cyc(1 + g, 1, R.A1)
                if where == "on":
                    T[0, 0, 2] *= 1 + speck
                if where == "off":
                    assert T[0, 0, 6] == 0
                    T[0, 0, 6] = speck
                H = [T]
                for _ in range(STEPS + 8):
                    x = R.tri(H[-1]); H.append(np.ldexp(x, -int(np.frexp(np.abs(x).max())[1])))
                r0 = waves(H[0], 1, 0) / waves(H[0], 0, 0)
                hist, drift = [], 0.0
                for tau in range(STEPS + 1):
                    c1, c2 = waves(H[tau], 0, tau), waves(H[tau], 1, tau)
                    al = np.abs(c1) > .5 * np.abs(c1).max()
                    hist.append(int(al.sum())); drift = max(drift, np.abs(c2[al] / c1[al] - r0[al]).max())
                ang = [f"{360*k/NP:g}" for k in np.nonzero(al)[0]]
                cos = [1 - (H[STEPS] * H[STEPS + n]).sum() / np.sqrt((H[STEPS] ** 2).sum() * (H[STEPS + n] ** 2).sum()) for n in range(1, 9)]
                per = next((n + 1 for n, c in enumerate(cos) if c < 1e-9), None)
                brk = next((t for t, h in enumerate(hist) if h < 32), None)
                say(f"  size of the 2nd {q:8.6f}, difference of shift g = {g:2d}: waves left at tau 40: {hist[-1]:2d}" + (f" ({', '.join(ang)})" if len(ang) <= 8 else f" (every {360/len(ang):g} deg)") + f"; first step with fewer than 32: {brk}; returns after {per} steps; change of the ratio c2/c1 over tau 0..40 on the waves left: {drift:.1e}")
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text("\n".join(TXT) + "\n", encoding="utf-8")


main()
