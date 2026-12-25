#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""段階 0（その 1）：計画 2.1 節・2.2 節・2.3 節の式を、文字の恒等式・整数・分数で証明する。エンジンの走行はしない。2026-12-25
1 掛け算の規則 Tri(F ⊗ G) = Tri(F) ⊗ Tri(G)：F, G を 16 個の文字の 2×2×2 として、定義どおりの和の 64 マスを多項式として比べる。
  3 段（N = 8）は、段ごとに違う分数を置いて、定義どおりの和と厳密に比べる。
2 段の規則：配列 1 は 4 倍して板が入れ替わり、2 歩で 256 倍（4³ × 4）の自分に戻る。全部 1 は 8 倍。回転は、c² + s² = 1 のもとで 2 倍の「角 3 倍の回転」（cos 3θ = 4c³ − 3c、sin 3θ = 3s − 4s³）。
  板の書き方：配列 1 の板は Z + J と Z − J、全部 1 は 1 + X。
3 角の巡回：23 × 3^n を 124 で割った余りは 30 歩で初めて 23 に戻り、31 で割った余りは 0 以外の 30 通りを 1 回ずつ通る。
  3 を 2^m で割った余りが 1 に戻る歩数は 2^(m−2)（m = 3..12）。23/124 − 3/16 = −1/496。16 と 30 の最小公倍数は 240。
4 手計算の恒等式：1 + 2cos 2θ = sin 3θ / sin θ（c² + s² = 1 のもとで (1 + 2(c² − s²)) s = 3s − 4s³）。
出力: runs/packed_rotating_levels_20261225/proofs.txt
"""
import importlib, math
from fractions import Fraction as Q
import numpy as np
import sympy as sp
P = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def same(A, B):
    return all(a == b for a, b in zip(A.flat, B.flat))


def product_rule():
    R, *g = sp.ring("f0:8,g0:8", sp.ZZ); F, G = P.level(g[:8]), P.level(g[8:]); ok = same(P.tri(P.product([F, G])), P.product([P.tri(F), P.tri(G)]))
    say(f"1 Tri(F x G) = Tri(F) x Tri(G), F and G with 16 letters, all 64 cells as polynomials: {ok}"); assert ok
    Fs = [P.level([Q(n + 2 + 3 * l, 2 * n + 5 + l) * (-1) ** (n * l) for n in range(8)]) for l in range(3)]; ok = same(P.tri(P.product(Fs)), P.product([P.tri(F) for F in Fs]))
    say(f"  three levels (N = 8), different fractions in every level, sum by the definition = product of the three Tri, exactly: {ok}"); assert ok


def level_rules():
    A = P.level(P.A1); one = P.level([1] * 8); ok = same(P.tri(A), 4 * P.swap(A)) and same(P.tri(P.tri(A)), 256 * A) and same(P.tri(one), 8 * one)
    say(f"2 array 1: Tri = 4 x (plates exchanged), Tri Tri = 256 x itself; all ones: Tri = 8 x itself (integers): {ok}"); assert ok
    Z, J, X, I = np.array([[1, 0], [0, -1]]), np.array([[0, 1], [-1, 0]]), np.array([[0, 1], [1, 0]]), np.eye(2, dtype=int)
    ok = all((A[:, j, :] == m).all() for j, m in ((0, Z + J), (1, Z - J))) and all((one[:, j, :] == I + X).all() for j in (0, 1)); say(f"  plates: array 1 = Z + J, Z - J; all ones = 1 + X: {ok}"); assert ok
    c, s = sp.symbols("c s"); T = P.tri(P.rot(c, s)); W = 2 * P.rot(4 * c ** 3 - 3 * c, 3 * s - 4 * s ** 3)
    ok = all(sp.reduced(sp.expand(a - b), [c ** 2 + s ** 2 - 1], c, s)[1] == 0 for a, b in zip(T.flat, W.flat)); say(f"  rotation: Tri(rot(theta)) = 2 rot(3 theta) modulo c^2 + s^2 = 1, all 8 cells: {ok}"); assert ok
    ok = sp.reduced(sp.expand((1 + 2 * (c ** 2 - s ** 2)) * s - (3 * s - 4 * s ** 3)), [c ** 2 + s ** 2 - 1], c, s)[1] == 0; say(f"4 (1 + 2 cos 2 theta) sin theta = sin 3 theta modulo c^2 + s^2 = 1: {ok}"); assert ok


def cycle():
    orb = [23 * pow(3, n, 124) % 124 for n in range(31)]; per = next(n for n in range(1, 200) if orb[0] * pow(3, n, 124) % 124 == orb[0]); m31 = sorted(x % 31 for x in orb[:30])
    say(f"3 numerators of 23 x 3^n mod 124, n = 0..30: {orb}"); say(f"  first return at step {per}; residues mod 31 over one cycle are 1..30 once each: {m31 == list(range(1, 31))}; residues mod 4 alternate: {[x % 4 for x in orb[:4]]}"); assert per == 30 and m31 == list(range(1, 31))
    o2 = {m: next(n for n in range(1, 5000) if pow(3, n, 2 ** m) == 1) for m in range(3, 13)}; say(f"  steps for 3^n = 1 mod 2^m: {o2}; equal to 2^(m-2): {all(v == 2 ** (m - 2) for m, v in o2.items())}"); assert all(v == 2 ** (m - 2) for m, v in o2.items())
    say(f"  3/16: numerators 3 x 3^n mod 16 = {[3 * pow(3, n, 16) % 16 for n in range(5)]} (returns after 4 steps)")
    say(f"  23/124 - 3/16 = {Q(23, 124) - Q(3, 16)}; lcm(16, 30) = {math.lcm(16, 30)}; lcm(8, 30) = {math.lcm(8, 30)}; lcm(4, 30) = {math.lcm(4, 30)}")
    say(f"  the four numerators of the levels (23 x 3^m mod 124, m = 0..3): {orb[:4]} = KNUM of the library: {orb[:4] == P.KNUM}"); assert orb[:4] == P.KNUM


if __name__ == "__main__":
    P.OUT.mkdir(parents=True, exist_ok=True); product_rule(); level_rules(); cycle(); (P.OUT / "proofs.txt").write_text("\n".join(TXT) + "\n"); print("ALL PASSED")
