#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：2×2×2 の周期 2 の配列（種なし）で、添字 1 本だけが違う対の位相 α, β と、添字 2 本が違う対の位相 γ を読み、
球面の関係 cos γ = cos α · cos β と、平らな関係 γ² = α² + β² に照らす。2026-12-20

状態: 配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1) の各マスを 1/2 にした配列（添字 4x+2y+z、T_(x+1)(y+1)(z+1)）と、それに Tri を 1 回掛けた配列。
  ギチギチの 8×8×8（種なし）で隣の添字へ 1 つ進むことは、偶数番・奇数番の入れ替えなので、この 2×2×2 で添字を入れ替えることと同じ。
式: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk。
読み方（私が置いた定義。木原さんの指示は「同じ読み方で読んで比べる」で、どの対をどう取るかは私が決めた）:
  基準のマス c と、添字 d1 だけを入れ替えたマス c1、添字 d2 だけを入れ替えたマス c2、両方を入れ替えたマス c12 を取る。
  そのままの読み方  α = arg(T_c + i T_c1)、β = arg(T_c + i T_c2)、γ = arg(T_c + i T_c12)（45° の奇数倍）。
  双対な読み方      α' = arg((T_c + T_c1) + i (T_c1 − T_c)) など（45° の偶数倍。値が等しい 2 マスで 0°）。
  角度は −180° より大きく 180° 以下に取り、大きさ |α| などで比べる。
比べるもの: 読んだ |γ|、球面の式が要求する γ_s = arccos(cos α · cos β)、平らな式が要求する γ_f = sqrt(α² + β²)。
  あわせて、Tri 1 回の倍率 h（a だけ反転 / b だけ反転 / 両方反転）について、s = h − 1 が s_両方 ≡ s_a + s_b + s_a·s_b (mod 8) を満たすかを数える。
割り算は使わない（arccos と平方根は比べる側の式に使う）。乱数は使わない。値は全部このプログラムが式から作る。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import collections, hashlib, importlib.util, itertools, math, pathlib, time

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
SRC = HERE / "figure_tri_on_2x2x2_the_28_pairs_of_cells_as_harmonics_phase_multiplied_by_1_3_5_7_under_one_tri_waves_complete_network_and_the_dual_reading_by_sum_and_difference_with_even_phases_20261220.py"
spec = importlib.util.spec_from_file_location("pairs", SRC); mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
fold = lambda m: 45 * m if 45 * m <= 180 else 45 * m - 360


def flip(c, d):
    c = list(c); c[d] = 3 - c[d]; return tuple(c)


def read(state, dual):
    """基準のマス 8 個 × 添字の組 3 通り = 24 通りについて (|α|, |β|, |γ|, cos α·cos β, cos γ) を数える。"""
    cnt = collections.Counter()
    for c in mod.CELLS:
        for d1, d2 in ((0, 1), (1, 2), (2, 0)):
            ang = []
            for o in (flip(c, d1), flip(c, d2), flip(flip(c, d1), d2)):
                m = mod.phase(state[c] + state[o], state[o] - state[c]) if dual else mod.phase(state[c], state[o])
                ang.append(fold(m))
            cnt[tuple(ang)] += 1
    return cnt


def table(cnt):
    out = ["   alpha   beta  gamma | cos a*cos b   cos gamma  equal | |gamma| read  sphere gamma_s  flat gamma_f | count"]
    agree = 0
    for (a, b, g), n in sorted(cnt.items()):
        ca, cb, cg = (math.cos(math.radians(v)) for v in (a, b, g))
        eq = abs(ca * cb - cg) < 1e-12; agree += n * eq
        gs = math.degrees(math.acos(max(-1.0, min(1.0, ca * cb)))); gf = math.hypot(a, b)
        out.append(f"   {a:5d}  {b:5d}  {g:5d} | {ca * cb:11.6f} {cg:11.6f}  {str(eq):5s} | {abs(g):12d} {gs:14.4f} {gf:13.4f} | {n:5d}")
    out.append(f"   cos gamma = cos alpha * cos beta holds in {agree} of {sum(cnt.values())} cases")
    return out


def main():
    t0 = time.time(); s0 = mod.A0; s1 = mod.tri(s0); txt = []
    for name, st in (("array 1 (each cell 1/2)", s0), ("after one Tri", s1)):
        for dual in (False, True):
            txt += [f"state: {name}; reading: {'dual (sum and difference)' if dual else 'as it is (a + i b)'}"] + table(read(st, dual)) + [""]
    # Tri 1 回の倍率 h と s = h − 1 の合成
    rows = mod.compute()[4]; F = set(mod.compute()[2])
    hs = collections.defaultdict(set)
    for r in rows:
        hs[(r["a"] in F, r["b"] in F)].add(r["h"])
    assert all(len(v) == 1 for v in hs.values())
    h = {k: next(iter(v)) for k, v in hs.items()}
    ha, hb, hab, h0 = h[(True, False)], h[(False, True)], h[(True, True)], h[(False, False)]
    sa, sb, sab = ha - 1, hb - 1, hab - 1
    txt += ["multiplier h of the pair phase under one Tri (from all 56 ordered pairs):",
            f"   neither cell flips: h = {h0};  only a flips: h = {ha};  only b flips: h = {hb};  both flip: h = {hab}",
            f"   h_both = h_a * h_b (mod 8): {hab} = {ha}*{hb} mod 8 = {(ha * hb) % 8}  -> {hab == (ha * hb) % 8}",
            f"   s = h - 1:  s_a = {sa}, s_b = {sb}, s_both = {sab}",
            f"   linear sum s_a + s_b (mod 8) = {(sa + sb) % 8}  -> equal to s_both: {(sa + sb) % 8 == sab}",
            f"   with the cross term s_a + s_b + s_a*s_b (mod 8) = {(sa + sb + sa * sb) % 8}  -> equal to s_both: {(sa + sb + sa * sb) % 8 == sab}", "",
            "for comparison (known formulas, steps of 45 degrees on a sphere): legs 45, 45 -> gamma_s = 60, flat 63.6396; legs 90, 90 -> gamma_s = 90, flat 127.2792", "",
            "program sha256: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
            "source sha256:  " + hashlib.sha256(SRC.read_bytes()).hexdigest(),
            time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.2f} s"]
    OUT.write_text("\n".join(txt) + "\n"); print("\n".join(txt))


if __name__ == "__main__":
    main()
