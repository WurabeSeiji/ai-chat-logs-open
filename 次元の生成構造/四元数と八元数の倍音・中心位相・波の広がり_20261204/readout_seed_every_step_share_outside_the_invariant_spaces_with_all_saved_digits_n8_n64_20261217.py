#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：毎歩の種の走行で、状態が入る空間の「外」にある二乗和の割合を、保存した桁を全部使って読む。N = 8 と N = 64。2026-12-17

経緯: 論文『毎歩シード』（2026-12-16）は、空間の外の割合を、状態を倍精度に直してから求めていた
  （readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.py）。そのため下限が 10^-14 前後で、
  「10^-14 以下」としか言えなかった。XSci の AI 査読（Reviewer3、12/17、指摘 3・4）は、N = 64 の 4×4×4 の外の割合と、
  N = 8 の虚単位の添字どうしの等しさが、倍精度の下限より下で育っていないかを確かめていないと指摘した。
方法: 状態ファイルの各マス（仮数部と 2 のべき）を mpmath で読み、精度 PREC_READ ビットで射影を計算する。倍精度には直さない。
  空間は添字ごとに直交するベクトルの組 {v_a} で与え、内側の二乗和を
     Σ_{abc} (Σ_{ijk} T_ijk v_a[i] v_b[j] v_c[k])² / (|v_a|² |v_b|² |v_c|²)
  で求める。外の割合 = 1 − 内側 / (T の二乗和)。割り算はこの読出しの中だけで、走行には入っていない。乱数は使わない。
  PREC_READ は 4096 ビットなので、割合は 10^-1200 程度まで読める（走行の仮数部は 256〜1024 ビット指定）。
空間:
  W（N = 8、2 次元）: e_0 と u = e_1 + … + e_7。2×2×2 = W⊗W⊗W。
  N = 64: 添字 8A + a について W⊗W（4 次元）。4×4×4。
  8 マスの状態から始めた走行（N = 8、3 次元）: 対の 2 添字と、残り 6 添字の等しい和。
     種 1 の 8 マス: i, k は {6,7}、j は {0,1}。種 2 の 8 マス: i, k は {2,3}、j は {0,1}。3×3×3。
     これらの走行では 2×2×2 の外の割合も読む。
読む走行: 表から始めた毎歩の種（512 ビットの ＋ε・−ε・交互 × ε 3 通り、256・1024 ビットの ＋ε・交互）、
  8 マスの状態から始めた 18 本、N = 64 の 2 本、表で 0 の 448 マスだけに毎歩足した 9 本（v0_5、12/17。あれば読む）。
出力: results/readout_seed_every_step_share_outside_the_invariant_spaces_with_all_saved_digits_n8_n64_20261217.tsv / .txt
  log10 の値で書く。割合がちょうど 0 のときは "exact 0" と書く。
使い方: python3 このファイル
"""
import pathlib
import sys

import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402

PREC_READ = 4096
V03 = HERE / "unified_engine_v2" / "bigexp_v0_3_sparse_fullsave" / "runs"
V04 = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
V05 = HERE / "unified_engine_v2" / "bigexp_v0_5_sparse_seed_every_step_on_chosen_cells" / "runs"
CHK = V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215"
V03M = V03 / "n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215"
PRUN = V04 / "n8_seed_every_step_precision_256_and_1024_to_40000_20261215"
N64 = V04 / "n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215"
R448 = V05 / "n8_seed_at_every_step_only_on_the_448_cells_that_are_zero_in_the_table_to_40000_20261217"
OUT = HERE / "results" / "readout_seed_every_step_share_outside_the_invariant_spaces_with_all_saved_digits_n8_n64_20261217"
EPS = ["1over10000", "1over640000", "1over40960000"]
N8_STEPS = [0, 20, 60, 100, 1000, 5000, 10000, 20000, 30000, 40000]

mpmath.mp.prec = PREC_READ
ONE = mpmath.mpf(1)


def unit(n, i):
    return [ONE if a == i else mpmath.mpf(0) for a in range(n)]


def W8():
    return [unit(8, 0), [mpmath.mpf(0)] + [ONE] * 7]


def pair_space(pair):
    return [unit(8, pair[0]), unit(8, pair[1]), [mpmath.mpf(0) if a in pair else ONE for a in range(8)]]


def W64():
    w = W8()
    return [[x * y for x in a for y in b] for a in w for b in w]   # index 8A + a


def read_entries(path):
    st = tbio.load_bigexp_state_mpmath(str(path), prec_bits=PREC_READ)
    ent = [(idx, m, e) for idx, (m, e) in st["entries"].items() if m != 0]
    emax = max(e for _, _, e in ent)
    return [(idx, mpmath.ldexp(m, e - emax)) for idx, m, e in ent]   # 2 のべきで単位をそろえるだけ（読出しの中）


def share_outside(ent, n, spaces):
    """spaces = (vectors for i, vectors for j, vectors for k)。外の割合を mpf で返す。"""
    total = mpmath.fsum(v * v for _, v in ent)
    vi, vj, vk = spaces
    # contract k first: A[(i, j, c)] = Σ_k T_ijk vk[c][k]
    A = {}
    for (i, j, k), v in ent:
        for c, w in enumerate(vk):
            if w[k] != 0:
                A[(i, j, c)] = A.get((i, j, c), 0) + v * w[k]
    B = {}
    for (i, j, c), v in A.items():
        for b, w in enumerate(vj):
            if w[j] != 0:
                B[(i, b, c)] = B.get((i, b, c), 0) + v * w[j]
    C = {}
    for (i, b, c), v in B.items():
        for a, w in enumerate(vi):
            if w[i] != 0:
                C[(a, b, c)] = C.get((a, b, c), 0) + v * w[i]
    n2 = lambda w: mpmath.fsum(x * x for x in w)
    inside = mpmath.fsum(v * v / (n2(vi[a]) * n2(vj[b]) * n2(vk[c])) for (a, b, c), v in C.items())
    return 1 - inside / total


def fmt(x):
    if x == 0:
        return "exact 0"
    if x < 0:
        return f"-10^{float(mpmath.log10(-x)):.1f}"
    return f"{float(mpmath.log10(x)):.2f}"


def state_at(d, s):
    files = sorted((d / "states").glob("state_tau_*.tri2"))
    if not files:
        return None
    tau0 = int(files[0].stem.split("_")[-1])
    p = d / "states" / f"state_tau_{tau0 + s:06d}.tri2"
    return p if p.exists() else None


def main():
    w2 = (W8(), W8(), W8())
    w4 = (W64(), W64(), W64())
    jobs = []   # (group, label, n, folder, steps, {name: spaces})
    for sign in ("plus", "alternating", "minus"):
        for e in EPS:
            d = (V03M / f"tau0_table__all512_every_step__minus__eps_{e}") if sign == "minus" else CHK / f"{sign}__tau0_table__eps_{e}"
            jobs.append(("表から、全 512 マスに毎歩、512 ビット", f"{sign} {e}", 8, d, N8_STEPS, {"2x2x2": w2}))
    for prec in (256, 1024):
        for sign in ("plus", "alternating"):
            for e in EPS:
                jobs.append((f"表から、全 512 マスに毎歩、{prec} ビット", f"{sign} {e}", 8, PRUN / f"p{prec}__{sign}__eps_{e}", [40000], {"2x2x2": w2}))
    for bg, pair in (("tau5000_bg_seed1", (6, 7)), ("tau5000_bg_seed2", (2, 3))):
        w3 = (pair_space(pair), pair_space((0, 1)), pair_space(pair))
        for sign in ("plus", "alternating", "minus"):
            for e in EPS:
                d = (V03M / f"{bg}__all512_every_step__minus__eps_{e}") if sign == "minus" else CHK / f"{sign}__{bg}__eps_{e}"
                jobs.append((f"8 マスの状態（{bg}）から、全 512 マスに毎歩、512 ビット", f"{sign} {e}", 8, d, [0, 5000, 40000],
                             {"3x3x3": w3, "2x2x2": w2}))
    for sign in ("plus", "alternating"):
        d = N64 / f"n64_tau0_table__all_cells_every_step__{sign}__eps_1over10000"
        jobs.append(("N = 64、表から、全マスに毎歩、512 ビット", f"{sign} 1over10000", 64, d, [0, 10, 20, 30, 60, 100, 200, 300, 400], {"4x4x4": w4}))
    for sign in ("plus", "alternating", "minus"):
        for e in EPS:
            jobs.append(("表から、表で 0 の 448 マスだけに毎歩（v0_5）、512 ビット", f"{sign} {e}", 8, R448 / f"{sign}__eps_{e}", N8_STEPS, {"2x2x2": w2}))

    rows, lines, missing = [], [], []
    lines.append(f"空間の外にある二乗和の割合（log10）。保存した桁を全部使った読出し（読出しの精度 {PREC_READ} ビット）。")
    last = None
    for group, label, n, d, steps, spaces in jobs:
        if not (d / "states").exists():
            missing.append(f"{group} / {label}")
            continue
        if group != last:
            lines.append("")
            lines.append(f"[{group}]")
            last = group
        for name, sp in spaces.items():
            vals = []
            for s in steps:
                p = state_at(d, s)
                if p is None:
                    continue
                x = share_outside(read_entries(p), n, sp)
                vals.append((s, fmt(x)))
                rows.append((group, label, name, s, fmt(x)))
            lines.append(f"  {label:28s} {name} の外: " + "  ".join(f"s={s}: {v}" for s, v in vals))
        print(group, label, flush=True)
    if missing:
        lines.append("")
        lines.append("状態ファイルが無くて読まなかった走行: " + "; ".join(missing))
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("group\trun\tspace\ts\tlog10_share_outside\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    with open(str(OUT) + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
