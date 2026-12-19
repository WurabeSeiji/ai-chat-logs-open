#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：遅い流れ dA/ds = J Q(A) で、種の符号を反転した出発点（(1 − ε) 倍の種）から解く。同じ道筋を逆向きにたどるか、発散と向きの変わる点はどこか。m = 3（N = 8）。2026-12-19

前段: analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_…_20261219.py の build（J、19 方向の基底 E、2 次の係数 B）をそのまま使う。
式の性質: 右辺は A の 2 次の同次式なので、A(s) が解なら −A(−s) も解。出発点 −A(0) から s を進めた解は、+A(0) から s を戻した解の符号を変えたもの。
計算:
  1. 出発点 ±J v（v：隣 3 マス同じ (1,1,1)、比 (1, 1/2, 1/4)）から、s を正の向きに解く。発散（|A| の最大 > 1e6）の s、
     マス (2,3,4) の類 (2,3,2) の成分の向きが変わる s と値。歩に直すと 2 s / ε。
  2. +J v から s を負の向きに同じ長さだけ解き、−A(−s) と、−J v から正の向きに解いた解の差の最大を書く（式の性質の数値での確認）。
  割り算は換算だけ。乱数は使わない。
出力: results/<このファイル名>.txt、_flow_<向き>.tsv
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import numpy as np
from scipy.integrate import solve_ivp

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("slow", HERE / "analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_of_the_two_step_map_on_the_19_unchanged_directions_predicted_beat_period_and_blow_up_for_m_3_31_255_20261219.py")
SLOW = importlib.util.module_from_spec(spec); spec.loader.exec_module(SLOW)
OUT = HERE / "results" / pathlib.Path(__file__).stem
WATCH = [(2, 3, 2), (2, 2, 2), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2)]
S_MAX = 6000.0


def solve(B, a0, s_end):
    big = lambda s, a: np.abs(a).max() - 1e6
    big.terminal = True
    return solve_ivp(lambda s, a: np.einsum("kij,i,j->k", B, a, a), (0, s_end), a0, method="DOP853", rtol=1e-11, atol=1e-16, events=big, dense_output=True, max_step=abs(s_end) / 24000)


def main():
    J, E, B, rank = SLOW.build(3)
    txt = [f"m = 3 (N = 8), rank of J = {rank}"]
    for name, v3 in (("equal_1_1_1", (1.0, 1.0, 1.0)), ("ratio_1_half_quarter", (1.0, 0.5, 0.25))):
        v = np.zeros(63)
        for cell, val in zip(((1, 0, 0), (0, 1, 0), (0, 0, 1)), v3):
            v[SLOW.POS[cell]] = val
        a_plus = E.T @ (J @ v)
        for sign, a0 in (("plus", a_plus), ("minus", -a_plus)):
            sol = solve(B, a0, S_MAX)
            s_end = sol.t[-1]
            ss = np.linspace(0, s_end, 48001)
            A = E @ sol.sol(ss)
            w = A[SLOW.POS[(2, 3, 2)]]
            turn = [n for n in range(1, len(ss) - 1) if (w[n] - w[n - 1]) * (w[n + 1] - w[n]) < 0]
            how = f"blow-up at s* = {s_end:.4f} (step {2 * s_end:.3f}/eps; eps = 1/16: {32 * s_end:.1f})" if sol.status == 1 else f"no blow-up up to s = {s_end:.1f} (step {2 * s_end:.0f}/eps); max |A| at the end = {np.abs(A[:, -1]).max():.6e}"
            txt.append(f"seed direction {name}, sign {sign}: {how}")
            txt.append("    class (2,3,2): turning points (s, step for eps = 1/16, value x eps(1/16)): " + ", ".join(f"({ss[n]:.3f}, {32 * ss[n]:.0f}, {w[n] / 16:.4e})" for n in turn[:6]))
            txt.append("    class (2,3,2) value x (1/16) at steps (eps = 1/16) 0, 1000, 2000, 4000, 8000, 16000, 32000, 40000: " + "  ".join(f"{np.interp(t / 32, ss, w) / 16:.4e}" if t / 32 <= s_end else "-" for t in (0, 1000, 2000, 4000, 8000, 16000, 32000, 40000)))
            txt.append("    max |A| x (1/16) at the same steps: " + "  ".join(f"{np.interp(t / 32, ss, np.abs(A).max(axis=0)) / 16:.4e}" if t / 32 <= s_end else "-" for t in (0, 1000, 2000, 4000, 8000, 16000, 32000, 40000)))
            with open(str(OUT) + f"_flow_{name}_{sign}.tsv", "w", encoding="utf-8") as f:
                f.write("s\t" + "\t".join("A" + "".join(map(str, c)) for c in WATCH) + "\tmax_abs_A\n")
                for n in range(0, len(ss), 48):
                    f.write(f"{ss[n]:.6f}\t" + "\t".join(f"{A[SLOW.POS[c], n]:.10e}" for c in WATCH) + f"\t{np.abs(A[:, n]).max():.6e}\n")
            if sign == "minus":
                back = solve(B, a_plus, -min(s_end, 2000.0))     # +J v から s を負の向きに。発散の手前 9 割までで比べる（発散点では値が無限に大きくなるので）
                sb = np.linspace(0, 0.9 * back.t[-1], 2001)
                diff = np.abs(-back.sol(sb) - sol.sol(-sb)).max()
                scale = np.abs(sol.sol(-sb)).max()
                txt.append(f"    check of the property: backward solution from +J v ends at s = {back.t[-1]:.4f} (status {back.status}); largest |(-A_plus(-s)) - A_minus(s)| for s up to {-0.9 * back.t[-1]:.1f} = {diff:.3e}  (largest |A_minus| there {scale:.3e})")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
