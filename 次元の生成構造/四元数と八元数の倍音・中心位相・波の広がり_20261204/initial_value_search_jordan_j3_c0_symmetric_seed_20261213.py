#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""初期値探索：J_3(K) のトレース 0 部分 c0（結晶）を土台に、向きを選ばない種（単位元の成分）を足す（2026-12-13）。

土台：c0（c のトレース 0 部分）。Tri(c0) = λ c0。
種 A：自己同型群で変わらない 4 成分。eee（単位元 3 つの積）と、e⊗Π（単位元と、残りの内積。脚 1, 2, 3）。
      状態は 5 個（eee、e⊗Π 脚1、脚2、脚3、c0）の空間に厳密に閉じる（initial_value_search_jordan_j3_no_seed_20261213.py
      が 125 通りの Tri3 を全成分で誤差 0 で確かめ、係数 Γ を results/…json に有理数で保存している）。
      このスクリプトはその Γ を読み、5 変数の 3 次の写像として Tri を進める。Tri は変えていない。正規化・割り算・乱数なし。

計算：
  L. c0 での線形化（厳密な有理数）。J = dTri/dy を c0 で作り、J/λ（背景に対する 1 歩の倍率）を出す。
     背景は 1 歩で λ c³ 倍、ずれは c² J 倍なので、ずれ/背景 の比は 1 歩で J/λ 倍になる。
     c0 自身の方向の 3 は全体の大きさの変化で、形のずれではない。
  S. 種を足して進める。y = (種, 1)（最後が c0 の係数）。種の向き 5 通り × 大きさ 7 通り × 符号 2 通り。
     多倍長（mpmath）で 2 通りの精度。止める条件は下の STOP を見よ。
読出し（比を作るのは読出しだけ）：各成分の 2 乗ノルムの割合 w。

使い方：python3 initial_value_search_jordan_j3_c0_symmetric_seed_20261213.py
        python3 initial_value_search_jordan_j3_c0_symmetric_seed_20261213.py --leg2-trajectory   # 追加：脚 2 だけの種の途中経過
出力：results/initial_value_search_jordan_j3_c0_symmetric_seed_20261213.txt、.json、_runs.tsv、_leg2_trajectory.tsv
"""
import itertools
import json
import pathlib
import sys
import time
from fractions import Fraction

import mpmath
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
RESDIR = HERE / "results"
SRC = RESDIR / "initial_value_search_jordan_j3_no_seed_20261213.json"
STEM = "initial_value_search_jordan_j3_c0_symmetric_seed_20261213"
PRECS = (512, 2048)
MAX_STEPS = 3000
TINY = mpmath.mpf(10) ** -60          # STOP：c0 以外の割合がこれ未満（種が消えた）か、c0 でない 1 成分以外の割合がこれ未満（1 成分に崩れた）
NAMES = ("eee", "ePi1", "ePi2", "ePi3", "c0")
SEEDS = {                              # y の最初の 4 成分（ε を掛ける）
    "eee": (1, 0, 0, 0),
    "ePi_3legs": (0, 1, 1, 1),
    "c_direction": (Fraction(1, 9), Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)),   # c0 + ε(c − c0)：単位元の重さ ε
    "ePi_leg2": (0, 0, 1, 0),
    "ePi_leg1": (0, 1, 0, 0),
}
EPS = [Fraction(1), Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000), Fraction(1, 10 ** 4), Fraction(1, 10 ** 5),
       Fraction(1, 10 ** 6)]
LINES = []
RES = {}


def log(s=""):
    print(s, flush=True)
    LINES.append(s)


def load_gamma(entry):
    G = [[[[Fraction(0)] * 5 for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for key, vals in entry["gamma"].items():
        a, b, c = (int(ch) for ch in key)
        G[a][b][c] = [Fraction(v) for v in vals]
    return G


def step_x(G, x):
    zero = x[4] * 0
    out = [zero] * 5
    for a, b, c in itertools.product(range(5), repeat=3):
        if x[a] == 0 or x[b] == 0 or x[c] == 0:
            continue
        m = x[a] * x[b] * x[c]
        g = G[a][b][c]
        for k in range(5):
            if g[k] != 0:
                out[k] = out[k] + g[k] * m
    return out


def x_to_y(x):
    return [x[0] + (x[1] + x[2] + x[3]) / 3 + 4 * x[4] / 9, x[1] + 4 * x[4] / 3, x[2] + 4 * x[4] / 3,
            x[3] + 4 * x[4] / 3, 4 * x[4]]


def y_to_x(y):
    return [y[0] - (y[1] + y[2] + y[3]) / 3 + 2 * y[4] / 9, y[1] - y[4] / 3, y[2] - y[4] / 3, y[3] - y[4] / 3, y[4] / 4]


def step_y(G, y):
    return x_to_y(step_x(G, y_to_x(y)))


def linearize(G, name, lam_expected):
    one, zero = Fraction(1), Fraction(0)
    y0 = [zero, zero, zero, zero, one]
    Fy = step_y(G, y0)
    lam = Fy[4]
    assert Fy[:4] == [zero] * 4, "c0 is not a fixed direction"
    # 3 次の同次式なので、ヤコビ行列は対称化した 3 重線形の式から厳密に出る：J e_m = F(y0+e_m) の 1 次の項
    # F(y0 + t e_m) = F0 + t J_m + t² Q_m + t³ C_m。t = 1, −1, 2 の 3 点から J_m を厳密に取り出す。
    J = [[zero] * 5 for _ in range(5)]
    for m in range(5):
        def F(t):
            y = list(y0)
            y[m] = y[m] + t
            return step_y(G, y)
        f1, fm1, f2 = F(Fraction(1)), F(Fraction(-1)), F(Fraction(2))
        for k in range(5):
            a1 = f1[k] - Fy[k]            # J + Q + C
            a2 = fm1[k] - Fy[k]           # −J + Q − C
            a3 = f2[k] - Fy[k]            # 2J + 4Q + 8C
            Q = (a1 + a2) / 2
            JC = (a1 - a2) / 2            # J + C
            C = (a3 - 4 * Q - 2 * JC) / 6
            J[k][m] = JC - C
    R = [[J[k][m] / lam for m in range(5)] for k in range(5)]
    log(f"  Tri(c0) = {lam} c0（今朝の検算の値 {lam_expected}）")
    log("  背景に対する 1 歩の倍率の行列 J/λ（行・列は eee、e⊗Π 脚1、脚2、脚3、c0）：")
    for k in range(5):
        log("    " + "  ".join(f"{str(R[k][m]):>10s}" for m in range(5)))
    ev = np.linalg.eigvals(np.array([[float(v) for v in row] for row in R]))
    ev = sorted(ev, key=lambda z: -abs(z))
    log("  固有値（倍精度）：" + "、".join(f"{z.real:+.10f}" + (f"{z.imag:+.10f}i" if abs(z.imag) > 1e-12 else "") for z in ev))
    grow = [z for z in ev if abs(abs(z) - 3) > 1e-9 and abs(z) > 1 + 1e-12]
    log(f"  大きさ全体の方向（3）を除いて、絶対値が 1 を超える固有値：{len(grow)} 個")
    return lam, R, ev


def run_seed(G, norm2, seed, eps, prec, sample=None):
    mpmath.mp.prec = prec
    Gm = [[[[mpmath.mpf(v.numerator) / v.denominator if v != 0 else 0 for v in G[a][b][c]] for c in range(5)]
           for b in range(5)] for a in range(5)]
    nm = [mpmath.mpf(v.numerator) / v.denominator for v in norm2]
    y = []
    for s in seed:
        v = Fraction(s) * eps
        y.append(mpmath.mpf(v.numerator) / v.denominator)
    y.append(mpmath.mpf(1))
    first_half = None
    w0 = None
    for tau in range(MAX_STEPS + 1):
        w = [nm[k] * y[k] * y[k] for k in range(5)]
        tot = sum(w)
        if tot == 0:
            return {"end": "all_zero", "tau_end": tau, "first_tau_c0_below_half": first_half, "w_start": w0, "w_end": None}
        w = [v / tot for v in w]
        if tau == 0:
            w0 = [float(v) for v in w]
        if sample is not None and tau in sample:
            sample[tau] = [mpmath.nstr(v, 12) for v in w]
        if first_half is None and w[4] < 0.5:
            first_half = tau
        kmax = max(range(5), key=lambda k: w[k])
        if 1 - w[4] < TINY:
            end = "seed_gone_c0_remains"
            break
        if kmax != 4 and 1 - w[kmax] < TINY:
            end = "collapsed_to_" + NAMES[kmax]
            break
        if tau == MAX_STEPS:
            end = "undecided_at_max_steps"
            break
        y = step_y(Gm, y)
    return {"end": end, "tau_end": tau, "first_tau_c0_below_half": first_half, "w_start": w0,
            "w_end": [float(v) for v in w], "signs_end": "".join('+' if v > 0 else '-' if v < 0 else '0' for v in y),
            "one_minus_w_c0_end": mpmath.nstr(1 - w[4], 6)}


def leg2_trajectory():
    """追加（--leg2-trajectory）：脚 2 だけの種（ε = 1/100）で、各成分の割合を決まった τ で書き出す。"""
    src = json.loads(SRC.read_text())
    taus = [0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 3000]
    lines = ["algebra\tprec\ttau\tw_eee\tw_ePi_leg1\tw_ePi_leg2\tw_ePi_leg3\tw_c0\ttau_times_w_c0"]
    for name in ("J3(R)", "J3(C)", "J3(H)", "J3(O)"):
        entry = src[name]
        n = entry["n"]
        G = load_gamma(entry)
        norm2 = [Fraction(27), Fraction(3 * (n - 1)), Fraction(3 * (n - 1)), Fraction(3 * (n - 1)), Fraction(entry["c0_norm2"])]
        for prec in PRECS:
            sample = {t: None for t in taus}
            run_seed(G, norm2, SEEDS["ePi_leg2"], Fraction(1, 100), prec, sample)
            for t in taus:
                if sample[t] is not None:
                    lines.append(f"{name}\t{prec}\t{t}\t" + "\t".join(sample[t]) + f"\t{t * float(sample[t][4]):.9f}")
    (RESDIR / f"{STEM}_leg2_trajectory.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def main():
    if "--leg2-trajectory" in sys.argv:
        leg2_trajectory()
        return
    t0 = time.time()
    src = json.loads(SRC.read_text())
    log(f"# {STEM}.py の出力")
    log(f"# Γ の出どころ：results/{SRC.name}。PRECS = {PRECS}、MAX_STEPS = {MAX_STEPS}、止める閾値 1e-60")
    log()
    rows = []
    lam_expected = {"J3(R)": "-1/8", "J3(C)": "-1/4", "J3(H)": "-1/2", "J3(O)": "-1"}
    for name in ("J3(R)", "J3(C)", "J3(H)", "J3(O)"):
        entry = src[name]
        n = entry["n"]
        G = load_gamma(entry)
        norm2 = [Fraction(27), Fraction(3 * (n - 1)), Fraction(3 * (n - 1)), Fraction(3 * (n - 1)), Fraction(entry["c0_norm2"])]
        log(f"[{name}] 次元 {n}（c0 は {n - 1} 次元）")
        lam, R, ev = linearize(G, name, lam_expected[name])
        out = {"lambda": str(lam), "relative_jacobian": [[str(v) for v in row] for row in R],
               "eigenvalues": [[float(z.real), float(z.imag)] for z in ev], "runs": []}
        log("  種を足した走行（表の値：c0 の割合が 0.5 を切った最初の τ → 終わり方と終わった τ。2 通りの精度で同じなら 1 つだけ書く）")
        for sname, seed in SEEDS.items():
            for sign in (1, -1):
                cells = []
                for eps in EPS:
                    rr = [run_seed(G, norm2, seed, sign * eps, p) for p in PRECS]
                    same = (rr[0]["end"], rr[0]["tau_end"], rr[0]["first_tau_c0_below_half"]) == \
                           (rr[1]["end"], rr[1]["tau_end"], rr[1]["first_tau_c0_below_half"])
                    r = rr[1]
                    out["runs"].append({"seed": sname, "eps": str(sign * eps), "same_in_both_precisions": same,
                                        "low_precision": rr[0], "high_precision": rr[1]})
                    rows.append((name, sname, str(sign * eps), r["end"], r["tau_end"], r["first_tau_c0_below_half"], same,
                                 r["w_start"], r["w_end"], r.get("signs_end"), r.get("one_minus_w_c0_end")))
                    short = {"seed_gone_c0_remains": "種が消える", "undecided_at_max_steps": "未決着", "all_zero": "全部 0"}.get(
                        r["end"], r["end"].replace("collapsed_to_", "→"))
                    cells.append(f"{r['first_tau_c0_below_half']}/{short}@{r['tau_end']}" + ("" if same else "(精度で差)"))
                log(f"    {sname:12s} {'+' if sign > 0 else '-'}ε：" + "  ".join(f"ε={str(e)}: {c}" for e, c in zip(EPS, cells)))
        RES[name] = out
        log()
    with open(RESDIR / f"{STEM}_runs.tsv", "w") as f:
        f.write("algebra\tseed\teps\tend\ttau_end\tfirst_tau_c0_below_half\tsame_in_both_precisions\tw_start\tw_end\tsigns_end\tone_minus_w_c0_end\n")
        for r in rows:
            f.write("\t".join(str(v) for v in r) + "\n")
    log(f"所要 {time.time() - t0:.1f} 秒")
    (RESDIR / f"{STEM}.txt").write_text("\n".join(LINES) + "\n")
    (RESDIR / f"{STEM}.json").write_text(json.dumps(RES, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
