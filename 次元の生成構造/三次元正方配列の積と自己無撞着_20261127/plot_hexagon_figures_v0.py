#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文の図（英語版・日本語版）。乱数なし。数値はすべて実験プログラムと同じ写像で計算し直すか、
results/ の出力を読み込む。

図 1：φ → O8 の大円（V5）。角度ごとの行き先と、そこに着くまでのステップ数（倍精度、0.1 度刻み）。
図 2：O8 の 1 マスの欠陥。(a) 軌道からのずれ r(n)（倍精度、64 成分の写像、n ≤ 3.2e5）
      (b) 対称性を崩す摂動 η = 1e-20 と対称な計算との隔たり（40 桁、results/hexagon_exp2c_... を読む）。
図 3：Λ³ の中の su(3) テンソルの近くからの出発。λ(n) = <Tri U_n, U_n> の推移（倍精度、300 ステップ）。
図 5：Sym²(g) の成分の乗数 μ = 3 − C2/h∨（35 の単純リー代数、results/cmp_ops_sym2_vogel_all_simple_v0.txt を読む）と、
      反ヤコビ平坦族 (N, k) = (F_2m+1, F_2m) の固有値 λ = (N − k)/(2k²(k + 3N))（厳密な有理数）。
図 4：54 次元の結晶の近くからの κ 結合の流れ。(a) 行き先の λ、(b) 半径 0.1 の球を出るまでのステップ数
      （results/hexagon_exp6b_... を読む）。
出力：results/fig_hexagon_{1..6}_{en,ja}.png（番号は本文の図の番号。図 1 は主張と反証の一覧パネル）と results/plot_hexagon_figures_v0.txt（図のもとの数値）
"""
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import hexagon_exp2_o8_defect_window_v0 as e2
import hexagon_exp3_v5_window_v0 as e3
import hexagon_exp4b_su3_window_v0 as e4b

plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False
plt.rcParams["axes.grid"] = True
plt.rcParams["grid.color"] = "#e3e3e3"
plt.rcParams["grid.linewidth"] = 0.6

C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
INK, INK2 = "#191919", "#666666"
TH_STAR = 49.18259671738


def L(lang, en, ja):
    return en if lang == "en" else ja


def fig1(lang, data):
    th, cls, steps = data
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    for name, col, lab in (("captured", C[0], L(lang, "captured by the period-2 orbit of $O_8$", "$O_8$ の周期 2 軌道に捕まる")),
                           ("e000", C[1], L(lang, "goes to $e_{000}$", "$e_{000}$ へ行く"))):
        m = cls == name
        ax.scatter(th[m], steps[m], s=9, color=col, label=lab, linewidths=0)
    for s in (-1, 1):
        ax.axvline(s * TH_STAR, color=INK2, lw=1, ls="--")
    ax.text(TH_STAR + 1.5, 60, r"$\theta^*\approx49.1826^\circ$", color=INK, fontsize=9)
    ax.set_yscale("log")
    ax.set_xlabel(L(lang, r"angle $\theta$ on the great circle from $\varphi$ toward $O_8$ (degrees)",
                    r"$\varphi$ から $O_8$ へ向かう大円上の角度 $\theta$（度）"))
    ax.set_ylabel(L(lang, "steps until classified", "分類されるまでのステップ数"))
    ax.legend(frameon=False, fontsize=8, loc="upper center")
    fig.tight_layout()
    return fig


def data1():
    d = e3.Dyn("f64")
    th = np.round(np.arange(-89.9, 89.95, 0.1), 1)
    th = th[np.abs(th) > 1e-9]
    cls, steps = [], []
    for t in th:
        c, n = d.classify(float(t), nmax=5000)
        cls.append(c)
        steps.append(n)
    return th, np.array(cls), np.array(steps)


def data2():
    d64 = e2.Dyn(np.float64)
    s64 = e2.Sparse64("f64")
    runs = []
    spec = [((1, 2, 3), 1e-3, "imag (1,2,3), rel +1, $\\varepsilon=10^{-3}$"),
            ((1, 2, 3), 0.1, "imag (1,2,3), rel +1, $\\varepsilon=0.1$"),
            ((0, 0, 0), 0.1, "000, rel +1, $\\varepsilon=0.1$"),
            ((0, 0, 0), 0.18, "000, rel +1, $\\varepsilon=0.18$")]
    for cell, eps, lab in spec:
        s = int(e2.O_INT[cell])
        x = s64.start(cell, s, eps)
        ns, rs = [], []
        for n in range(1, 320001):
            x = s64.F(x)
            if n % 1000 == 0 or n in (1, 10, 100):
                ns.append(n)
                rs.append(d64.orbit_residual(s64.full(x)))
        runs.append((lab, np.array(ns), np.array(rs)))
    txt = open("results/hexagon_exp2c_symmetry_protection_v0.txt", encoding="utf-8").read()
    sep = [(int(a), float(b)) for a, b in re.findall(r"n =\s+(\d+): \|x_eta - x_0\| = ([0-9.e+-]+)", txt)]
    return runs, sep


def fig2(lang, data):
    runs, sep = data
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    ax = axs[0]
    for (lab, ns, rs), col in zip(runs, C):
        ax.plot(ns, rs, color=col, lw=1.6, label=lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(L(lang, "step $n$", "ステップ $n$"))
    ax.set_ylabel(L(lang, "distance $r(U_n)$ from the $O_8$ orbit", "$O_8$ の軌道からのずれ $r(U_n)$"))
    ax.set_title(L(lang, "(a) float64, 64-component map", "(a) 倍精度、64 成分の写像"), fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=7.5)
    ax = axs[1]
    n = np.array([a for a, _ in sep], float)
    v = np.array([b for _, b in sep])
    ax.plot(n, v, "o", color=C[0], ms=5, label=L(lang, "40 digits, $\\eta=10^{-20}$", "40 桁、$\\eta=10^{-20}$"))
    g = 1.0003396
    ax.plot(n, v[-1] * g ** (n - n[-1]), color=INK2, lw=1, ls="--", label=L(lang, "$g^n$, $g=1.0003396$", "$g^n$、$g=1.0003396$"))
    ax.set_yscale("log")
    ax.set_xticks([0, 10000, 20000, 30000, 40000])
    ax.set_xlabel(L(lang, "step $n$", "ステップ $n$"))
    ax.set_ylabel(L(lang, "$|x_\\eta(n)-x_0(n)|$", "$|x_\\eta(n)-x_0(n)|$"))
    ax.set_title(L(lang, "(b) growth of a symmetry-breaking perturbation ($\\varepsilon=0.1$)",
                   "(b) 対称性を崩す摂動の成長（$\\varepsilon=0.1$）"), fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    return fig


def data3():
    f = e4b.su3_f()
    fh = f / np.linalg.norm(f)
    out = []
    for c2, rname in ((8.0, "27"), (3.0, "8")):
        v = e4b.direction(f, c2)
        for deg in (1, 10, 45):
            U = e4b.start(fh, v, deg)
            U = U / np.linalg.norm(U)
            lam = []
            for _ in range(301):
                lam.append(float(np.vdot(e4b.tri(U), U)))
                U = e4b.F(U)
            out.append((rname, deg, np.array(lam)))
    return out


def fig3(lang, data):
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, rname in zip(axs, ("27", "8")):
        for (r, deg, lam), col in zip([d for d in data if d[0] == rname], C):
            ax.plot(np.arange(len(lam)), lam, color=col, lw=1.6, label=f"$\\theta={deg}^\\circ$")
        for y, lab in ((-1 / 16, "su(3): $-1/16$"), (-1 / 6, "su(2): $-1/6$")):
            ax.axhline(y, color=INK2, lw=0.8, ls="--")
            ax.text(40, y + 0.004, lab, ha="right", fontsize=8, color=INK)
        ax.set_xlim(-1, 40)
        ax.set_xlabel(L(lang, "step $n$", "ステップ $n$"))
        ax.set_title(L(lang, f"direction $R=\\mathbf{{{rname}}}$", f"向き $R=\\mathbf{{{rname}}}$"), fontsize=10, loc="left")
        ax.legend(frameon=False, fontsize=8, loc="center right")
    axs[0].set_ylabel("$\\lambda(n)=\\langle \\mathrm{Tri}\\,U_n, U_n\\rangle$")
    fig.tight_layout()
    return fig


def data4():
    txt = open("results/hexagon_exp6b_54d_kappa_endpoints_v0.txt", encoding="utf-8").read()
    rows = []
    kap = None
    for line in txt.splitlines():
        m = re.match(r"kappa = ([0-9.]+)", line)
        if m:
            kap = float(m.group(1))
            continue
        m = re.match(r"\s+(\S+)\s+dwell\s+(\S+)\s+end lambda ([+-][0-9.]+)", line)
        if m and kap is not None:
            rows.append((kap, m.group(1), int(m.group(2)), float(m.group(3))))
    return rows


def fig4(lang, rows):
    names = ["gen(1e-06)", "gen(0.001)", "gen(0.1)", "copy1(+1e-3)", "copy1(-1e-3)"]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    off = {nm: (i - 2) * 0.006 for i, nm in enumerate(names)}
    for nm, col, mk in zip(names, C, "osD^v"):
        pts = [(k, lam, dw) for k, n, dw, lam in rows if n == nm]
        k = np.array([p[0] for p in pts])
        axs[0].plot(k + off[nm], [p[1] for p in pts], mk, color=col, ms=6, label=nm, mec="white", mew=0.8)
        axs[1].plot(k, [p[2] for p in pts], "-" + mk, color=col, ms=5, lw=1.4, label=nm, mec="white", mew=0.8)
    for y, lab in ((1 / 14, "$\\varphi$: 1/14"), (0.045291573, L(lang, "two-copy: 0.0453", "2 複製: 0.0453")),
                   (1 / 162, L(lang, "54-dim: 1/162", "54 次元: 1/162")), (-1 / 6, "su(2): $-1/6$")):
        axs[0].axhline(y, color=INK2, lw=0.7, ls="--")
        axs[0].text(0.08, y + 0.006, lab, fontsize=7.5, color=INK)
    for ax in axs:
        ax.axvline(0.75, color=INK2, lw=1, ls=":")
        ax.set_xlabel("$\\kappa$")
    axs[0].text(0.755, -0.12, "$\\kappa=3/4$", fontsize=8, color=INK)
    axs[0].set_ylabel(L(lang, "endpoint $\\lambda$", "行き先の $\\lambda$"))
    axs[0].set_title(L(lang, "(a) endpoint", "(a) 行き先"), fontsize=10, loc="left")
    axs[1].set_yscale("log")
    axs[1].set_ylabel(L(lang, "steps to leave the 0.1-ball around $U^*$", "$U^*$ の半径 0.1 の球を出るまでのステップ数"))
    axs[1].set_title(L(lang, "(b) dwell time near the saddle", "(b) 鞍点の近くにとどまる時間"), fontsize=10, loc="left")
    axs[1].legend(frameon=False, fontsize=7.5, ncol=2)
    fig.tight_layout()
    return fig


def data5():
    from fractions import Fraction
    txt = open("results/cmp_ops_sym2_vogel_all_simple_v0.txt", encoding="utf-8").read().splitlines()
    pts = []
    cur = None
    for line in txt:
        m = re.match(r"^(\S+)\s+rank\s+\d+\s+dim g =\s+\d+\s+h∨ =\s+(\d+)", line)
        if m:
            cur = (m.group(1), int(m.group(2)))
            continue
        m = re.match(r"^\s+λ = \([^)]*\)\s+mult \d+\s+dim\s+(\d+)\s+C2 =\s+\S+\s+μ = 3 − C2/h∨ =\s+(\S+)\s+(.*)$", line)
        if m and cur and m.group(1) != "1":
            pts.append((cur[0], cur[1], float(Fraction(m.group(2))), "Cartan" in m.group(3)))
    fib = []
    a, b = 1, 1
    seq = [1, 1]
    while len(seq) < 16:
        seq.append(seq[-1] + seq[-2])
    for m_ in range(1, 6):
        N, k = seq[2 * m_], seq[2 * m_ - 1]
        fib.append((N, k, Fraction(N - k, 2 * k * k * (k + 3 * N))))
    return pts, fib


def fig5(lang, data):
    pts, fib = data
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9))
    ax = axs[0]
    for cart, col, mk, lab in ((False, C[1], "s", L(lang, "components other than $\\mathbf{1}$ and $2\\theta$", "$\\mathbf{1}$ と $2\\theta$ 以外の成分")),
                               (True, C[0], "o", L(lang, "Cartan square $2\\theta$", "カルタン二乗 $2\\theta$"))):
        xs = [h for _, h, mu, c in pts if c == cart]
        ys = [mu for _, h, mu, c in pts if c == cart]
        ax.plot(xs, ys, mk, color=col, ms=5, mec="white", mew=0.6, label=lab, ls="none")
    ax.axhline(1, color=INK2, lw=1, ls="--")
    ax.text(30, 1.04, "$\\mu=1$", ha="right", fontsize=8, color=INK)
    ax.annotate("su(2): $\\mu=0$", xy=(2, 0), xytext=(3.5, 0.15), fontsize=8, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
    ax.set_xscale("log")
    ax.set_xticks([2, 3, 4, 6, 9, 12, 18, 30])
    ax.set_xticklabels(["2", "3", "4", "6", "9", "12", "18", "30"])
    ax.set_xlabel(L(lang, "dual Coxeter number $h^\\vee$", "双対コクセター数 $h^\\vee$"))
    ax.set_ylabel("$\\mu=3-C_2/h^\\vee$")
    ax.set_title(L(lang, "(a) $\\mathrm{Sym}^2\\mathfrak{g}$, 35 simple Lie algebras", "(a) $\\mathrm{Sym}^2\\mathfrak{g}$、35 の単純リー代数"), fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right", bbox_to_anchor=(1.0, 0.1))
    ax = axs[1]
    xs = list(range(1, len(fib) + 1))
    ax.plot(xs, [float(l) for _, _, l in fib], "-o", color=C[2], lw=1.6, ms=6, mec="white", mew=0.8)
    for x, (N, k, l) in zip(xs, fib):
        ax.text(x + 0.08, float(l) * 1.25, f"$(N,k)=({N},{k})$\n$\\lambda={l}$", fontsize=7.5, color=INK)
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"su({N + k})" for N, k, _ in fib])
    ax.set_xlim(0.6, len(fib) + 0.9)
    ax.set_ylim(1e-5, 0.6)
    ax.set_xlabel(L(lang, "parent algebra su($N+k$)", "親の代数 su($N+k$)"))
    ax.set_ylabel(L(lang, "eigenvalue $\\lambda$ of the flat crystal", "平坦結晶の固有値 $\\lambda$"))
    ax.set_title(L(lang, "(b) Fibonacci flat crystals", "(b) フィボナッチ平坦結晶"), fontsize=10, loc="left")
    fig.tight_layout()
    return fig


def dump(d1, d2, d3):
    """図 2・3・5 のもとになった数値を results/plot_hexagon_figures_v0.txt に書き出す（本文で引用する数の根拠）。"""
    import collections
    th, cls, steps = d1
    L_ = ["plot_hexagon_figures_v0: data behind Figures 2, 3 and 5 (double precision)", "",
          f"Figure 3 (great circle, 0.1-degree grid): {len(th)} angles; endpoints {dict(collections.Counter(cls.tolist()))}"]
    cap = th[cls == "captured"]
    e0 = th[cls == "e000"]
    L_.append(f"   captured for |theta| in [{np.abs(cap).min():.1f}, {np.abs(cap).max():.1f}] deg; e000 for |theta| in [{np.abs(e0).min():.1f}, {np.abs(e0).max():.1f}] deg")
    L_.append(f"   angles with 1 step to capture: {sorted(set(np.round(np.abs(th[(cls == 'captured') & (steps == 1)]), 1).tolist()))}")
    L_.append(f"   max steps to capture {steps[cls == 'captured'].max()} at |theta| = {np.abs(th[cls == 'captured'][np.argmax(steps[cls == 'captured'])]):.1f} deg;"
              f" max steps to e000 {steps[cls == 'e000'].max()} at |theta| = {np.abs(th[cls == 'e000'][np.argmax(steps[cls == 'e000'])]):.1f} deg")
    L_.append("   all angles: " + " ".join(f"{t:+.1f}:{c[0]}{n}" for t, c, n in zip(th, cls, steps)))
    L_.append("")
    runs, sep = d2
    L_.append("Figure 2(a) (r(U_n), 64-component map):")
    for lab, ns, rs in runs:
        pick = [i for i, n in enumerate(ns) if n in (1, 10, 100, 1000, 10000, 100000, 320000)]
        L_.append(f"   {lab}: " + ", ".join(f"n={ns[i]}: {rs[i]:.3e}" for i in pick))
    L_.append("")
    L_.append("Figure 5 (lambda(n) for the su(3) starts):")
    for rname, deg, lam in d3:
        first = next((n for n, v in enumerate(lam) if abs(v + 1 / 6) < 1e-6), None)
        L_.append(f"   R = {rname}, theta = {deg} deg: lambda(0) = {lam[0]:+.6f}, lambda(10) = {lam[10]:+.6f}, lambda(40) = {lam[40]:+.6f};"
                  f" first n with |lambda + 1/6| < 1e-6: {first}")
    open("results/plot_hexagon_figures_v0.txt", "w", encoding="utf-8").write("\n".join(L_) + "\n")


# ---------------------------------------------------------------- overview panel (Figure 1)
STATUS = {
    "proof": ("#1f6f3f", "proof", "証明"),
    "exact": ("#2e8b57", "exact computation", "厳密計算"),
    "exh": ("#5aa469", "exhaustive", "全数"),
    "meas": ("#0b6e99", "measured, high precision", "高精度で測定"),
    "int": ("#257de0", "interval, two precisions", "2 精度の区間"),
    "num": ("#6c8ebf", "numerical", "数値計算"),
    "rnum": ("#3f6fb0", "repr. theory + numerical", "表現論＋数値"),
    "pnum": ("#2a7a52", "proof + numerical check", "証明＋数値確認"),
    "obs": ("#c98a00", "observation (numerical)", "観察（数値）"),
    "cond": ("#9b9b9b", "conditional", "条件付き"),
}
MAIN = [
    ("pnum", "attraction requires an irreducible triplet: 54-dim attracts iff the copy symmetry is irreducible (A4, SO(3), U(3); not S3)",
     "引き込みは既約な三重項を要求：複製の対称性が既約のときだけ 54 次元が引き込む（A4, SO(3), U(3)；S3 は不可）", "§11.5"),
    ("pnum", "joins Lie Casimir data, units of norm 1 in Z[phi] (Fibonacci), octonions / G2",
     "リー代数のカシミール、Z[phi] のノルム 1 の単数（フィボナッチ）、八元数と G2 を接続", "§8, §11.7"),
    ("obs", "seed valleys of phi, su(3), O8, 54-dim: dwell ~ log(1/eps), no bottom in the tested ranges",
     "phi, su(3), O8, 54 次元のシードの谷：滞在は log(1/eps) に比例、試した範囲で底がない", "§11.2"),
    ("obs", "slopes match the unstable multipliers: 3.312 / 3.322, 4.530 / 4.508, 7.661 / 7.600 steps per decade",
     "傾きは不安定な乗数と一致：3.312 / 3.322、4.530 / 4.508、7.661 / 7.600（1 桁あたりのステップ数）", "§11.2"),
    ("exact", "infinitely many m/n valleys at k/N = 1/2, 3/5, 8/13, ... -> 1/phi; g' = -k(N+3k)/(Nk+1)",
     "m/n 型の谷が無数：k/N = 1/2, 3/5, 8/13, ... -> 1/phi；g' = -k(N+3k)/(Nk+1)", "§11.3"),
    ("exact", "kappa opens the valleys one by one: kappa < 3/4, 16/29, 210/401, ... -> (3*sqrt5 - 1)/11",
     "kappa が谷を順に開く：kappa < 3/4, 16/29, 210/401, ... -> (3*sqrt5 - 1)/11", "§11.4"),
]
CLAIMS = [
    ("proof", "Clifford selection: R fixed, C -> 0, H and O exact period 2, cos = (n-2)/n",
     "Clifford 選別：R は固定、C は 0、H と O は厳密に周期 2、cos = (n-2)/n", "§3"),
    ("exh", "216 triangle-loop variants: exactly 10 keep O8 (condition (C)); Tri and S",
     "三角形ループ 216 変種：O8 を保つのはちょうど 10（条件 (C)）；Tri と S", "§4"),
    ("int", "O8 defect window, cells 000 / 101: eps* in [0.17720736, 0.17721047] (rel +1), [0.33889678, 0.33890273] (rel -1)",
     "O8 欠陥の窓（000 / 101）：eps* は [0.17720736, 0.17721047]（rel +1）、[0.33889678, 0.33890273]（rel -1）", "§5.4"),
    ("int", "phi -> O8 circle in V5: tested |theta|<theta* captured; theta* in [49.1825967171568, 49.1825967176451] deg",
     "V5 の大円 phi -> O8：試した |theta|<theta* は捕まる；theta* は [49.1825967171568, 49.1825967176451] 度", "§6.4"),
    ("exact", "centre manifold along the neutral direction at O8: c = 512/21; phi is a saddle (2, 2, -2, 0)",
     "O8 の中立な向きの中心多様体：c = 512/21；phi は鞍点（2, 2, -2, 0）", "§6"),
    ("proof", "only su(2) has no Sym^2 component with C2 < 2h  (all compact simple g)",
     "Sym^2 に C2 < 2h の成分がないのは su(2) だけ（すべてのコンパクト単純 g）", "§7.3"),
    ("cond", "=> su(2) the only crystal without unstable metric deformation (exact for six algebras)",
     "=> 不安定な計量変形をもたない結晶は su(2) だけ（6 代数で厳密、他は条件付き）", "§7.3"),
    ("proof", "flat two-block crystals <=> N^2 - Nk - k^2 = 1 (Fibonacci)",
     "平坦な 2 ブロック結晶 <=> N^2 - Nk - k^2 = 1（フィボナッチ）", "§8"),
]
AGAINST = [
    ("open", "no general proof of mu_R = 3 - C2/h, nor of delta_A f != 0", "mu_R = 3 - C2/h と delta_A f != 0 の一般証明はない", "§7.2"),
    ("open", "saddle index of the 54-dim crystal not counted to the end (>= 120 each side)", "54 次元の鞍の指数は数えきれていない（両側とも 120 以上）", "§11.6"),
    ("open", "other couplings, kappa set inside the system, Fibonacci valleys beyond (5,3)", "他の結合、系の中で決まる kappa、(5,3) より先のフィボナッチの谷", "§13"),
    ("open", "upper window edges of the classes 0aa, aa0, abc; basin of O8 off the great circle", "類 0aa, aa0, abc の窓の上端；大円の外の O8 の引き込み領域", "§5.5, §6.4"),
    ("fixed", "earlier reports and drafts corrected: Ricci comparison, '> 3', Jacobi root, saddle read as counter-evidence",
     "速報と草稿の訂正：Ricci 比較、「3 を超える」、ヤコビ根、鞍を反証と読んだ誤り", "App. B"),
]
AG = {"open": ("#ee7fac", "open / incomplete proof", "未解決・証明不完全"),
      "fixed": ("#6a4ce2", "earlier claim corrected", "速報と草稿の訂正")}


def fig0(lang, _d=None):
    import matplotlib.patches as mp_
    rows = len(MAIN) + len(CLAIMS) + len(AGAINST) + 4
    fig = plt.figure(figsize=(8.6, 0.30 * rows + 0.8))
    ax = fig.add_axes([0.01, 0.01, 0.98, 0.98])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, rows + 1.2)
    ax.axis("off")
    y = rows + 0.6
    ax.text(0.5, y, L(lang, "(a) Main result: symmetry required by the attraction condition at saddle-type singularities",
                      "(a) 主結果：鞍型の特異点で引き込みの条件が対称性を要求する"),
            fontsize=10, fontweight="bold", va="center", color=INK)
    y -= 1.0
    for st, en, ja, sec in MAIN:
        col, le, lj = STATUS[st]
        ax.add_patch(mp_.FancyBboxPatch((0.3, y - 0.38), 17.2, 0.76, boxstyle="round,pad=0.02,rounding_size=0.25",
                                        fc=col, ec="none"))
        ax.text(8.9, y, L(lang, le, lj), ha="center", va="center", fontsize=6.6, color="white", fontweight="bold")
        ax.text(18.3, y, L(lang, en, ja), va="center", fontsize=7.4, color=INK)
        ax.text(99.8, y, sec, va="center", ha="right", fontsize=7, color=INK2)
        y -= 1.0
    y -= 0.3
    ax.text(0.5, y, L(lang, "(b) Supporting results", "(b) 主結果を支える結果"), fontsize=10, fontweight="bold", va="center", color=INK)
    y -= 1.0
    for st, en, ja, sec in CLAIMS:
        col, le, lj = STATUS[st]
        ax.add_patch(mp_.FancyBboxPatch((0.3, y - 0.38), 17.2, 0.76, boxstyle="round,pad=0.02,rounding_size=0.25",
                                        fc=col, ec="none"))
        ax.text(8.9, y, L(lang, le, lj), ha="center", va="center", fontsize=6.6, color="white", fontweight="bold")
        ax.text(18.3, y, L(lang, en, ja), va="center", fontsize=7.4, color=INK)
        ax.text(99.8, y, sec, va="center", ha="right", fontsize=7, color=INK2)
        y -= 1.0
    y -= 0.3
    ax.text(0.5, y, L(lang, "(c) What is not proved, and corrections", "(c) 証明できていないこと、および訂正"),
            fontsize=10, fontweight="bold", va="center", color=INK)
    y -= 1.0
    for st, en, ja, sec in AGAINST:
        col, le, lj = AG[st]
        ax.add_patch(mp_.FancyBboxPatch((0.3, y - 0.38), 17.2, 0.76, boxstyle="round,pad=0.02,rounding_size=0.25",
                                        fc=col, ec="none"))
        ax.text(8.9, y, L(lang, le, lj), ha="center", va="center", fontsize=6.6, color="white", fontweight="bold")
        ax.text(18.3, y, L(lang, en, ja), va="center", fontsize=7.4, color=INK)
        ax.text(99.8, y, sec, va="center", ha="right", fontsize=7, color=INK2)
        y -= 1.0
    return fig


def main():
    d1, d2, d3, d4, d5 = data1(), data2(), data3(), data4(), data5()
    dump(d1, d2, d3)
    # 本文の図の番号（図 1：主張の一覧、図 2：欠陥、図 3：大円、図 4：Sym²/フィボナッチ、図 5：su(3)、図 6：54 次元）
    for lang in ("en", "ja"):
        for num, (fn, d) in ((1, (fig0, None)), (3, (fig1, d1)), (2, (fig2, d2)), (5, (fig3, d3)), (6, (fig4, d4)), (4, (fig5, d5))):
            fig = fn(lang, d)
            fig.savefig(f"results/fig_hexagon_{num}_{lang}.png", dpi=200)
            plt.close(fig)
            print("wrote", f"results/fig_hexagon_{num}_{lang}.png", flush=True)


if __name__ == "__main__":
    sys.exit(main())
