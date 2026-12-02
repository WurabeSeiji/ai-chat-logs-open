#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 H の図 1〜6（日英）。このスクリプトは計算をしない。描く値はすべて、
tri_loop_rapidH_independent_audit_v0.py が書き出した results/rapidH_data/ のファイルから読む。
  図 1：2 粒子サンドイッチ展開の係数（(a) 54D の 2 体頂点：検証 C のログから、(b) O8 の 4 ブロックの行列 M）
  図 2：2 行写像 (1) の固定点と軌道（世代比の平面）
  図 3：3 世代の階層の時間変化（(a) 同じ初期摂動でのレプトン側・クォーク側、(b) R32 の凍結）
  図 4：Phase I/II（(a) 半径方向の乗数と安定上限、Part XI の窓、(b) A4 部分空間の r = a/y）
  図 5：標準模型の部分空間（検証 H・J・K のログから）
  図 6：外部多殻（(a) スケーリングの底、(b) 偶数殻の凝縮と奇数殻の一時的な滞在）
出力：results/fig_rapidH_{1..6}_{ja,en}.png
"""
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
OUT = "results"
DATA = "results/rapidH_data"


def J(name):
    with open(f"{DATA}/{name}", encoding="utf-8") as f:
        return json.load(f)


def C(name):
    with open(f"{DATA}/{name}", encoding="utf-8") as f:
        rd = csv.reader(f)
        head = next(rd)
        rows = [[float(v) for v in r] for r in rd]
    return head, np.array(rows)


def T(ja, j, e):
    return j if ja else e


def save(fig, num, lang):
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rapidH_{num}_{lang}.png")
    plt.close(fig)


# ------------------------------------------------------------------ 図 1
def fig1(lang):
    ja = lang == "ja"
    v = J("fig1a_vertex_from_logC.json")
    Mj = J("M_matrix.json")
    cols = ["B(u0,u0)", "B(u0,vp)", "B(vp,vp)", "B(u0,L)", "B(vp,L)", "B(L,L)"]
    rows = [("u0",), ("vp",), ("L", "L_dabc")]
    val = np.zeros((3, 6))
    txt = [["0"] * 6 for _ in range(3)]
    for j, c in enumerate(cols):
        for i, keys in enumerate(rows):
            for k in keys:
                if k in v[c]:
                    val[i, j] = v[c][k]
                    tail = ""
                    if c == "B(L,L)" and k in ("u0", "vp"):
                        tail = r" $\delta_{ab}$"
                    if k == "L_dabc":
                        tail = r" $d_{abc}$"
                    txt[i][j] = f"{v[c][k]:+.4f}" + tail
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(15.5, 5.0), dpi=200, gridspec_kw={"width_ratios": [1.6, 1]})
    im = a1.imshow(val, cmap="RdBu_r", vmin=-6.5, vmax=6.5, aspect="auto")
    for i in range(3):
        for j in range(6):
            a1.text(j, i, txt[i][j], ha="center", va="center", fontsize=9.5)
    a1.set_xticks(range(6))
    a1.set_xticklabels([r"$B(u_0,u_0)$", r"$B(u_0,v_p)$", r"$B(v_p,v_p)$", r"$B(u_0,L_a)$", r"$B(v_p,L_a)$", r"$B(L_a,L_b)$"], fontsize=9)
    a1.set_yticks(range(3))
    a1.set_yticklabels([T(ja, r"$u_0$ 成分", r"$u_0$ comp."), T(ja, r"$v_p$ 成分", r"$v_p$ comp."), T(ja, r"$L_c$ 成分", r"$L_c$ comp.")])
    a1.set_title(T(ja, r"(a) 54D $U^*$ の 10 次元での 2 体頂点 $B/\lambda$（$\lambda=1/162$、検証 C のログ）",
                   r"(a) two-body vertex $B/\lambda$ in the 10D of the 54D $U^*$ ($\lambda=1/162$, log of Verification C)"), fontsize=10.5)
    fig.colorbar(im, ax=a1, fraction=0.035)
    M24 = np.array(Mj["M_times_24"])
    im2 = a2.imshow(M24, cmap="RdBu_r", vmin=-3.5, vmax=3.5)
    for i in range(4):
        for j in range(4):
            a2.text(j, i, f"{M24[i, j]:+.0f}", ha="center", va="center", fontsize=12)
    a2.set_xticks(range(4)); a2.set_xticklabels(Mj["labels"]); a2.set_yticks(range(4)); a2.set_yticklabels(Mj["labels"])
    a2.set_xlabel("b"); a2.set_ylabel("a")
    a2.set_title(T(ja, r"(b) $O_8$ の 4 ブロック：$C_{abcd}=\delta_{ac}\delta_{bd}M_{ab}$ の $24M$",
                   r"(b) $O_8$ four blocks: $24M$ in $C_{abcd}=\delta_{ac}\delta_{bd}M_{ab}$"), fontsize=10.5)
    fig.colorbar(im2, ax=a2, fraction=0.046)
    fig.suptitle(T(ja, "図 1　2 粒子サンドイッチ展開の係数（内部 54D と外部 O₈）",
                   "Figure 1  Coefficients of the two-body sandwich expansion (internal 54D and external O₈)"), fontsize=12)
    save(fig, 1, lang)


# ------------------------------------------------------------------ 図 2
def fig2(lang):
    ja = lang == "ja"
    _, orb = C("fig2_orbits_kappa0.25.csv")
    fps = J("fixed_points.json")
    fig, ax = plt.subplots(figsize=(8.6, 7.8), dpi=200)
    for oid in np.unique(orb[:, 0]):
        p = orb[orb[:, 0] == oid]
        ax.plot(p[:, 2], p[:, 3], color="#888888", lw=0.6, alpha=0.7)
        ax.plot(p[0, 2], p[0, 3], ".", color="#888888", ms=2)
    style = {"(1,0,0)": ("#b2182b", "o"), "(1,1,1) U*": ("#2166ac", "s"), "(1,1,0)": ("#555555", "^"),
             "(1,-1,0)": ("#6a3d9a", "D"), "(1,1,u)": ("#e08214", "*")}
    for d in fps:
        c, mk = style[d["label"]]
        unstable = sum(1 for m in d["mu_diag"] if m > 1)
        if ja:
            kind = "吸引" if unstable == 0 else f"鞍（対角方向の不安定 {unstable} 本）"
            lab = f"{d['label']}：{kind}" + (f"、κ_c = {d['kappa_c']:.6f}" if d["kappa_c"] else "")
        else:
            kind = "attracting" if unstable == 0 else f"saddle ({unstable} unstable diagonal direction(s))"
            lab = f"{d['label']}: {kind}" + (f", κ_c = {d['kappa_c']:.6f}" if d["kappa_c"] else "")
        first = True
        for x, y in d["plane_xy"]:
            if abs(x) <= 1.3 and abs(y) <= 1.45:
                ax.plot(x, y, mk, color=c, ms=11, mec="k", label=lab if first else None)
                first = False
    ax.plot([-1.6, 1.6], [-1.6, 1.6], color="k", lw=0.5, ls=":")
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.45, 1.3)
    ax.set_xlabel("y₂ / y₁"); ax.set_ylabel("y₃ / y₁")
    ax.set_title(T(ja, "図 2　2 行写像 (1) の固定点と軌道（κ=0.25、対角の Y、解析的な初期値 98 本）",
                   "Figure 2  Fixed points and orbits of the two-line map (1) (κ=0.25, diagonal Y, 98 analytic starts)"), fontsize=10.5)
    ax.legend(fontsize=7.8, loc="lower right")
    ax.text(-1.25, 1.2, T(ja, "3 つすべて異なる固定点は無い（定理 1）", "no fixed point with three distinct values (Theorem 1)"), fontsize=9)
    save(fig, 2, lang)


# ------------------------------------------------------------------ 図 3
def fig3(lang):
    ja = lang == "ja"
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=200)
    for name, c, lab in (("fig3a_lepton_kappa0.4832.csv", "#1b7837", T(ja, "レプトン側 κ=0.4832", "lepton side κ=0.4832")),
                         ("fig3a_quark_kappa0.6408.csv", "#b2182b", T(ja, "クォーク側 κ=0.6408", "quark side κ=0.6408"))):
        _, d = C(name)
        a1.semilogy(d[:, 0], d[:, 1], color=c, lw=2, label=lab + "  y₂/y₁")
        a1.semilogy(d[:, 0], d[:, 2], color=c, lw=2, ls="--", label=lab + "  y₃/y₁")
    a1.axvline(25, color="k", lw=0.8, ls=":"); a1.text(25.5, 2e-14, "n = 25", fontsize=9)
    a1.set_ylim(1e-16, 2)
    a1.set_xlabel(T(ja, "段数 n", "step n")); a1.set_ylabel(T(ja, "世代の比", "generation ratio"))
    a1.set_title(T(ja, "(a) 同じ初期摂動 ε=10⁻³、φ=0.32π", "(a) same initial perturbation ε=10⁻³, φ=0.32π"), fontsize=11)
    a1.legend(fontsize=8.5, loc="lower left")
    _, d = C("fig3b_kappa0.25_phi0.330pi.csv")
    a2.semilogy(d[:, 0], d[:, 1], color="#2166ac", lw=2, label="y₂/y₁")
    a2.semilogy(d[:, 0], d[:, 2], color="#2166ac", lw=2, ls="--", label="y₃/y₁")
    a2.semilogy(d[:, 0], d[:, 2] / d[:, 1], color="#e08214", lw=2, label="R₃₂ = y₃/y₂")
    n_hit = int(d[np.argmax(d[:, 1] < 1e-2), 0])
    r32 = d[-1, 2] / d[-1, 1]
    a2.axvline(n_hit, color="k", lw=0.8, ls=":")
    a2.text(n_hit + 1, 3e-1, f"n={n_hit}:  1 : {d[n_hit, 1]:.3g} : {d[n_hit, 2]:.3g}", fontsize=9)
    a2.axhline(r32, color="#e08214", lw=0.8, ls=":")
    a2.set_xlabel(T(ja, "段数 n", "step n"))
    a2.set_title(T(ja, f"(b) κ=0.25、φ=0.330π：R₃₂ は {r32:.6f} で凍結", f"(b) κ=0.25, φ=0.330π: R₃₂ freezes at {r32:.6f}"), fontsize=11)
    a2.legend(fontsize=9, loc="lower left")
    fig.suptitle(T(ja, "図 3　鞍点 U* から (1,0,0) への軌道で生じる 3 世代の階層（2 行写像）",
                   "Figure 3  Three-generation hierarchy along the orbit from the saddle U* to (1,0,0) (two-line map)"), fontsize=12)
    save(fig, 3, lang)


# ------------------------------------------------------------------ 図 4
def fig4(lang):
    ja = lang == "ja"
    fps = {d["label"]: d for d in J("fixed_points.json")}
    w = J("partXI_windows_cited.json")
    k = np.linspace(0, 0.78, 800)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(14.5, 5.6), dpi=200, gridspec_kw={"width_ratios": [1.25, 1]})
    cols = {"(1,1,1) U*": "#2166ac", "(1,1,0)": "#999999", "(1,0,0)": "#b2182b"}
    names = {"(1,1,1) U*": T(ja, "U* = (1,1,1)（A₄ 部分空間の半径方向）", "U* = (1,1,1) (radial, A₄ subspace)"),
             "(1,1,0)": T(ja, "(1,1,0)（半径方向）", "(1,1,0) (radial)"), "(1,0,0)": T(ja, "(1,0,0)（半径方向）", "(1,0,0) (radial)")}
    for key in ("(1,1,1) U*", "(1,1,0)", "(1,0,0)"):
        mu = fps[key]["mu_r"]; kc = fps[key]["kappa_c"]
        ax.plot(k, np.abs(1 - k + k * mu), color=cols[key], lw=2.2, label=names[key])
        ax.axvline(kc, color=cols[key], ls=":", lw=1.2)
        ax.text(kc - 0.003, 1.98, f"{kc:.6f}", rotation=90, fontsize=8.5, ha="right", va="top", color=cols[key])
    ax.axhline(1, color="k", lw=0.8)
    lo, hi = w["lepton_side_candidate"]; ax.axvspan(lo, hi, color="#1b7837", alpha=0.25)
    lo2, hi2 = w["quark_side"]; ax.axvspan(lo2, hi2, color="#e08214", alpha=0.6)
    ax.text(w["lepton_center"], 1.45, T(ja, "レプトン側の窓\n（Part XI、候補）", "lepton-side window\n(Part XI, candidate)"), ha="center", fontsize=9)
    ax.text(w["quark_center"], 1.45, T(ja, "クォーク側の窓\n（Part XI）", "quark-side window\n(Part XI)"), ha="center", fontsize=9)
    ax.text(0.40, 2.12, "Phase I", fontsize=13, weight="bold", ha="center")
    ax.text(0.621, 2.12, "Phase II", fontsize=13, weight="bold", ha="center")
    ax.set_xlim(0, 0.78); ax.set_ylim(0, 2.3)
    ax.set_xlabel("κ")
    ax.set_ylabel(T(ja, r"半径方向の乗数 $|1-\kappa+\kappa\mu_r|$（1 未満で安定）", r"radial multiplier $|1-\kappa+\kappa\mu_r|$ (stable below 1)"))
    ax.set_title(T(ja, "(a) 半径方向の乗数と安定上限", "(a) radial multipliers and stability limits"), fontsize=11)
    ax.legend(loc="upper left", fontsize=9)
    for kap, c, lab in ((0.4832, "#1b7837", T(ja, "κ=0.4832（レプトン側）", "κ=0.4832 (lepton side)")),
                        (0.6408, "#b2182b", T(ja, "κ=0.6408（クォーク側）", "κ=0.6408 (quark side)"))):
        _, d = C(f"fig4b_A4_kappa{kap}.csv")
        bx.plot(d[:, 0], d[:, 1], "o-", ms=2.5, lw=1.2, color=c, label=lab)
    rs = fps["(1,1,1) U*"]["r"]
    bx.axhline(rs, color="k", lw=0.8, ls=":")
    bx.text(1, 1.5, f"r* = {rs:.6f}  (U*)", fontsize=9)
    bx.set_xlabel(T(ja, "段数 n", "step n")); bx.set_ylabel("r = a / y")
    bx.set_title(T(ja, "(b) A₄ 部分空間（y₁=y₂=y₃）で U* の近くから出発", "(b) A₄ subspace (y₁=y₂=y₃) starting near U*"), fontsize=11)
    bx.legend(fontsize=9)
    fig.suptitle(T(ja, "図 4　Phase I/II：54D 2 行写像の安定上限と Part XI の窓",
                   "Figure 4  Phase I/II: stability limits of the 54D two-line map and the Part XI windows"), fontsize=12)
    save(fig, 4, lang)


# ------------------------------------------------------------------ 図 5
def fig5(lang):
    ja = lang == "ja"
    d = J("fig5_from_logs_HJK.json")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14.0, 5.4), dpi=200)
    groups = [(T(ja, "H：カラー側\n(a₃, y₃d)", "H: color\n(a₃, y₃d)"), d["H_color"]),
              (T(ja, "H：弱い側\n(a₂, y₂L)", "H: weak\n(a₂, y₂L)"), d["H_weak"]),
              (T(ja, "J：SU(3)×SU(2)\n共存点", "J: SU(3)×SU(2)\ncoexistence"), d["J_case1"][0]),
              (T(ja, "J：5 変数\n共存点（λ<0）", "J: 5-variable\ncoexistence (λ<0)"), d["J_case1"][1]),
              (T(ja, "K：U*（X/Y あり、\n10 変数）", "K: U* (with X/Y,\n10 variables)"), d["K_mu"])]
    for i, (lab, mus) in enumerate(groups):
        mus = np.array(mus)
        a1.scatter(np.full(len(mus), i) + np.linspace(-0.15, 0.15, len(mus)), mus,
                   c=np.where(mus > 1, "#b2182b", "#2166ac"), s=30, zorder=3)
    a1.axhline(1, color="k", lw=0.8, ls="--"); a1.text(4.45, 1.25, "μ = 1", fontsize=9)
    a1.set_xticks(range(len(groups))); a1.set_xticklabels([g[0] for g in groups], fontsize=8.5)
    a1.set_ylabel(T(ja, "接空間の乗数 μ（μ>1 は不安定、赤）", "tangent multiplier μ (μ>1 unstable, red)"))
    a1.set_title(T(ja, "(a) 単独の固定点は安定、X/Y なしの共存点は鞍、U* は不安定 2 本",
                   "(a) single-sector points stable, coexistence points without X/Y saddles, U* 2 unstable"), fontsize=10.5)
    for kap, c in (("0.2500", "#2166ac"), ("0.4832", "#b2182b")):
        tr = np.array(d["K_traj"][kap])
        a2.plot(tr[:, 0], tr[:, 1], "o-", color=c, label=T(ja, f"κ={kap}：物質側", f"κ={kap}: matter") + r" $\sin^2\theta_W(L)$")
        a2.plot(tr[:, 0], tr[:, 2], "s--", color=c, label=T(ja, f"κ={kap}：ゲージ側", f"κ={kap}: gauge") + r" $\sin^2\theta_W(X)$")
    a2.axhline(3 / 8, color="k", lw=0.8, ls=":"); a2.text(62, 3 / 8 + 0.003, "3/8", fontsize=9)
    a2.set_xlabel(T(ja, "段数 n", "step n")); a2.set_ylabel(r"$\sin^2\theta_W$")
    a2.set_title(T(ja, "(b) X/Y を 1e-3 弱めた U* から：はじめは 3/8 より下へ、その後 QCD 単独へ",
                   "(b) from U* with X/Y weakened by 1e-3: first below 3/8, then pulled to pure QCD"), fontsize=10.5)
    a2.legend(fontsize=8.5, loc="lower left")
    fig.suptitle(T(ja, "図 5　標準模型の部分空間（検証 H・J・K のログから）",
                   "Figure 5  Standard-Model subspaces (from the logs of Verifications H, J, K)"), fontsize=12)
    save(fig, 5, lang)


# ------------------------------------------------------------------ 図 6
def fig6(lang):
    ja = lang == "ja"
    b = J("multishell_bases.json")
    K = np.arange(0, 41)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=200)
    a1.semilogy(K, b["R"]["b2"] ** K, color="#b2182b", lw=2, label=T(ja, f"R：2 体 {b['R']['b2']:.4f}^K", f"R: 2-body {b['R']['b2']:.4f}^K"))
    a1.semilogy(K, b["R"]["b3"] ** K, color="k", lw=1.0, ls=":", label=T(ja, f"R：3 体 {b['R']['b3']:.4f}^K", f"R: 3-body {b['R']['b3']:.4f}^K"))
    a1.semilogy(K, b["Q"]["b2"] ** K, color="#2166ac", lw=2, label=T(ja, f"Q：2 体 {b['Q']['b2']:.4f}^K", f"Q: 2-body {b['Q']['b2']:.4f}^K"))
    a1.semilogy(K, b["Q"]["b3"] ** K, color="#2166ac", lw=2, ls="--", label=T(ja, f"Q：3 体 {b['Q']['b3']:.4f}^K", f"Q: 3-body {b['Q']['b3']:.4f}^K"))
    a1.semilogy(K, (b["Q"]["b2"] / b["R"]["b2"]) ** K, color="#e08214", lw=2,
                label=T(ja, "比 r(K) = (b₂(Q)/b₂(R))^K", "ratio r(K) = (b₂(Q)/b₂(R))^K"))
    Kc = b["Kc_eps1e-3"]
    r_kc = (b["Q"]["b2"] / b["R"]["b2"]) ** Kc
    a1.axvline(Kc, color="k", ls=":", lw=1)
    a1.text(Kc + 0.6, 1e-6, T(ja, f"K_c(ε=10⁻³) = {Kc:.2f}\nr = 1/{1 / r_kc:.2f}\n（ε は自由に選んだ値）",
                              f"K_c(ε=10⁻³) = {Kc:.2f}\nr = 1/{1 / r_kc:.2f}\n(ε chosen freely)"), fontsize=9)
    a1.set_xlabel(T(ja, "殻数 K", "shell count K"))
    a1.set_ylabel(T(ja, r"$(3/32)^K$ に対する大きさ", r"size relative to $(3/32)^K$"))
    a1.set_title(T(ja, r"(a) 大 K の底（コヒーレントな積摂動 $P^{\otimes K}$）", r"(a) large-K bases (coherent product perturbation $P^{\otimes K}$)"), fontsize=11)
    a1.legend(fontsize=8.5)
    head, d = C("fig6b_ratio_K2to7_kappa0.4832.csv")
    cmap = {"K2": "#fdae61", "K4": "#f46d43", "K6": "#d73027", "K3": "#74add1", "K5": "#4575b4", "K7": "#313695"}
    for j, h in enumerate(head[1:], start=1):
        Kv = int(h[1:])
        a2.semilogy(d[:, 0], d[:, j], color=cmap[h], lw=1.8, ls="-" if Kv % 2 else "--", label=f"K={Kv}")
    a2.axhline(np.sqrt(2), color="k", lw=0.8, ls=":"); a2.text(720, 1.65, "√2", fontsize=10)
    a2.set_xlabel(T(ja, r"段数 n（2 ステップ緩和 $G_\kappa^{(2)}$、κ=0.4832）", r"step n (2-step relaxation $G_\kappa^{(2)}$, κ=0.4832)"))
    a2.set_ylabel(r"$|c_Q|/|c_R|$")
    a2.set_title(T(ja, "(b) 偶数殻は R へ凝縮、奇数殻は √2 付近に一時滞在してから離れる",
                   "(b) even shells condense to R; odd shells dwell near √2, then leave"), fontsize=11)
    a2.legend(fontsize=9, ncol=2)
    fig.suptitle(T(ja, r"図 6　外部多殻 $O_8^{\otimes K}$：スケーリングの底と偶奇殻",
                   r"Figure 6  External multi-shell $O_8^{\otimes K}$: scaling bases and even/odd shells"), fontsize=12)
    save(fig, 6, lang)


if __name__ == "__main__":
    for lang in ("ja", "en"):
        for f in (fig1, fig2, fig3, fig4, fig5, fig6):
            f(lang)
        print("done", lang)
