#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""論文『Tri 写像とテンソル模型』の図（2026-12-21）

図 1：主張のパネル（本稿の主張・気づき・課題の要約。文字だけの図）
図 2：N = 2 の完全対称なテンソル（ゲージ P_112 = 0）の球面の上の B/|P|^4 と、Tri の固定点・B の停留点（実験 1）
図 3：N = 3 の S3 不変部分空間（射影平面を半球で表示）の上の B/|P|^4、1410.2683 の 4 つのピーク候補の面 L1〜L4、
      Tri の固定点（実験 2）。固定点の分類（B = 0 か、核か）は実験 2 の厳密な値から決める。
図 4：結晶 U* の平面 x B_f + y Σ B_cc の上で、T と Tri(T) のなす角の正弦（実験 3 の厳密な式から描く）。
      0 になる向きが Tri の固定点。

数値は全て実験のプログラムを読み込んで取り出す（手で打った定数は使わない）。作図のための格子の評価だけ浮動小数点を使う。
乱数は使わない。
出力：results/<このファイル名>_fig1.png … _fig4.png と .txt（実行記録）
英語版（2026-12-22 に追加）：引数 en で実行すると、文字だけを英語にした図を results/<このファイル名>_en_fig1.png … と _en.txt に出力する。
計算と描き方は日本語版と同じ。
"""
import hashlib, importlib.util, math, pathlib, sys, time
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams["font.family"] = "Hiragino Sans"
BLUE, RED, GREEN, ORANGE, SKY, PURPLE, GREY = "#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#CC79A7", "#666666"
INK, INK2, EDGE = "#191919", "#555555", "#c8c8c8"
HERE = pathlib.Path(__file__).resolve().parent
LANG = "en" if len(sys.argv) > 1 and sys.argv[1] == "en" else "ja"
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ("_en" if LANG == "en" else ""))


def tx(ja, en):
    """図の文字：日本語版と英語版"""
    return en if LANG == "en" else ja
REC = []


def load(prefix):
    path = next(HERE.glob(prefix + "*.py"))
    spec = importlib.util.spec_from_file_location(path.stem.replace(".", "_"), path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    REC.append(f"loaded {path.name}  sha256 {hashlib.sha256(path.read_bytes()).hexdigest()}")
    return mod


def clean(ax):
    ax.tick_params(labelsize=12, colors=INK2, length=3)
    for sp_ in ("top", "right"):
        ax.spines[sp_].set_visible(False)
    for sp_ in ("left", "bottom"):
        ax.spines[sp_].set_color(EDGE)


BOXES_JA = [
    (0.3, 4.55, 7.6, 4.1, "#e8f1f8", BLUE, "主張 1：波動関数の分母の中の Tri",
     ["・ [NSS14] の分母 B = 輪 − 四面体 = ½Σ‖[M^a,M^b]‖²（[S13b] (74) の 2 倍）",
      "・ 四面体の項は Tri の母関数（勾配 4 Tri [K1]）。B = 0（同時対角化",
      "   [S13b]、直交分解 [BDHR17]）の上で Tri は重みを 3 乗する",
      "・ B = 0 の固定点の全空間での倍率（一般の N）：1 点（ランク 1）は",
      "   反発する向きなし、2 点以上は倍率 3 の鞍",
      "・ どの N でも固定点で λ ≦ ‖P‖²、等号はランク 1 だけ。近くは収束する",
      "・ N = 2：λ ≠ 0 の固定点は全て B = 0 の上（O(2) で 2 種類）",
      "・ N = 3（S3 不変）：λ ≠ 0 の固定点は O(3) で 4 種類、B = 0 は 2 種類。",
      "   全空間で反発しないのはランク 1 だけ"]),
    (8.1, 4.55, 7.6, 4.1, "#e9f5ee", GREEN, "主張 2：結晶 U* と 2005 年の解の形",
     ["・ 2005 年の形 C_iBC = k(J_i)_BC をそのまま置くと Tri = 0（核）",
      "・ 全反対称化した生成子のブロックだけでは固定点でない",
      "・ 構造定数 B_f と生成子のブロック Σ B_cc の平面の上の",
      "   固定点は 2 つだけ：リー代数と U*（−3 : 5、正規直交で −1 : √5）",
      "・ F の平面の中の倍率：リー代数 0、U* は −21/8（反発）",
      "   引き込むのは減衰つきの写像（0 < κ < 16/29）のときだけ [K1]"]),
    (0.3, 0.35, 7.6, 3.95, "#fbeee4", RED, "主張 3：先行研究の課題と Tri の反復の側の結果の対応",
     ["・ 対称性は選ばれるか → 引き込みが対称性を要求する例 [K1]",
      "・ 対称な固定点の安定性 → 倍率を有理数で厳密に [K1]",
      "・ 作用を選ぶ原理 → 作用を選ばず Tri だけを置く",
      "・ 反対称の側 → 結果はリー代数の側にある [K1]",
      "・ 振動が無い → 2 歩周期の振動と長い周期のうなり [K3, K4]",
      "・ 解を空間として読めない → 倍音と位相差の格子（仮説）[K4]",
      "   いずれも別の系の結果。正準テンソル模型の力学との対応は未証明"]),
    (8.1, 0.35, 7.6, 3.95, "#f3eef7", PURPLE, "気づきと課題",
     ["気づき：固定点はリー群の不変テンソルから作れる [S05a]、",
      "  倍率は 2010 年に先に求められていた [S10]、非結合は必要 [S11a]、",
      "  対称な部分空間に制限して厳密に解く手続きは同じ [NSS14]",
      "課題：N が 4 以上と大きな N、反対称の側を含む一般化エルミートな",
      "  模型での波動関数、2 次のモーメントで計量を読む [SS15, CSS16]、",
      "  時間の扱い（1 階の流れと振動）"]),
]

BOXES_EN = [
    ("Claim 1: Tri in the wavefunction denominator",
     ["• [NSS14] denominator B = ring − tetra = ½Σ‖[M^a,M^b]‖² (twice [S13b] (74))",
      "• tetra generates Tri (grad = 4 Tri [K1]). On B = 0 (simultaneously",
      "   diagonal [S13b], odeco [BDHR17]) Tri cubes the weight of each point",
      "• Full-space multipliers of B = 0 fixed points (any N): one point (rank 1)",
      "   has no repelling direction; two or more points: saddle, multiplier 3",
      "• Any N: λ ≦ ‖P‖² at fixed points, equality only at rank 1 (locally attracting)",
      "• N = 2: every fixed point with λ ≠ 0 lies on B = 0 (2 classes under O(2))",
      "• N = 3 (S3-invariant): 4 classes of λ ≠ 0 fixed points under O(3), 2 on B = 0;",
      "   only rank 1 has no repelling direction in the full space"]),
    ("Claim 2: the crystal U* and the 2005 ansatz",
     ["• The 2005 ansatz C_iBC = k(J_i)_BC as it is: Tri = 0 (kernel)",
      "• The antisymmetrized generator block alone is not a fixed point",
      "• On the plane of the structure constants B_f and Σ B_cc",
      "   only 2 fixed points: Lie algebra and U* (−3 : 5; orthonormal −1 : √5)",
      "• In-plane multipliers of F: Lie algebra 0, U* −21/8 (repelling);",
      "   attracting only under the damped map, 0 < κ < 16/29 [K1]"]),
    ("Claim 3: earlier open problems and results on the Tri side",
     ["• Are symmetries selected? → an example where attraction requires one [K1]",
      "• Stability of symmetric fixed points → exact rational multipliers [K1]",
      "• Principle to choose the action → no action; Tri only",
      "• The antisymmetric side → results on the Lie-algebra side [K1]",
      "• No oscillation → period-2 oscillation and a long-period beat [K3, K4]",
      "• Not read as space → harmonics, phase lattice (hypothesis) [K4]",
      "   Results of another system; no link to CTM dynamics is shown"]),
    ("Things learned and open issues",
     ["Learned: fixed points from invariant tensors of Lie groups [S05a];",
      "  multipliers computed first in 2010 [S10]; non-associativity needed [S11a];",
      "  the same procedure of restricting to a symmetric subspace [NSS14]",
      "Open: N of 4 or more; wavefunctions of the generalized Hermitian",
      "  model with the antisymmetric side; metric from the second moment",
      "  [SS15, CSS16]; time (first-order flow and oscillation)"]),
]

# ---------------------------------------------------------------- 図 1
def fig1():
    fig, ax = plt.subplots(figsize=(16, 10)); ax.set_axis_off(); ax.set_xlim(0, 16); ax.set_ylim(0, 10)
    ax.text(0.3, 9.45, tx("Tri 写像とテンソル模型：主張・気づき・課題", "The Tri map and tensor models: claims, things learned, open issues"), fontsize=26, color=INK, weight="bold")
    ax.text(0.3, 8.95, tx("Tri(T)_ijk = Σ T_ipq T_qjr T_rpk を発展そのものとして反復する系から、笹倉のテンソル模型の研究に照らして", "From the system that iterates Tri(T)_ijk = Σ T_ipq T_qjr T_rpk as the development itself, read against Sasakura's work on tensor models"), fontsize=14, color=INK2)
    boxes_ja = BOXES_JA
    boxes = boxes_ja if LANG == "ja" else [(bx[0], bx[1], bx[2], bx[3], bx[4], bx[5], h, ls) for bx, (h, ls) in zip(boxes_ja, BOXES_EN)]
    for x, y, w, h, bg, col, head, lines in boxes:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.15", fc=bg, ec=col, lw=2.2))
        ax.text(x + 0.25, y + h - 0.45, head, fontsize=tx(16, 15), color=col, weight="bold")
        step = min(0.45, (h - 1.15) / max(len(lines) - 1, 1))  # boxes with more lines are packed tighter
        for n, s in enumerate(lines):
            ax.text(x + 0.25, y + h - 1.0 - step * n, s, fontsize=tx(13.2, 12.4), color=INK)
    fig.subplots_adjust(0, 0, 1, 1); fig.savefig(str(OUT) + "_fig1.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- 図 2（N = 2）
def fig2(e1):
    N = 2
    P, comps = e1.sym_tensor(N)
    a, x, y = sp.symbols("a x y")
    keys = {k: s for k, s in comps.items()}
    sub = {}
    for k, s in keys.items():
        n2 = sum(1 for i in k if i == 1)                   # 添字の中の 2 の数（0 始まりの 1）
        sub[s] = {0: a, 1: 0, 2: x, 3: y}[n2]               # P111 = a, P112 = 0, P122 = x, P222 = y
    B = sp.expand((e1.ring(P, N) - e1.tetra(P, N)).subs(sub))
    T3 = e1.tri(P, N)
    tri_c = [sp.expand(T3[(0, 0, 0)].subs(sub)), sp.expand(T3[(0, 0, 1)].subs(sub)), sp.expand(T3[(0, 1, 1)].subs(sub)), sp.expand(T3[(1, 1, 1)].subs(sub))]
    norm2 = a ** 2 + 3 * x ** 2 + y ** 2                   # |P|^2（P112 = 0）
    REC.append(f"fig2: N=2 gauge P112=0: B = {sp.factor(B)}, |P|^2 = {norm2}")
    # 固定点：Tri(P) = lam P（実験 1 の [6a] と同じ方程式をここで解く）
    lam = sp.symbols("lam")
    fps = []
    for s in sp.solve([tri_c[0] - lam * a, tri_c[1], tri_c[2] - lam * x, tri_c[3] - lam * y], [a, x, y, lam], dict=True):
        v = [s.get(a, a), s.get(x, x), s.get(y, y)]
        free = [w for w in (a, x, y) if any(w in sp.sympify(c).free_symbols for c in v)]
        v = [sp.sympify(c).subs({w: 1 for w in free}) for c in v]
        if all(c == 0 for c in v):
            continue
        L = sp.sympify(s[lam]).subs({w: 1 for w in free})
        Bv = B.subs(dict(zip((a, x, y), v)))
        fps.append((v, L, Bv))
        REC.append(f"fig2: fixed point (a,x,y) = {v}, lam = {L}, B = {Bv}")
    # 球面：u = (a, sqrt3 x, y) / |P|。緯度経度で描く
    th = np.linspace(0, np.pi, 361); ph = np.linspace(-np.pi, np.pi, 721)
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    U = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)])
    fB = sp.lambdify((a, x, y), B, "numpy")
    Z = fB(U[0], U[1] / math.sqrt(3), U[2])
    fig, ax = plt.subplots(figsize=(16, 8.6))
    im = ax.pcolormesh(np.degrees(PH), np.degrees(TH), Z, cmap="Blues_r", shading="auto", vmin=0, vmax=float(np.max(Z)))
    cb = fig.colorbar(im, ax=ax, pad=0.01); cb.set_label(tx("B / |P|⁴（0 は波動関数の分母がゼロ）", "B / |P|⁴ (0: the wavefunction denominator vanishes)"), fontsize=13); cb.ax.tick_params(labelsize=11)
    for v, L, Bv in fps:
        u = np.array([float(v[0]), math.sqrt(3) * float(v[1]), float(v[2])]); u /= np.linalg.norm(u)
        for sgn in (1, -1):
            w = sgn * u
            t_, p_ = math.degrees(math.acos(max(-1, min(1, w[2])))), math.degrees(math.atan2(w[1], w[0]))
            col = RED if L != 0 else ORANGE
            mk = "o" if L != 0 else "s"
            ax.plot(p_, t_, mk, color=col, ms=13, mec="white", mew=2, zorder=5)
    ax.plot([], [], "o", color=RED, ms=12, mec="white", label=tx("Tri の固定点（λ ≠ 0）", "Tri fixed point (λ ≠ 0)"))
    ax.plot([], [], "s", color=ORANGE, ms=12, mec="white", label=tx("Tri の核（Tri(P) = 0）", "kernel of Tri (Tri(P) = 0)"))
    ax.legend(loc="lower right", fontsize=13, framealpha=0.95)
    ax.set_xlabel(tx("経度 φ（度）  u = (P111, √3 P122, P222)/|P|、ゲージ P112 = 0", "longitude φ (deg)  u = (P111, √3 P122, P222)/|P|, gauge P112 = 0"), fontsize=13, color=INK2)
    ax.set_ylabel(tx("余緯度 θ（度）", "colatitude θ (deg)"), fontsize=13, color=INK2); clean(ax)
    fig.suptitle(tx("N = 2：λ ≠ 0 の Tri の固定点は、全て波動関数の分母 B がゼロの場所にある", "N = 2: every Tri fixed point with λ ≠ 0 lies where the wavefunction denominator B vanishes"), fontsize=21, color=INK, x=0.02, ha="left", weight="bold")
    fig.text(0.02, 0.905, tx("B = 輪 − 四面体（1410.2683 の式 (3.14)）。濃い所が B = 0。P と −P は同じ配位として両方に印を付けた。", "B = ring − tetrahedron (eq. (3.14) of 1410.2683). Dark: B = 0. P and −P are the same configuration; both are marked."), fontsize=13.5, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.89)); fig.savefig(str(OUT) + "_fig2.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- 図 3（N = 3）
def fig3(e2):
    x1, x2, x3 = e2.x1, e2.x2, e2.x3
    S = np.diag([math.sqrt(3), math.sqrt(18), math.sqrt(6)])  # |P|^2 = 3x1^2 + 18x2^2 + 6x3^2 → 正規直交座標 u = S x
    fB = sp.lambdify((x1, x2, x3), e2.B, "numpy")
    # 半球（u_z >= 0）を正射影で円板に描く。u と −u は同じ配位（射影平面）
    g = np.linspace(-1, 1, 801)
    X, Y = np.meshgrid(g, g)
    R2 = X ** 2 + Y ** 2
    Zc = np.sqrt(np.clip(1 - R2, 0, None))
    xs = np.stack([X / S[0, 0], Y / S[1, 1], Zc / S[2, 2]])
    Bv = np.where(R2 <= 1, fB(*xs), np.nan)
    fig, ax = plt.subplots(figsize=(13, 11.5))
    im = ax.pcolormesh(X, Y, Bv, cmap="Blues_r", shading="auto", vmin=0, vmax=float(np.nanmax(Bv)))
    cb = fig.colorbar(im, ax=ax, pad=0.06, shrink=0.75); cb.set_label(tx("B / |P|⁴（0 は局所性が最大）", "B / |P|⁴ (0: maximal locality)"), fontsize=13); cb.ax.tick_params(labelsize=11)
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, ec=GREY, lw=1.2))
    pcols = {"L1 (SO(2))": PURPLE, "L2 (Grassmann)": GREY, "L3 (2x2+x3)": GREEN, "L4 (-x1+x3)": ORANGE}
    plabel = {"L1 (SO(2))": tx("L1：SO(2) で不変", "L1: SO(2) invariant"), "L2 (Grassmann)": tx("L2：グラスマンの点", "L2: Grassmann point"),
              "L3 (2x2+x3)": tx("L3：2x₂+x₃ = 0（[NSS14] は力学に根ざすと推測）", "L3: 2x₂+x₃ = 0 (dynamical origin suggested in [NSS14])"), "L4 (-x1+x3)": tx("L4：−x₁+x₃ = 0（[NSS14] は力学に根ざすと推測）", "L4: −x₁+x₃ = 0 (dynamical origin suggested in [NSS14])")}
    for name, f in e2.planes.items():
        c = np.array([float(f.coeff(v)) for v in (x1, x2, x3)])
        n = c / np.diag(S); n /= np.linalg.norm(n)            # 面の法線（u 座標）
        e_a = np.cross(n, [0, 0, 1.0]) if abs(n[2]) < 0.999 else np.array([1.0, 0, 0])
        e_a /= np.linalg.norm(e_a); e_b = np.cross(n, e_a)
        tt = np.linspace(0, 2 * np.pi, 721)
        pts = np.outer(np.cos(tt), e_a) + np.outer(np.sin(tt), e_b)
        pts[pts[:, 2] < 0] *= -1
        order = np.argsort(np.arctan2(pts[:, 1], pts[:, 0]))
        ax.plot(pts[:, 0], pts[:, 1], ".", color=pcols[name], ms=1.6)
        ax.plot([], [], "-", color=pcols[name], lw=3, label=plabel[name])
    K_KER = tx("核（λ = 0）", "kernel (λ = 0)")
    K_B0 = tx("固定点、B = 0（部分空間の中で反発なし）", "fixed point, B = 0 (not repelling in the subspace)")
    K_BN = tx("固定点、B ≠ 0（反発）", "fixed point, B ≠ 0 (repelling)")
    kinds = []
    for q, pt, lam_t, nreal in e2.sols:
        for r in sp.Poly(q, e2.t).real_roots():
            v = np.array([float(sp.N(sp.sympify(c).subs(e2.t, r), 30)) for c in pt])
            Bval = sp.rem(sp.expand(e2.B.subs(dict(zip((x1, x2, x3), pt)))), q, e2.t)
            u = S @ v; u /= np.linalg.norm(u)
            if u[2] < 0:
                u = -u
            if lam_t == 0:
                kind, col, mk = K_KER, GREY, "s"
            elif Bval == 0:
                kind, col, mk = K_B0, RED, "o"
            else:
                kind, col, mk = K_BN, BLUE, "D"
            kinds.append(kind)
            ax.plot(u[0], u[1], mk, color=col, ms=16, mec="white", mew=2.2, zorder=6)
            lab = "(" + ", ".join(str(sp.nsimplify(sp.sympify(c).subs(e2.t, r))) if sp.degree(q, e2.t) == 1 else f"{float(sp.N(sp.sympify(c).subs(e2.t, r))):.3f}" for c in pt) + ")"
            right = u[0] > 0.6
            ax.text(u[0] + (-0.035 if right else 0.035), u[1] + 0.045, lab, fontsize=12, color=INK, zorder=7, ha="right" if right else "left")
            REC.append(f"fig3: point {lab}: {kind}")
    for kind, col, mk in [(K_B0, RED, "o"), (K_BN, BLUE, "D"), (K_KER, GREY, "s")]:
        ax.plot([], [], mk, color=col, ms=13, mec="white", label=kind)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.01), ncol=2, fontsize=12.5, framealpha=0.95)
    ax.set_aspect("equal"); ax.set_xlim(-1.08, 1.08); ax.set_ylim(-1.08, 1.08); ax.set_axis_off()
    fig.suptitle(tx("N = 3（S3 不変部分空間）：Tri の固定点と B（B = 0 の点は O(3) で 2 種類）", "N = 3 (S3 subspace): Tri fixed points and B (B = 0 points: 2 classes under O(3))"), fontsize=20, color=INK, x=0.02, ha="left", weight="bold")
    fig.text(0.02, 0.925, tx("P_aaa = x₁, P_abb = x₂, P_abc = x₃。射影平面を半球の正射影で表示（P と −P は同じ点）。線は 1410.2683 の 4 つのピーク候補の面。", "P_aaa = x₁, P_abb = x₂, P_abc = x₃; hemisphere view (P and −P are one point); lines: the 4 possible-peak planes of 1410.2683"),
             fontsize=13, color=INK2)
    fig.subplots_adjust(0.02, 0.17, 0.98, 0.91); fig.savefig(str(OUT) + "_fig3.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- 図 4（U* の平面）
def fig4(e3):
    x, y = e3.x, e3.y
    g1, g2 = (float(e3.G[0, 0]), float(e3.G[1, 1]))
    REC.append(f"fig4: plane coefficients: Tri B_f-component = {e3.cx}, Y-component = {e3.cy}, Gram diag (x120^3) = {e3.G[0, 0]}, {e3.G[1, 1]}")
    th = np.linspace(0, np.pi, 2001)
    xs, ys = np.cos(th) / math.sqrt(g1), np.sin(th) / math.sqrt(g2)
    fx, fy = sp.lambdify((x, y), e3.cx, "numpy"), sp.lambdify((x, y), e3.cy, "numpy")
    Tx, Ty = fx(xs, ys), fy(xs, ys)
    # 正規直交座標での T と Tri(T) のなす角の正弦（符号つき）
    a1, a2 = np.cos(th), np.sin(th)
    b1, b2 = Tx * math.sqrt(g1), Ty * math.sqrt(g2)
    sn = (a1 * b2 - a2 * b1) / np.hypot(b1, b2)
    cs = (a1 * b1 + a2 * b2) / np.hypot(b1, b2)
    fig, ax = plt.subplots(figsize=(16, 8.6))
    ax.plot(np.degrees(th), sn, color=BLUE, lw=3)
    ax.axhline(0, color=EDGE, lw=1.2)
    for xr, yr in [(1, 0), (sp.Rational(-3, 5), 1)]:
        u1, u2 = float(xr) * math.sqrt(g1), float(yr) * math.sqrt(g2)
        d = math.degrees(math.atan2(u2, u1)) % 180
        lamv = sp.simplify(e3.cx.subs({x: xr, y: yr}) / xr)
        label = tx("純粋なリー代数 B_f", "pure Lie algebra B_f") if yr == 0 else tx("結晶 U*\n整数の基底で x : y = −3 : 5\n正規直交の座標で −1 : √5", "crystal U*\nx : y = −3 : 5 in the integer basis\n−1 : √5 in orthonormal coordinates")
        ax.plot(d, 0, "o", color=RED, ms=15, mec="white", mew=2.2, zorder=5)
        ax.annotate(f"{label}\nλ = {lamv}", (d, 0), (d + (6 if d < 120 else -40), 0.55), fontsize=15, color=INK,
                    arrowprops=dict(arrowstyle="-", color=GREY))
        REC.append(f"fig4: fixed point (x:y) = ({xr}:{yr}) at angle {d:.4f} deg, lam = {lamv}")
    ax.set_xlim(0, 180); ax.set_ylim(-1.05, 1.05); clean(ax)
    ax.set_xlabel(tx("平面の中の向き（度）  0° = 構造定数のブロック B_f、90° = 生成子のブロック Σ B_cc（正規直交の座標）", "direction in the plane (deg)  0° = structure-constant block B_f, 90° = generator block Σ B_cc (orthonormal coordinates)"), fontsize=13.5, color=INK2)
    ax.set_ylabel(tx("T と Tri(T) のなす角の正弦", "sine of the angle between T and Tri(T)"), fontsize=14, color=INK2)
    fig.suptitle(tx("結晶 U* の平面：Tri の固定点は、純粋なリー代数と U* の 2 つだけ", "Plane of the crystal U*: the only Tri fixed points are the pure Lie algebra and U*"), fontsize=22, color=INK, x=0.02, ha="left", weight="bold")
    fig.text(0.02, 0.905, tx("2005 年の解の形（群の生成子を表現の上に置く）を全反対称化したブロックだけ（90°）では固定点でなく、構造定数と整数の基底で −3 : 5 で混ぜたときに固定点になる", "The antisymmetrized 2005-ansatz block alone (90°) is not fixed; mixed with the structure constants at −3 : 5 (integer basis), it is"), fontsize=13, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.89)); fig.savefig(str(OUT) + "_fig4.png", dpi=110); plt.close(fig)


if __name__ == "__main__":
    t0 = time.time()
    e1 = load("exp01_"); e2 = load("exp02_"); e3 = load("exp03_")
    fig1(); fig2(e1); fig3(e2); fig4(e3)
    REC += ["", "program sha256: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
            time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(REC) + "\n", encoding="utf-8")
    print("\n".join(REC))
