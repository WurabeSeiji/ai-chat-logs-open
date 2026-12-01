#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_sandwich_vogel_figures_v0.py  (Claude 図化, 2026-12-01)
分析メモ「Tri行列サンドイッチ表示とVogel普遍分解による速報A-F分析」の図 1 を作る。
 (a) Vogel の普遍分解から出る Sym^2(g) 計量変形の乗数 mu = 1-2/h, 1+beta/h, 1+gamma/h
 (b) 反ヤコビ平坦族 = su(N+k) の切り詰め の厳密固有値 lambda_flat
出力: results/fig_sandwich_vogel_{ja,en}.{png,svg}   依存: numpy, matplotlib
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib import font_manager
out = sys.argv[1] if len(sys.argv) > 1 else "results"
os.makedirs(out, exist_ok=True)
for f in font_manager.findSystemFonts():
    if "NotoSansCJK" in f:
        font_manager.fontManager.addfont(f)
plt.rcParams["svg.fonttype"] = "none"
# (name, h_dual, [(vogel parameter, irrep label)])  alpha=-2; only components with nonzero dimension
ALG = [("SU(3)",3,[(3,"8")]),("SU(4)",4,[(2,"20'"),(4,"15")]),("SU(5)",5,[(2,"75"),(5,"24")]),
       ("SO(5)",3,[(4,"5"),(1,"14")]),("SO(7)",5,[(4,"35"),(3,"27")]),("SO(8)",6,[(4,"35×3")]),
       ("SO(10)",8,[(4,"210"),(6,"54")]),("G2",4,[(10/3,"27")]),("F4",9,[(5,"324")]),
       ("E6",12,[(6,"650")]),("E7",18,[(8,"1539")]),("E8",30,[(12,"3875")])]
# ラベルの位置（重なり・枠外を避ける）：(dx, dy [points], ha, va)。指定のないものは右上 (4, 4)
OFFSET = {"SO(10):210": (5, -3, "left", "top"),      # F4:324・SU(5):75 と重ならないよう右下へ
          "F4:324": (4, 5, "left", "bottom"),
          "SO(7):27": (6, 0, "left", "center"),       # SU(5):75・SU(4):20' と重ならないよう右横へ
          "SO(8):35×3": (-4, 5, "right", "bottom"),   # SO(10):54 の点に掛からないよう左上へ
          "SU(4):15": (0, 7, "center", "bottom"),     # SU(5):24 と接しないよう真上へ
          "SU(3):8": (-4, 5, "right", "bottom"),      # SU(4):15 と接しないよう左上へ
          "E8:3875": (-4, 5, "right", "bottom")}      # 右端の枠外に出ないよう左上へ
TXT = {"ja":dict(font="Noto Sans CJK JP",
        ta="(a) Sym²(g) 計量変形の乗数（Vogel の普遍分解）",
        xa="双対コクセター数 h∨", ya="乗数 μ = 3 − $C_2$/h∨",
        st="カルタン二乗 2θ：μ = 1 − 2/h∨（常に安定）", un="その他の成分：μ = 1 + β/h∨, 1 + γ/h∨",
        ex="例外系列：μ = 4/3 + 2/h∨", band="リッチ流の閾値 μ = 2（$C_2$ = h∨）", one="安定境界 μ = 1",
        tb="(b) 反ヤコビ平坦族 ＝ su(N+k) の切り詰め", xb="親リー代数 su(N+k)", yb="固有値 λ_flat"),
       "en":dict(font="DejaVu Sans",
        ta="(a) Multipliers of metric deformations in Sym²(g) (Vogel decomposition)",
        xa="dual Coxeter number h∨", ya="multiplier μ = 3 − C₂/h∨",
        st="Cartan square 2θ: μ = 1 − 2/h∨ (always stable)", un="other components: μ = 1 + β/h∨, 1 + γ/h∨",
        ex="exceptional series: μ = 4/3 + 2/h∨", band="Ricci-flow threshold μ = 2 (C₂ = h∨)", one="stability boundary μ = 1",
        tb="(b) Anti-Jacobi flat family = truncated su(N+k)", xb="parent Lie algebra su(N+k)", yb="eigenvalue λ_flat")}
def lam_flat(N,k):
    h,I,dh = N,k,N*N-1
    return (h+I)*(h-I)/(2*dh*I*(I+3*h))
for lang,t in TXT.items():
    plt.rcParams["font.family"] = t["font"]
    fig,ax = plt.subplots(1,2,figsize=(13,5.2))
    a = ax[0]; hs = np.linspace(2,31,300)
    a.plot(hs,1-2/hs,color="#2a6fbb",lw=1.5,label=t["st"])
    a.plot(hs,4/3+2/hs,color="#c0392b",lw=1,ls="--",label=t["ex"])
    a.axhline(1,color="gray",lw=0.8,ls=":"); a.axhline(2,color="gray",lw=0.8,ls="-.")
    a.text(30.8,1.02,t["one"],ha="right",va="bottom",fontsize=8,color="gray")
    a.text(30.8,2.02,t["band"],ha="right",va="bottom",fontsize=8,color="gray")
    first=True
    for name,h,comps in ALG:
        a.plot([h],[1-2/h],"o",color="#2a6fbb",ms=5)
        for p,lab in comps:
            mu=1+p/h
            a.plot([h],[mu],"s",color="#c0392b",ms=5,label=t["un"] if first else None); first=False
            dx,dy,ha,va = OFFSET.get(f"{name}:{lab}",(4,4,"left","bottom"))
            a.annotate(f"{name}:{lab}",(h,mu),textcoords="offset points",xytext=(dx,dy),ha=ha,va=va,fontsize=7)
    a.set_xscale("log"); a.set_xticks([2,3,4,5,6,8,9,12,18,30]); a.set_xticklabels([2,3,4,5,6,8,9,12,18,30]); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set_xlabel(t["xa"]); a.set_ylabel(t["ya"]); a.set_title(t["ta"],fontsize=11); a.legend(fontsize=8,loc="center right",bbox_to_anchor=(1,0.22)); a.set_ylim(0,2.6)
    b = ax[1]; pairs=[(2,1),(5,3),(13,8),(34,21),(89,55)]
    xs=range(len(pairs)); ys=[lam_flat(N,k) for N,k in pairs]
    b.semilogy(xs,ys,"o-",color="#1e8449")
    for x,(N,k),y in zip(xs,pairs,ys):
        d=k*(k+3*N)
        b.annotate(f"(N,k)=({N},{k})\ndim {d}\nλ={y:.3e}",(x,y),textcoords="offset points",xytext=(8,2),fontsize=8)
    b.set_xticks(list(xs)); b.set_xticklabels([f"su({N+k})" for N,k in pairs]); b.set_xlim(-0.3,5.0); b.set_ylim(1e-5,0.6)  # 最初の点のラベルが題に掛からないよう上に余白
    b.set_xlabel(t["xb"]); b.set_ylabel(t["yb"]); b.set_title(t["tb"],fontsize=11)
    fig.tight_layout()
    for ext in ("png","svg"):
        fig.savefig(os.path.join(out,f"fig_sandwich_vogel_{lang}.{ext}"),dpi=160)
    plt.close(fig)
print("done")
