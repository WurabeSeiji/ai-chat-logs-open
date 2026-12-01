#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A〜F 純粋数学総括 A0 縦型ポスター（日英）生成スクリプト（第 1 弾ポスターの姉妹版）。
LuaLaTeX（2 回コンパイル）で /tmp/poster_math_AF_compile_20261201 にてビルドし、
PDF・TeX および 72dpi プレビュー PNG を保存する。

使い方: /usr/bin/python3 build_poster_math_AF_20261201.py
"""
from pathlib import Path
import shutil
import subprocess

BASE = Path(__file__).resolve().parent
RES = BASE / "results"
WORK = Path("/tmp/poster_math_AF_compile_20261201")

PREAMBLE_COMMON = r"""
\usepackage[paperwidth=841mm,paperheight=1189mm,margin=16mm]{geometry}
\usepackage{luatexja-fontspec}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{booktabs}
\usepackage{array}
\usepackage{enumitem}
\usepackage[most]{tcolorbox}
\usepackage{setspace}

\setmainjfont[BoldFont=HaranoAjiGothic-Bold]{HaranoAjiGothic-Regular}
\setsansjfont[BoldFont=HaranoAjiGothic-Bold]{HaranoAjiGothic-Regular}
\setmainfont{DejaVu Sans}
\setsansfont{DejaVu Sans}
\renewcommand{\familydefault}{\sfdefault}

\pagestyle{empty}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}

\definecolor{Navy}{HTML}{102A43}
\definecolor{Steel}{HTML}{1B4965}
\definecolor{Indigo}{HTML}{2E3A87}
\definecolor{Teal}{HTML}{0F766E}
\definecolor{AmberDark}{HTML}{9A3412}
\definecolor{AmberBg}{HTML}{FFF7ED}
\definecolor{LightBg}{HTML}{F7FAFC}
\definecolor{IndigoBg}{HTML}{F5F7FF}
\definecolor{TealBg}{HTML}{F0FDFA}
\definecolor{Gold}{HTML}{F0B429}
\definecolor{DarkText}{HTML}{102A43}
\definecolor{MutedText}{HTML}{486581}

\tcbset{
  posterbox/.style={
    enhanced,
    colback=LightBg,
    colframe=Steel,
    boxrule=2.2pt,
    arc=5mm,
    left=7mm,right=7mm,top=6.8mm,bottom=6.8mm,
    toptitle=4.8mm,bottomtitle=4.8mm,
    coltitle=white,
    colbacktitle=Steel,
    fonttitle=\fontsize{24.5}{29.5}\selectfont\bfseries,
    before skip=0mm,
    after skip=11.5mm,
  },
  indigobox/.style={posterbox,colback=IndigoBg,colframe=Indigo,colbacktitle=Indigo},
  tealbox/.style={posterbox,colback=TealBg,colframe=Teal,colbacktitle=Teal},
  amberbox/.style={posterbox,colback=AmberBg,colframe=AmberDark,colbacktitle=AmberDark},
  navybox/.style={posterbox,colback=white,colframe=Navy,colbacktitle=Navy},
}

\newcommand{\bodyfont}{\fontsize{22.6}{32.5}\selectfont}
\newcommand{\smallfont}{\fontsize{19.6}{27.2}\selectfont}
\newcommand{\eqfont}{\fontsize{25.2}{32.5}\selectfont}
\newcommand{\badge}[2]{\tcbox[on line,arc=2.5mm,colback=#1,colframe=#1,left=3.5mm,right=3.5mm,top=1.2mm,bottom=1.2mm,boxrule=0pt]{\textcolor{white}{\fontsize{18}{22}\selectfont\bfseries #2}}}
"""

JA_TEX = r"\documentclass[10pt]{ltjsarticle}" + PREAMBLE_COMMON + r"""
\begin{document}
\color{DarkText}

% ==================== HEADER ====================
\begin{tcolorbox}[enhanced,colback=Navy,colframe=Navy,arc=6mm,left=12mm,right=12mm,top=10mm,bottom=10mm,after skip=10mm]
{\fontsize{42}{52}\selectfont\bfseries\color{white}
三次元正方配列の三角形ループ積 $\mathrm{Tri}(T)$ が生む純粋数学的統一構造}\\[4mm]
{\fontsize{25}{34}\selectfont\color{Gold}\bfseries
― リー代数・リッチ流 2 倍差・四面体勾配流・単位元方向不安定性・$GL(N)\times O(N)$・反ヤコビ結晶とフィボナッチ平坦族（速報 A〜F 総括） ―}\\[6mm]
{\fontsize{21}{28}\selectfont\color{white}
\textbf{木原 範昭}（株式会社WFシステム）\quad ORCID: 0009-0004-6753-4020 \quad 2026年12月1日 \quad
\badge{Teal}{純粋数学・厳密定理編} \ \badge{Steel}{乱数ゼロ・全残差 $10^{-17}$–$0$}}
\end{tcolorbox}

% ==================== TOP FULL-WIDTH UNIFIED MAP ====================
\begin{tcolorbox}[navybox,title={0. 全体見取り図：たった 1 行の演算 $\mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}T_{qjr}T_{rpk}$ が結ぶ 3 つの相},after skip=11mm]
\centering
\includegraphics[width=0.99\linewidth]{fig_poster_math_AF_unified_map_ja.png}
\end{tcolorbox}

% ==================== TWO COLUMNS ====================
\noindent
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

% ---- L1: Operator, Symmetry, Uniqueness ----
\begin{tcolorbox}[posterbox,title={1. 定義・四面体勾配流との一致・真の対称性 $GL(N)\times O(N)$ [B, E]}]
\begin{center}
{\eqfont $\displaystyle \mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F}$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{真の対称性【命題 1, E】}：$X \in GL(N),\; Y \in O(N)$ に対し $g = X \otimes Y \otimes X^{-\mathsf{T}}$ は $\mathrm{Tri}(gT) = g\,\mathrm{Tri}(T)$ を満たす（第 1・第 3 添字はベクトルと双対の組、第 2 添字のみ計量）。$\Lambda^3$ を保つのは $X = cY$（$g = Y^{\otimes 3}$）に限られ、$\Lambda^3$ 内では $O(N)$ に帰着する。
  \item \textbf{四面体テンソル模型との恒等一致 [B]}：$\Lambda^3$ 上で $\nabla I_{K_4}(T) = 4\,\mathrm{Tri}(T)$（$I_{K_4}$ は Klebanov–Tarnopolsky / Carrozza–Tanasa 型四面体 4 次不変量）。一方、八元数 $\mathbb{O}$ 領域では四面体勾配が $\mathbb{O}$ を崩すのに対し、216 変種中で $\mathbb{O}$ を結晶として残すのは 10 変種（6 同値類）のみで、$\mathrm{Tri}$ はその一つ。
\end{itemize}
\end{tcolorbox}

% ---- L2: Schur-Casimir & Cascade ----
\begin{tcolorbox}[indigobox,title={2. $\Lambda^3$ ヤコビ相（$\lambda < 0$）：シュア・カシミール定理と全 6 段 [A, C, D]}]
任意のコンパクト単純リー代数結晶 $\mathrm{Tri}(f) = -\frac{h^\vee}{2}f$（単位球面上で $\lambda = -\frac{1}{2d} < 0$）まわりの計量変形 $S \in R \subset \mathrm{Sym}^2(\mathfrak{g})$ の接空間乗数は厳密に
\begin{center}
{\eqfont $\displaystyle \mu(R) = 3 - \frac{C_2(R)}{h^\vee(\mathfrak{g})}, \qquad \text{不安定条件：} C_2(R) < 2\,h^\vee(\mathfrak{g})$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{リッチ流とのちょうど 2 倍の閾値差 [A, C]}：速報 A [A] が等質リッチ流を直接線形化して得た閾値 $C_2 < h^\vee$ に対し $\mathrm{Tri}$ はちょうど 2 倍。$E_8 \to E_7 \to E_6 \to SO(10) \to SU(5) \to SU(3)\times SU(2)\times U(1) \to SU(2)$ の\textbf{全 6 段}がリッチ流安定／中立・$\mathrm{Tri}$ 不安定の「Tri 独自不安定帯（$h^\vee \le C_2 < 2h^\vee$）」に入る。
  \item \textbf{$E_8\,\Lambda^3$（約 251 万次元）の最大乗数確定 [D]}：ARPACK により計量型以外の反対称方向を含めても上位 8 個すべて $\mu = 7/5$（$\mathbf{3875}$ 表現）であることを確定。ブロック閉包内の非線形発展では単一因子へ 100\% 勝者総取り [C]。
\end{itemize}
\end{tcolorbox}

% ---- L3: Anti-Jacobi & Fibonacci Flat Family ----
\begin{tcolorbox}[tealbox,title={3. $\Lambda^3$ 反ヤコビ相（$\lambda > 0$）：普遍定理とフィボナッチ平坦族 [F]}]
単純リー代数 $\mathfrak{h}$ と実表現 $V$ 上の 2 ブロック 3 形式 $T(x,y) = x\,f_{\mathfrak{h}^3} + y\,T_{\mathfrak{h}\wedge V\wedge V}$ に対し、
\begin{center}
{\smallfont $\displaystyle P_0 = -\frac{h^\vee}{2}x^3 - \frac{I_V}{2}y^3,\quad P_1 = -\frac{h^\vee}{2}xy^2 + \Big(\frac{h^\vee}{2}-C_2(V)\Big)y^3,\quad \frac{h^\vee}{2}r^3 - \frac{h^\vee}{2}r^2 + \Big(\frac{h^\vee}{2}-C_2\Big)r + \frac{I_V}{2} = 0$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=4pt]
  \item \textbf{$G_2$ 3 形式と $E_8$ 3 分解の統一}：$r=x/y<0$ が条件 $h^\vee r_0^3 + I_V > 0$（$r_0=1-2C_2/h^\vee$）のもとで $\lambda > 0$ 結晶を与える。$G_2$ 3 形式 $\varphi$（$k=1, +1/14$）と $E_8$ 3 分解（$k=28, 27, 10$）が同一方程式に 8 桁一致（残差 $10^{-18}$–$0$）。
  \item \textbf{1 脚平坦（等長）条件とフィボナッチ族}：$r=-I_V/h^\vee,\; C_2 = I_V(I_V+h^\vee)/(2h^\vee)$。$SU(N)\oplus k(\mathbf{N}+\bar{\mathbf{N}})$ では $k^2+Nk-(N^2-1)=0$ となり、Gessel (1972) より $(N,k)=(F_{2m+1},F_{2m})=(2,1),(5,3),(13,8),\dots$ が無限族を与える。第 2 項 54D 結晶（$\lambda=+1/162$）を実テンソルで直接検証（残差 $\sim 10^{-18}$、平坦度 $1.000000000000$）。
\end{itemize}
\vspace{3mm}
\centering
\includegraphics[width=0.97\linewidth]{fig_rapidF_universal_curve_ja.png}\\[3mm]
\includegraphics[width=0.97\linewidth]{fig_rapidF_fibonacci_flat_ja.png}
\end{tcolorbox}

\end{minipage}\hfill
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

% ---- R1: Full Space Unit-Element Instability ----
\begin{tcolorbox}[amberbox,title={4. 全空間 $\mathbb{R}^{N^3}$ の最強不安定方向＝単位元型 $v_a\delta_{bc}$ [D]}]
$\Lambda^3$ の外へ解放すると、単純リー代数も $G_2$ 3 形式も「単位元を獲得する方向 $v_a\delta_{bc}$」へ最も強く不安定になる。
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{$E_8$ 全空間（1,525 万次元）}：最大乗数 $+2.120867$（単位元型占有率 81.3\%）、第 2 モード $-2.014540$（99.8\%）。$G_2$ 3 形式 $\varphi$ では $-2.621820$ と $+2.288487$ がともに\textbf{100\% 単位元型}。
  \item \textbf{$\kappa$ 結合の符号規約}：非整列規約 A では $\mu_\kappa = (1-\kappa-\kappa\mu)/(1-2\kappa)$ で $\mu>1$ と $\mu<1$ の安定性が反転する。実際、規約 A の反復で $su(3)$ 近傍から $G_2$ 3 形式（$+1/14$）や $E_8$ 分解の $\lambda > 0$ 結晶への到達が観測された。単純 $\kappa$ 混合では規約 A・B・C とも 2 単純因子の共存窓は開かない。
\end{itemize}
\vspace{5mm}
\centering
\includegraphics[width=0.95\linewidth]{fig_rapidD_unit_element_share_ja.png}
\vspace{2mm}
\end{tcolorbox}

% ---- R2: Octonion Power-Law & Saddle ----
\begin{tcolorbox}[indigobox,title={5. $\varphi \to \mathbb{O}$ の $\tau^{-1/2}$ 収束と全空間での八元数の鞍点性 [E]}]
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{有理数スペクトル}：八元数 $\mathbb{O}$ の周期 2 軌道まわりの $D(F^2)$ 乗数（512 次元）は $25/9\,(\times 28: 2\cdot\mathbf{7}+\mathbf{14})$、$1\,(\times 210)$、$1/9\,(\times 273)$、$0\,(\times 1)$。中立 210 のうち 70 は $GL(8)\times O(8)$ 軌道（族 $\mathbb{O}_s$ を含む）。不安定 28 方向は非ゼロ 64 マス上で重み 0（第 1 速報の欠陥自己修復と整合）。
  \item \textbf{厳密べき乗収束（非ロック）}：$G_2$ 不変 $V_5$ の中心多様体 3 次係数 $c = 512/21$（80 桁一致）より
  \begin{center}
  {\eqfont $\displaystyle d(\tau) \simeq \frac{\sqrt{42}}{32}\,\tau^{-1/2} = 0.2025231\ldots\,\tau^{-1/2}$}
  \end{center}
  $10^7$ ステップでべき指数 $-0.500$ を確認。有限ステップではロックしない。
  \item \textbf{全空間での鞍点性}：$G_2$ を破る揺らぎ $\eta$（9 例すべて）で、積表付近に $\tau^* \approx \ln(1/\eta)/\ln(5/3)$（実測傾き $1.954$ vs 理論 $1.958$）滞在したのち、階数 1 固定点（実数 $\mathbb{R}$ 型 $e_{000}$）へ落下。
\end{itemize}
\vspace{3mm}
\centering
\includegraphics[width=0.49\linewidth]{fig_rapidE_power_law_ja.png}\hfill
\includegraphics[width=0.49\linewidth]{fig_rapidE_g2_breaking_ja.png}
\end{tcolorbox}

% ---- R3: Open Math Problems & DOIs ----
\begin{tcolorbox}[navybox,title={6. 純粋数学としての残課題と公開論文・再現リポジトリ（速報 A〜F）},after skip=0mm]
\smallfont
\textbf{未解決の数学的課題}：① $\mathbb{O}$ まわり対称性外の中立 140 方向の非線形挙動、② $25/9$ と $\varphi$ の $-5/3$ の関係、③ $c=512/21$ の記号証明、④ 54D 平坦結晶の全空間スペクトル、⑤ 物理的解釈（時空・複数ゲージ共存）は本パネルから分離し【仮説・検証待ち】として別報で検証。\\[4mm]
\noindent
\begin{minipage}[c]{0.76\linewidth}
\renewcommand{\arraystretch}{1.18}
\begin{tabular}{@{}ll@{}}
\toprule
\textbf{速報} & \textbf{Zenodo Version DOI（CC BY 4.0）} \\
\midrule
\textbf{速報 A}（シュア・カシミール定理・$E_8$） & \texttt{10.5281/zenodo.24672928} \\
\textbf{速報 B}（四面体 $K_4$・メロン型・216 変種） & \texttt{10.5281/zenodo.24672930} \\
\textbf{速報 C}（大統一 6 段・勝者総取り・3 倍角） & \texttt{10.5281/zenodo.24675250} \\
\textbf{速報 D}（$E_8$ 全空間・単位元・$\kappa$・$G_2\,\varphi$） & \texttt{10.5281/zenodo.24688106} \\
\textbf{速報 E}（$\varphi\to\mathbb{O}$ $\tau^{-1/2}$・$GL\times O$・鞍点） & \texttt{10.5281/zenodo.24704978} \\
\textbf{速報 F}（反ヤコビ普遍定理・フィボナッチ平坦族） & \texttt{10.5281/zenodo.24704980} \\
\midrule
\textbf{本総括論文}（速報 A〜F 総括・本ポスター所収） & \texttt{10.5281/zenodo.24706119} \\
\bottomrule
\end{tabular}
\end{minipage}\hfill
\begin{minipage}[c]{0.21\linewidth}
\centering
\includegraphics[width=0.70\linewidth]{qr_zenodo_24706118.png}\\
{\fontsize{15}{19}\selectfont\color{MutedText} 総括論文（Zenodo）}\\[2mm]
\includegraphics[width=0.70\linewidth]{qr_github_repo.png}\\
{\fontsize{15}{19}\selectfont\color{MutedText} GitHub 全コード}
\end{minipage}
\end{tcolorbox}

\end{minipage}
\end{document}
"""

EN_TEX = r"\documentclass[10pt]{article}" + r"\usepackage{luatexja}" + PREAMBLE_COMMON + r"""
\begin{document}
\color{DarkText}

% ==================== HEADER ====================
\begin{tcolorbox}[enhanced,colback=Navy,colframe=Navy,arc=6mm,left=12mm,right=12mm,top=10mm,bottom=10mm,after skip=10mm]
{\fontsize{38}{48}\selectfont\bfseries\color{white}
Unified Pure-Mathematical Structures of the 3D Triangle-Loop Product $\mathrm{Tri}(T)$}\\[4mm]
{\fontsize{23.5}{32}\selectfont\color{Gold}\bfseries
--- Schur--Casimir Theorem, $2\times$ Ricci-Flow Gap, Tetrahedral Gradient, Unit-Element Instability, $GL(N)\times O(N)$, Anti-Jacobi Crystals \& Fibonacci Flat Family (Rapid Reports A--F) ---}\\[6mm]
{\fontsize{20.5}{27}\selectfont\color{white}
\textbf{Noriaki Kihara} (WF System Co., Ltd.) \quad ORCID: 0009-0004-6753-4020 \quad Dec 1, 2026 \quad
\badge{Teal}{Pure Math \& Exact Theorems} \ \badge{Steel}{Zero Randomness, Residuals $10^{-17}$--$0$}}
\end{tcolorbox}

% ==================== TOP FULL-WIDTH UNIFIED MAP ====================
\begin{tcolorbox}[navybox,title={0. Global Map: Three Phases Unified by the Single Cubic Self-Contraction $\mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}T_{qjr}T_{rpk}$},after skip=11mm]
\centering
\includegraphics[width=0.99\linewidth]{fig_poster_math_AF_unified_map_en.png}
\end{tcolorbox}

% ==================== TWO COLUMNS ====================
\noindent
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

% ---- L1 ----
\begin{tcolorbox}[posterbox,title={1. Definition, Tetrahedral Gradient Identity \& $GL(N)\times O(N)$ Symmetry [B, E]}]
\begin{center}
{\eqfont $\displaystyle \mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F}$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{Exact Symmetry [Prop. 1, E]}: For any $X \in GL(N)$ and $Y \in O(N)$, $g = X \otimes Y \otimes X^{-\mathsf{T}}$ commutes with $\mathrm{Tri}$ (indices 1 \& 3 form a dual pair; only index 2 is metric). Preserving $\Lambda^3$ restricts to $X = cY$ ($g = Y^{\otimes 3}$), reducing symmetry to $O(N)$ inside $\Lambda^3$.
  \item \textbf{Tetrahedral Tensor Model Identity [B]}: On $\Lambda^3$, $\nabla I_{K_4}(T) = 4\,\mathrm{Tri}(T)$ identically (Klebanov--Tarnopolsky / Carrozza--Tanasa quartic invariant). Yet on octonions $\mathbb{O}$, $\nabla I_{K_4}$ breaks $\mathbb{O}$, whereas only 10 of 216 triangle-loop variants (6 equivalence classes, including $\mathrm{Tri}$) preserve $\mathbb{O}$ as a crystal.
\end{itemize}
\end{tcolorbox}

% ---- L2 ----
\begin{tcolorbox}[indigobox,title={2. $\Lambda^3$ Jacobi Phase ($\lambda < 0$): Schur--Casimir Theorem \& 6-Step Cascade [A, C, D]}]
For metric deformations $S \in R \subset \mathrm{Sym}^2(\mathfrak{g})$ around any simple Lie-algebra crystal $\mathrm{Tri}(f) = -\frac{h^\vee}{2}f$ ($\lambda = -\frac{1}{2d} < 0$ on unit sphere),
\begin{center}
{\eqfont $\displaystyle \mu(R) = 3 - \frac{C_2(R)}{h^\vee(\mathfrak{g})}, \qquad \text{instability: } C_2(R) < 2\,h^\vee(\mathfrak{g})$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{Factor-of-Two Gap with Ricci Flow [A, C]}: Direct linearization of homogeneous Ricci flow in Rapid A [A] gives $C_2 < h^\vee$; $\mathrm{Tri}$ doubles the threshold. All \textbf{six cascade steps} $E_8 \to E_7 \to E_6 \to SO(10) \to SU(5) \to SU(3)\times SU(2)\times U(1) \to SU(2)$ lie in the Tri-only band $h^\vee \le C_2 < 2h^\vee$.
  \item \textbf{$E_8\,\Lambda^3$ (2.51M dim) Maximum Proven [D]}: ARPACK confirms all top-8 multipliers in $\Lambda^3(\mathfrak{e}_8)$ equal $7/5$ ($\mathbf{3875}$). Block-closure nonlinear evolution yields 100\% winner-take-all to single factors [C].
\end{itemize}
\end{tcolorbox}

% ---- L3 ----
\begin{tcolorbox}[tealbox,title={3. $\Lambda^3$ Anti-Jacobi Phase ($\lambda > 0$): Universal Cubic \& Fibonacci Flat Family [F]}]
For any simple $\mathfrak{h}$ with real representation $V$ and 2-block 3-form $T(x,y) = x\,f_{\mathfrak{h}^3} + y\,T_{\mathfrak{h}\wedge V\wedge V}$,
\begin{center}
{\smallfont $\displaystyle P_0 = -\frac{h^\vee}{2}x^3 - \frac{I_V}{2}y^3,\quad P_1 = -\frac{h^\vee}{2}xy^2 + \Big(\frac{h^\vee}{2}-C_2(V)\Big)y^3,\quad \frac{h^\vee}{2}r^3 - \frac{h^\vee}{2}r^2 + \Big(\frac{h^\vee}{2}-C_2\Big)r + \frac{I_V}{2} = 0$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=4pt]
  \item \textbf{Unification of $G_2$ 3-Form \& $E_8$ Crystals}: Negative root $r=x/y<0$ gives $\lambda > 0$ iff $h^\vee r_0^3 + I_V > 0$ ($r_0=1-2C_2/h^\vee$). $G_2$ 3-form $\varphi$ ($k=1, +1/14$) and $E_8$ decompositions ($k=28, 27, 10$) match this single cubic to 8 digits (residuals $10^{-18}$--$0$).
  \item \textbf{1-Leg Flat (Isometric) Classification}: Flat Gram matrix requires $r=-I_V/h^\vee$ and $C_2 = I_V(I_V+h^\vee)/(2h^\vee)$. For $SU(N)\oplus k(\mathbf{N}+\bar{\mathbf{N}})$, $k^2+Nk-(N^2-1)=0$, solved exclusively by Fibonacci pairs $(N,k)=(F_{2m+1},F_{2m})=(2,1),(5,3),(13,8),\dots$ (Gessel 1972). The 54D crystal $(5,3)$ ($\lambda=+1/162$) is verified directly (residual $\sim 10^{-18}$, flatness $1.000000000000$).
\end{itemize}
\vspace{3mm}
\centering
\includegraphics[width=0.92\linewidth]{fig_rapidF_universal_curve_en.png}\\[3mm]
\includegraphics[width=0.92\linewidth]{fig_rapidF_fibonacci_flat_en.png}
\end{tcolorbox}

\end{minipage}\hfill
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

% ---- R1 ----
\begin{tcolorbox}[amberbox,title={4. Full Space $\mathbb{R}^{N^3}$: Strongest Mode = Unit-Element Direction $v_a\delta_{bc}$ [D]}]
Outside $\Lambda^3$, both Lie-algebra crystals and $G_2$ 3-form $\varphi$ are most unstable toward acquiring a real unit element $v_a\delta_{bc}$.
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{$E_8$ Full Space (15.25M dim)}: Top multiplier $+2.120867$ (81.3\% unit-element span), second $-2.014540$ (99.8\%). For $G_2$ 3-form $\varphi$, both top modes ($-2.621820, +2.288487$) lie \textbf{100\%} in the unit-element span.
  \item \textbf{$\kappa$-Coupling Sign Conventions}: Under non-aligned Conv.\ A, $\mu_\kappa = (1-\kappa-\kappa\mu)/(1-2\kappa)$ swaps stability across $\mu=1$; empirically, Conv.\ A iteration reaches $G_2$ 3-form ($+1/14$) from near $su(3)$ and $\lambda>0$ crystals in $E_8$ blocks. No coexistence window of two simple factors opens under Conv.\ A, B, or C.
\end{itemize}
\vspace{5mm}
\centering
\includegraphics[width=0.95\linewidth]{fig_rapidD_unit_element_share_en.png}
\vspace{2mm}
\end{tcolorbox}

% ---- R2 ----
\begin{tcolorbox}[indigobox,title={5. $\tau^{-1/2}$ Flow $\varphi \to \mathbb{O}$ and Full-Space Saddle Nature of $\mathbb{O}$ [E]}]
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item \textbf{Rational Spectrum}: Around the period-2 orbit of $\mathbb{O}$, $D(F^2)$ (512D) has exact rational multipliers $25/9\,(\times 28: 2\cdot\mathbf{7}+\mathbf{14})$, $1\,(\times 210)$, $1/9\,(\times 273)$, $0\,(\times 1)$. Of 210 neutral modes, 70 span the $GL(8)\times O(8)$ orbit (including family $\mathbb{O}_s$). Unstable 28 modes have zero weight on the 64 nonzero entries of $\mathbb{O}$ (consistent with Rapid Report 1).
  \item \textbf{Exact Power-Law Approach (No Finite Lock)}: On the $G_2$-invariant $V_5$ centre manifold, cubic coefficient $c = 512/21$ (80-digit match) yields
  \begin{center}
  {\eqfont $\displaystyle d(\tau) \simeq \frac{\sqrt{42}}{32}\,\tau^{-1/2} = 0.2025231\ldots\,\tau^{-1/2}$}
  \end{center}
  verified to $10^7$ steps (exponent $-0.500$). No locking occurs in finite steps.
  \item \textbf{Full-Space Saddle}: Any $G_2$-breaking perturbation $\eta$ (all 9 cases) stays near $\mathbb{O}$ for $\tau^* \approx \ln(1/\eta)/\ln(5/3)$ (slope $1.954$ vs $1.958$), then drops to a rank-1 crystal ($e_{000}$, reals $\mathbb{R}$).
\end{itemize}
\vspace{3mm}
\centering
\includegraphics[width=0.49\linewidth]{fig_rapidE_power_law_en.png}\hfill
\includegraphics[width=0.49\linewidth]{fig_rapidE_g2_breaking_en.png}
\end{tcolorbox}

% ---- R3 ----
\begin{tcolorbox}[navybox,title={6. Open Mathematical Questions \& Published Rapid Reports A--F},after skip=0mm]
\smallfont
\textbf{Open Questions}: (1) Nonlinear fate of the 140 non-symmetry neutral modes around $\mathbb{O}$; (2) algebraic link between $25/9$ and $-5/3$ of $\varphi$; (3) symbolic proof of $c=512/21$; (4) full-space spectrum of the 54D flat crystal; (5) physical interpretations (spacetime, multi-gauge coexistence) remain strictly separated as [Hypothesis / Pending].\\[4mm]
\noindent
\begin{minipage}[c]{0.76\linewidth}
\renewcommand{\arraystretch}{1.18}
\begin{tabular}{@{}ll@{}}
\toprule
\textbf{Report} & \textbf{Zenodo Version DOI (CC BY 4.0)} \\
\midrule
\textbf{Rapid A} (Schur--Casimir Theorem, $E_8$) & \texttt{10.5281/zenodo.24672928} \\
\textbf{Rapid B} (Tetrahedral $K_4$, Melonic, 216 Variants) & \texttt{10.5281/zenodo.24672930} \\
\textbf{Rapid C} (6-Step GUT Band, Winner-Take-All) & \texttt{10.5281/zenodo.24675250} \\
\textbf{Rapid D} ($E_8$ Full Space, Unit Element, $G_2\,\varphi$) & \texttt{10.5281/zenodo.24688106} \\
\textbf{Rapid E} ($\varphi\to\mathbb{O}$ $\tau^{-1/2}$, $GL\times O$, Saddle) & \texttt{10.5281/zenodo.24704978} \\
\textbf{Rapid F} (Anti-Jacobi Cubic, Fibonacci Flat) & \texttt{10.5281/zenodo.24704980} \\
\midrule
\textbf{This synthesis} (Rapid A--F, incl.\ this poster) & \texttt{10.5281/zenodo.24706119} \\
\bottomrule
\end{tabular}
\end{minipage}\hfill
\begin{minipage}[c]{0.21\linewidth}
\centering
\includegraphics[width=0.70\linewidth]{qr_zenodo_24706118.png}\\
{\fontsize{15}{19}\selectfont\color{MutedText} Synthesis (Zenodo)}\\[2mm]
\includegraphics[width=0.70\linewidth]{qr_github_repo.png}\\
{\fontsize{15}{19}\selectfont\color{MutedText} GitHub Code}
\end{minipage}
\end{tcolorbox}

\end{minipage}
\end{document}
"""


def compile_poster(name: str, tex_src: str, out_pdf: str, out_tex: str, out_png: str) -> None:
    tex_path = WORK / f"{name}.tex"
    tex_path.write_text(tex_src, encoding="utf-8")
    for run in (1, 2):
        res = subprocess.run(
            ["lualatex", "-interaction=nonstopmode", "-halt-on-error", f"{name}.tex"],
            cwd=WORK,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if res.returncode != 0:
            print(f"ERROR compiling {name} (run {run}):")
            for ln in res.stdout.splitlines():
                if ln.startswith("!") or "Error" in ln:
                    print(" ", ln)
            raise RuntimeError(f"lualatex failed for {name}")
    # Verify single page!
    pi = subprocess.run(["pdfinfo", str(WORK / f"{name}.pdf")], capture_output=True, text=True, check=True)
    pages = [ln for ln in pi.stdout.splitlines() if ln.startswith("Pages:")][0]
    shutil.copy2(tex_path, BASE / out_tex)
    shutil.copy2(WORK / f"{name}.pdf", BASE / out_pdf)
    subprocess.run(
        ["pdftoppm", "-png", "-r", "72", "-singlefile", str(WORK / f"{name}.pdf"), str(WORK / f"{name}_preview")],
        check=True,
    )
    shutil.copy2(WORK / f"{name}_preview.png", RES / out_png)
    print(f"OK: {out_pdf} ({pages}, {(BASE / out_pdf).stat().st_size} bytes) + {out_png}")


def main() -> None:
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    figs = [
        "fig_poster_math_AF_unified_map_ja.png",
        "fig_poster_math_AF_unified_map_en.png",
        "fig_rapidD_unit_element_share_ja.png",
        "fig_rapidD_unit_element_share_en.png",
        "fig_rapidE_power_law_ja.png",
        "fig_rapidE_power_law_en.png",
        "fig_rapidE_g2_breaking_ja.png",
        "fig_rapidE_g2_breaking_en.png",
        "fig_rapidF_universal_curve_ja.png",
        "fig_rapidF_universal_curve_en.png",
        "fig_rapidF_fibonacci_flat_ja.png",
        "fig_rapidF_fibonacci_flat_en.png",
        "qr_github_repo.png",
        "qr_zenodo_24706118.png",
    ]
    for f in figs:
        shutil.copy2(RES / f, WORK / f)

    compile_poster(
        "poster_math_AF_ja",
        JA_TEX,
        "ポスター_三角形ループ積の純粋数学構造A-F総括_A0縦_20261201_ja.pdf",
        "ポスター_三角形ループ積の純粋数学構造A-F総括_A0縦_20261201_ja.tex",
        "preview_poster_math_AF_A0_20261201_ja.png",
    )
    compile_poster(
        "poster_math_AF_en",
        EN_TEX,
        "poster_triangle_loop_pure_math_AF_synthesis_A0_20261201_en.pdf",
        "poster_triangle_loop_pure_math_AF_synthesis_A0_20261201_en.tex",
        "preview_poster_math_AF_A0_20261201_en.png",
    )


if __name__ == "__main__":
    main()
