#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文「引き込みが要求する対称性」の A0 縦型ポスター（日英）。
先に build_poster_hexagon_assets_20261202.py で図と QR を作っておく。
LuaLaTeX（2 回）でビルドし、PDF・TeX と 72dpi プレビュー PNG を保存する。1 ページであることを確かめる。

使い方: /usr/bin/python3 build_poster_hexagon_20261202.py
"""
from pathlib import Path
import shutil
import subprocess
import tempfile

BASE = Path(__file__).resolve().parent
RES = BASE / "results"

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
    enhanced, colback=LightBg, colframe=Steel, boxrule=2.2pt, arc=5mm,
    left=7mm,right=7mm,top=6.8mm,bottom=6.8mm, toptitle=4.8mm,bottomtitle=4.8mm,
    coltitle=white, colbacktitle=Steel, fonttitle=\fontsize{24.5}{29.5}\selectfont\bfseries,
    before skip=0mm, after skip=11.5mm,
  },
  indigobox/.style={posterbox,colback=IndigoBg,colframe=Indigo,colbacktitle=Indigo},
  tealbox/.style={posterbox,colback=TealBg,colframe=Teal,colbacktitle=Teal},
  amberbox/.style={posterbox,colback=AmberBg,colframe=AmberDark,colbacktitle=AmberDark},
  navybox/.style={posterbox,colback=white,colframe=Navy,colbacktitle=Navy},
}

\newcommand{\bodyfont}{\fontsize{24.6}{35}\selectfont\raggedright}
\newcommand{\smallfont}{\fontsize{21.6}{30}\selectfont\raggedright}
\newcommand{\eqfont}{\fontsize{27}{35}\selectfont}
\newcommand{\fourfont}{\fontsize{26.5}{38}\selectfont\raggedright}
\newcommand{\foureqfont}{\fontsize{33}{42}\selectfont}
\newcommand{\foursmallfont}{\fontsize{25}{35}\selectfont}
\newcommand{\claimfont}{\fontsize{29}{41}\selectfont}
\newcommand{\badge}[2]{\tcbox[on line,arc=2.5mm,colback=#1,colframe=#1,left=3.5mm,right=3.5mm,top=1.2mm,bottom=1.2mm,boxrule=0pt]{\textcolor{white}{\fontsize{18}{22}\selectfont\bfseries #2}}}
"""

JA_TEX = r"\documentclass[10pt]{ltjsarticle}" + PREAMBLE_COMMON + r"""
\renewcommand{\bodyfont}{\fontsize{24.6}{35}\selectfont\raggedright}
\renewcommand{\smallfont}{\fontsize{22.8}{32}\selectfont\raggedright}
\renewcommand{\fourfont}{\fontsize{30}{43}\selectfont\raggedright}
\renewcommand{\foureqfont}{\fontsize{38}{48}\selectfont}
\renewcommand{\foursmallfont}{\fontsize{28}{39}\selectfont}
\begin{document}
\color{DarkText}

\begin{tcolorbox}[enhanced,colback=Navy,colframe=Navy,arc=6mm,left=12mm,right=12mm,top=10mm,bottom=10mm,after skip=10mm]
{\fontsize{44}{56}\selectfont\bfseries\color{white}
引き込みが要求する対称性}\\[4mm]
{\fontsize{27}{36}\selectfont\color{Gold}\bfseries
三角形ループのテンソル写像の鞍型特異点と、リー代数・黄金数体・八元数の必然的な接続}\\[6mm]
{\fontsize{21}{28}\selectfont\color{white}
\textbf{木原 範昭}（株式会社WFシステム）\quad ORCID: 0009-0004-6753-4020 \quad 2026年12月2日 \quad
\badge{Teal}{Zenodo 10.5281/zenodo.24734461} \ \badge{Steel}{乱数なし・全計算と全プログラムを公開}}
\end{tcolorbox}

\begin{tcolorbox}[amberbox,title={主張}]
\claimfont
標準理論は多くの対称性を公理として置いており、なぜそれらを要求するのかは説明していない。本研究では、\textbf{極めて対称性の高い初期状態に極めて僅かな破れがある場合に起こる引き込みの条件が、結果として特定の対称性を要求する}ことを発見した。標準理論が要請する対称性は、引き込みの条件を満たす対称性の一つに含まれる。それだけが選ばれるのか、それが選ばれた結果の世界が我々の時空なのかは、今後の課題である。\\[3mm]
さらにこの発見の過程で、これまで別々の理論体系であった\textbf{リー代数の表現論、黄金数の体 $\mathbb Q(\sqrt5)$ の算術、八元数と例外群 $G_2$} が、この特異点では必然的に接続されることが分かった。
\end{tcolorbox}

\noindent
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

\begin{tcolorbox}[posterbox,title={1. 写像と鞍型の特異点：シードの谷には底がない（11.1–11.2 節）}]
\begin{center}
{\eqfont $\displaystyle \mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}T_{qjr}T_{rpk},\qquad F(T)=\frac{\mathrm{Tri}(T)}{\lVert\mathrm{Tri}(T)\rVert},\qquad G_\kappa=\mathrm{Norm}\big((1-\kappa)U+\kappa F(U)\big)$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item 八元数の積表、$G_2$ 3 形式、構造定数の結晶、54 次元の結晶は、どれも絶対値 1 を超える乗数をもつ\textbf{鞍型の特異点}である。
  \item 大きさ $\varepsilon$ のシードから出発すると、近くにとどまるステップ数は $n(\varepsilon)\approx\log_{10}(C/\varepsilon)/\log_{10}\rho$ で、傾きは最大の不安定な乗数 $\rho$ で決まる。測った傾きは $3.312$（予想 $3.322$）、$4.530$（$4.508$）、$7.661$（$7.600$）。
  \item 60 桁の計算で $\varepsilon=10^{-40}$ まで測り、\textbf{試した範囲で谷に底はない}。窓の幅は $\rho^{-n}$ 程度で、深い谷ほど窓は狭い。豊かな対称性は極めて小さいシードからだけ現れる。
\end{itemize}\par
\centering
\includegraphics[width=0.98\linewidth]{fig_poster_hexagon_seed_valley_ja.png}
\end{tcolorbox}

\begin{tcolorbox}[tealbox,title={2. 主結果：引き込みの条件は既約な三重項を要求する（11.5 節、命題 11.1）}]
$\mathfrak{su}(5)$ と $\mathbf5\oplus\bar{\mathbf5}$ の 3 つの複製から作る 54 次元の結晶 $U^*$ は、全空間 $\Lambda^3$ では乗数が 1 を超える向きと $-1$ 未満の向きをそれぞれ 120 本以上もつ鞍である。
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item $\mathfrak{su}(5)$ を要求すると、空間は 10 次元（表現論で $1+6+3$）に縮まり、乗数 $33/16>1$ の向きがちょうど 8 本残る。8 本は 3 つの複製に作用する $\mathfrak{su}(3)$ の\textbf{随伴表現}をなす。
  \item \textbf{命題 11.1}：複製の空間 $\mathbb R^3$ の実直交群 $G$ について、8 本がすべて消えるのは $G$ が $\mathbb R^3$ に\textbf{既約に作用するとき、かつそのときに限る}（Schur の補題）。そのとき残る乗数は $-21/8$ だけで、$0<\kappa<16/29$ で局所的に引き込む。
  \item 置換群 $S_3$ では複製の和の向きが 1 本残る。足りる最小の群は\textbf{正四面体群 $A_4$}（位数 12）で、ニュートリノ混合の模型で 3 世代の世代対称性として手で導入されてきた群である [13, 14]。
\end{itemize}\par
\centering
\includegraphics[width=0.98\linewidth]{fig_poster_hexagon_copy_symmetry_ja.png}
\end{tcolorbox}

\begin{tcolorbox}[indigobox,title={3. $m/n$ 型の無数の谷と、減衰 $\kappa$ の窓（11.3–11.4 節）}]
平坦な 2 ブロック結晶はフィボナッチ比 $k/N=1/2,3/5,8/13,\dots\to1/\phi$ にあり、平面の中の厳密な乗数は
\begin{center}
{\eqfont $\displaystyle g'(r^*)=-\frac{k(N+3k)}{Nk+1}\ \longrightarrow\ \tfrac12-\tfrac{3\sqrt5}{2}$}
\end{center}
谷は $\kappa<2/(1-g')$ で開く：$3/4,\ 16/29,\ 210/401,\ 715/1376,\ \dots\to(3\sqrt5-1)/11=0.518927630$（厳密）。\par
\centering
\includegraphics[width=0.80\linewidth]{fig_poster_hexagon_kappa_windows_ja.png}
\end{tcolorbox}

\end{minipage}\hfill
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

\begin{tcolorbox}[posterbox,title={4. 特異点で必然的につながる三つの体系：リー代数・$\mathbb Z[\phi]$・八元数（第 8 節、11.7 節）}]
\fourfont
\textbf{(i) リー代数の表現論から閉じた 3 次の写像へ（定理 8.1、証明）。} コンパクト単純リー代数 $\mathfrak h$ と実表現 $V$ で $T(x,y)=x\,f+y\,T_{\mathfrak h\wedge V\wedge V}$ とおくと、平面は $\mathrm{Tri}$ で閉じ、
\begin{center}{\foureqfont $\displaystyle P_0=-\tfrac{h^\vee}{2}x^3-\tfrac{I_V}{2}y^3,\qquad P_1=-\tfrac{h^\vee}{2}xy^2+\Big(\tfrac{h^\vee}{2}-C_2(V)\Big)y^3$}\end{center}
係数に現れるのは双対コクセター数 $h^\vee$、ダイキン指数 $I_V$、カシミール $C_2(V)$ だけである（$\sum_rT_rT_iT_r=(\tfrac{h^\vee}{2}-C_2(V))T_i$ による）。$T(r,1)$ が結晶（$\mathrm{Tri}\,T\propto T$）であるのは $P_0=rP_1$、すなわち
\begin{center}{\foureqfont $\displaystyle Q(r)=\tfrac{h^\vee}{2}r^3-\tfrac{h^\vee}{2}r^2+\Big(\tfrac{h^\vee}{2}-C_2(V)\Big)r+\tfrac{I_V}{2}=0$}\end{center}
のときであり（系 8.2。$Q(0)>0$ なので負の根が必ずある）、平面の中の力学は比 $r=x/y$ の写像 $g(r)=P_0(r,1)/P_1(r,1)$ になる。

\textbf{(ii) 平坦条件が整数の方程式になる（定理 8.3、命題 8.4、証明）。} 1 脚のグラム行列は $G|_{\mathfrak h}=(h^\vee r^2+I_V)\,I$、$G|_V=2C_2(V)\,I$。平坦 $G\propto I$ は $r=-I_V/h^\vee$、$C_2(V)=I_V(I_V+h^\vee)/(2h^\vee)$ と同値。$\mathfrak h=\mathfrak{su}(N)$、$V=k(\mathbf N\oplus\bar{\mathbf N})$（$h^\vee=N$、$I_V=k$、$C_2=\tfrac{N^2-1}{2N}$）を入れると
\begin{center}{\foureqfont $\displaystyle \frac{N^2-1}{2N}=\frac{k(k+N)}{2N}\iff N^2-Nk-k^2=1 .$}\end{center}
\emph{降下法による証明の要点}：$N^2-Nk-k^2=\pm1$、$N,k\ge1$ なら、$(N,k)=(1,1)$ か $k<N\le2k$ であり、後者では $(k,N-k)$ が符号を反転した小さい解になる。下っていくとすべての解は $(1,1)$ から $(N,k)\mapsto(N+k,N)$ で得られ、$(N,k)=(F_{n+1},F_n)$、符号は $(-1)^n$。値 $+1$ は $n=2m$ に限る。根は $r^*=-k/N$ で、平面の中の乗数は厳密に $g'(r^*)=-\tfrac{k(N+3k)}{Nk+1}=-\tfrac53,-\tfrac{21}{8},-\tfrac{296}{105},\dots$（命題 8.5）。

\textbf{(iii) これは黄金数の環のノルム方程式である。} $\phi=\tfrac{1+\sqrt5}{2}$ について $\mathrm N(a+b\phi)=a^2+ab-b^2$ なので
\begin{center}{\foureqfont $\displaystyle \mathrm N(N-k\phi)=N^2-Nk-k^2=1\iff N-k\phi=\phi^{-2m}=F_{2m+1}-F_{2m}\,\phi\quad(N,k\ge1)$}\end{center}
平坦な結晶は $\mathbb Z[\phi]$ のノルム 1 の単数とちょうど一対一に対応する：
\begin{center}{\foursmallfont\centering
$(N,k)=(2,1),\ (5,3),\ (13,8),\ (34,21),\ \dots$\qquad 親の代数 $\mathfrak{su}(N+k)=\mathfrak{su}(3),\ \mathfrak{su}(8),\ \mathfrak{su}(21),\ \dots$\\[1mm]
次元 $d=k(k+3N)=7,\ 54,\ 376,\ \dots$\qquad 固有値 $\lambda=\dfrac{N-k}{2k^2(k+3N)}=\dfrac1{14},\ \dfrac1{162},\ \dfrac{5}{6016},\ \dots$\par}\end{center}
力学の量も同じ体 $\mathbb Q(\sqrt5)$ に収束する：$r^*=-k/N\to-1/\phi$、$g'\to\tfrac12-\tfrac{3\sqrt5}{2}$、$\kappa$ の窓 $\to\tfrac{3\sqrt5-1}{11}$。

\textbf{(iv) 最初の単数は八元数である。} $(N,k)=(2,1)$（$\mathfrak{su}(3)\supset\mathfrak{su}(2)\oplus\mathfrak u(1)$、$d=7$）の平坦結晶を $\lVert T\rVert^2=42$ に正規化すると、$a\times b=T(a,b,\cdot)$ は $|a\times b|^2=|a|^2|b|^2-\langle a,b\rangle^2$ を満たす $\mathbb R^7$ の交叉積、すなわち虚の八元数の積の $G_2$ 3 形式になる（数値で確認）。そこから八元数の積表の向きにとったシードの谷は、写像が Clifford 関係で合成代数の中から選ぶ八元数の積表の周期 2 の軌道へ通じる。
\end{tcolorbox}

\begin{tcolorbox}[navybox,title={5. 支える結果}]
\smallfont
\begin{itemize}[leftmargin=1.1em,itemsep=4pt]
  \item \textbf{Clifford 選別}（証明）：実数の積表を固定、複素数を消去、四元数と八元数は厳密な周期 2、$\cos(T,\mathrm{Tri}\,T)=(n-2)/n$。
  \item \textbf{$\mathfrak{su}(2)$ の唯一性}：$\mathrm{Sym}^2\mathfrak g$ に $C_2<2h^\vee$ の成分をもたないのは $\mathfrak{su}(2)$ だけ（全コンパクト単純リー代数で証明）。力学的結論は 6 代数で厳密、他は条件付き。
  \item \textbf{八元数の積表の窓}：$\varepsilon^*\in[0.17720736,\,0.17721047]$ と $[0.33889678,\,0.33890273]$、大円の端 $\theta^*\in{}$ $[49.1825967171568^\circ,\,49.1825967176451^\circ]$（2 精度）。中心多様体の係数は厳密に $c=512/21$。
\end{itemize}\par
\centering
\includegraphics[width=0.52\linewidth]{fig_hexagon_4_ja.png}
\end{tcolorbox}

\begin{tcolorbox}[amberbox,title={6. 限界・未解決と公開情報},after skip=0mm]
\smallfont
\textbf{限界}：$\mathfrak{su}(5)$ は課したもので必要とは示していない。複製は $\mathbf5\oplus\bar{\mathbf5}$ で標準理論の 1 世代 $\bar{\mathbf5}\oplus\mathbf{10}$ ではない。引き込みは線形安定性による局所的なもの。谷の底がないのは試した範囲まで。乗数の公式 $\mu_R=3-C_2/h^\vee$ の一般証明はない。54 次元の鞍の指数は数えきれていない。\\[3mm]
\textbf{公開}：論文（英語版が基準、日本語訳）、LaTeX、Hexagon 投稿用アーカイブ、全プログラム・出力・図を Zenodo に公開。付録 C に採否を含む全計算を記録。\\[3mm]
\noindent
\begin{minipage}[c]{0.56\linewidth}
Concept DOI：\texttt{10.5281/zenodo.24734461}\\
Version DOI：\texttt{10.5281/zenodo.24734462}\\
GitHub：\texttt{WurabeSeiji/ai-chat-logs-open}\\[2mm]
{\fontsize{16}{21}\selectfont\color{MutedText} 計算と草稿は著者の指示のもとで Claude（Anthropic）と Antigravity（Google Gemini）を用いた。文章は主に AI が生成し、著者が理解している範囲は著者自身の見積もりで約 30\%。}
\end{minipage}\hfill
\begin{minipage}[c]{0.42\linewidth}
\centering
\begin{tabular}{@{}c@{\hspace{4mm}}c@{}}\includegraphics[width=0.46\linewidth]{qr_zenodo_24734461.png} & \includegraphics[width=0.46\linewidth]{qr_github_repo.png}\\{\fontsize{15}{19}\selectfont\color{MutedText} 論文（Zenodo）} & {\fontsize{15}{19}\selectfont\color{MutedText} GitHub 全コード}\end{tabular}
\end{minipage}
\end{tcolorbox}

\end{minipage}
\end{document}
"""

EN_TEX = r"\documentclass[10pt]{article}" + r"\usepackage{luatexja}" + PREAMBLE_COMMON + r"""
\renewcommand{\bodyfont}{\fontsize{21.4}{30.2}\selectfont\raggedright}
\renewcommand{\smallfont}{\fontsize{19}{26.4}\selectfont\raggedright}
\renewcommand{\fourfont}{\fontsize{24.8}{35}\selectfont\raggedright}
\renewcommand{\foureqfont}{\fontsize{31}{40}\selectfont}
\renewcommand{\foursmallfont}{\fontsize{22.5}{31}\selectfont}
\begin{document}
\color{DarkText}

\begin{tcolorbox}[enhanced,colback=Navy,colframe=Navy,arc=6mm,left=12mm,right=12mm,top=10mm,bottom=10mm,after skip=10mm]
{\fontsize{44}{56}\selectfont\bfseries\color{white}
Symmetry Required by Attraction}\\[4mm]
{\fontsize{26}{35}\selectfont\color{Gold}\bfseries
Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions}\\[6mm]
{\fontsize{20.5}{27}\selectfont\color{white}
\textbf{Noriaki Kihara} (WF System Co., Ltd.) \quad ORCID: 0009-0004-6753-4020 \quad Dec 2, 2026 \quad
\badge{Teal}{Zenodo 10.5281/zenodo.24734461} \ \badge{Steel}{No random numbers, all computations and code public}}
\end{tcolorbox}

\begin{tcolorbox}[amberbox,title={Claim}]
\claimfont
The Standard Model places its many symmetries as axioms and does not explain why it requires them. We discover that \textbf{when an initial state of extremely high symmetry carries an extremely small breaking, the condition for it to be attracted back requires, as a result, a specific symmetry}. The symmetry required by the Standard Model is contained in one of the symmetries under which the attraction condition is met. Whether it alone is selected, and whether the world that results from its selection is our spacetime, are left for future work.\\[3mm]
In the course of this discovery we found that three theoretical systems that have so far been separate, \textbf{the representation theory of Lie algebras, the arithmetic of the golden field $\mathbb Q(\sqrt5)$, and the octonions with the exceptional group $G_2$}, are necessarily connected at these singularities.
\end{tcolorbox}

\noindent
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

\begin{tcolorbox}[posterbox,title={1. The map and saddle-type singularities: seed valleys without bottom (Secs. 11.1--11.2)}]
\begin{center}
{\eqfont $\displaystyle \mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}T_{qjr}T_{rpk},\qquad F(T)=\frac{\mathrm{Tri}(T)}{\lVert\mathrm{Tri}(T)\rVert},\qquad G_\kappa=\mathrm{Norm}\big((1-\kappa)U+\kappa F(U)\big)$}
\end{center}
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item The octonion table, the $G_2$ 3-form, the structure-constant crystals and the 54-dimensional crystal are all \textbf{saddle-type singularities}, with multipliers of absolute value above one.
  \item From a seed of size $\varepsilon$ the iteration stays near them for $n(\varepsilon)\approx\log_{10}(C/\varepsilon)/\log_{10}\rho$ steps, the slope fixed by the largest unstable multiplier $\rho$. Measured slopes: $3.312$ (predicted $3.322$), $4.530$ ($4.508$), $7.661$ ($7.600$).
  \item Measured down to $\varepsilon=10^{-40}$ in 60-digit arithmetic: \textbf{no bottom in the tested ranges}. The window width is of order $\rho^{-n}$, so deep valleys have narrow windows. Rich symmetry appears only from extremely small seeds.
\end{itemize}\par
\centering
\includegraphics[width=0.98\linewidth]{fig_poster_hexagon_seed_valley_en.png}
\end{tcolorbox}

\begin{tcolorbox}[tealbox,title={2. Main result: attraction requires an irreducible triplet (Sec. 11.5, Prop. 11.1)}]
The 54-dimensional crystal $U^*$ made of $\mathfrak{su}(5)$ and three copies of $\mathbf5\oplus\bar{\mathbf5}$ is a saddle in the full space $\Lambda^3$, with at least 120 multipliers above $1$ and at least 120 below $-1$.
\begin{itemize}[leftmargin=1.1em,itemsep=5pt]
  \item Requiring $\mathfrak{su}(5)$ reduces the space to 10 dimensions (representation theory: $1+6+3$); exactly eight directions with multiplier $33/16>1$ remain. They form the \textbf{adjoint representation} of $\mathfrak{su}(3)$ acting on the three copies.
  \item \textbf{Proposition 11.1}: for a real orthogonal group $G$ of the copy space $\mathbb R^3$, all eight are removed \textbf{if and only if $G$ acts irreducibly on $\mathbb R^3$} (Schur's lemma). The only multiplier left is then $-21/8$, and $U^*$ is locally attracting for $0<\kappa<16/29$.
  \item The permutation group $S_3$ leaves the direction of the sum of the copies. The smallest group that suffices is the \textbf{tetrahedral group $A_4$} (order 12), the group introduced by hand as a family symmetry of three generations in models of neutrino mixing [13, 14].
\end{itemize}\par
\centering
\includegraphics[width=0.98\linewidth]{fig_poster_hexagon_copy_symmetry_en.png}
\end{tcolorbox}

\begin{tcolorbox}[indigobox,title={3. Infinitely many $m/n$ valleys and the windows of the damping $\kappa$ (Secs. 11.3--11.4)}]
The flat two-block crystals sit at the Fibonacci ratios $k/N=1/2,3/5,8/13,\dots\to1/\phi$, with the exact in-plane multiplier
\begin{center}
{\eqfont $\displaystyle g'(r^*)=-\frac{k(N+3k)}{Nk+1}\ \longrightarrow\ \tfrac12-\tfrac{3\sqrt5}{2}$}
\end{center}
A valley opens for $\kappa<2/(1-g')$: $3/4,\ 16/29,\ 210/401,\ 715/1376,\ \dots\to(3\sqrt5-1)/11=0.518927630$ (exact).\par
\centering
\includegraphics[width=0.52\linewidth]{fig_poster_hexagon_kappa_windows_en.png}
\end{tcolorbox}

\end{minipage}\hfill
\begin{minipage}[t]{0.488\textwidth}
\vspace{0pt}\bodyfont

\begin{tcolorbox}[posterbox,title={4. Three systems necessarily joined: Lie algebras, $\mathbb Z[\phi]$, octonions (Secs. 8, 11.7)}]
\fourfont
\textbf{(i) From Lie representation theory to a closed cubic map (Theorem 8.1, proved).} For a compact simple $\mathfrak h$ and a real representation $V$, with $T(x,y)=x\,f+y\,T_{\mathfrak h\wedge V\wedge V}$ the plane is closed under $\mathrm{Tri}$:
\begin{center}{\foureqfont $\displaystyle P_0=-\tfrac{h^\vee}{2}x^3-\tfrac{I_V}{2}y^3,\qquad P_1=-\tfrac{h^\vee}{2}xy^2+\Big(\tfrac{h^\vee}{2}-C_2(V)\Big)y^3$}\end{center}
Only the dual Coxeter number $h^\vee$, the Dynkin index $I_V$ and the Casimir $C_2(V)$ enter (via $\sum_rT_rT_iT_r=(\tfrac{h^\vee}{2}-C_2(V))T_i$). $T(r,1)$ is a crystal ($\mathrm{Tri}\,T\propto T$) iff $P_0=rP_1$, i.e.
\begin{center}{\foureqfont $\displaystyle Q(r)=\tfrac{h^\vee}{2}r^3-\tfrac{h^\vee}{2}r^2+\Big(\tfrac{h^\vee}{2}-C_2(V)\Big)r+\tfrac{I_V}{2}=0$}\end{center}
(Corollary 8.2; $Q(0)>0$, so a negative root always exists), and the dynamics inside the plane is the ratio map $g(r)=P_0(r,1)/P_1(r,1)$, $r=x/y$.

\textbf{(ii) Flatness becomes an integer equation (Theorem 8.3, Proposition 8.4, proved).} The one-leg Gram matrix is $G|_{\mathfrak h}=(h^\vee r^2+I_V)I$, $G|_V=2C_2(V)I$; $G\propto I$ iff $r=-I_V/h^\vee$ and $C_2(V)=I_V(I_V+h^\vee)/(2h^\vee)$. For $\mathfrak h=\mathfrak{su}(N)$, $V=k(\mathbf N\oplus\bar{\mathbf N})$ ($h^\vee=N$, $I_V=k$, $C_2=\tfrac{N^2-1}{2N}$):
\begin{center}{\foureqfont $\displaystyle \frac{N^2-1}{2N}=\frac{k(k+N)}{2N}\iff N^2-Nk-k^2=1 .$}\end{center}
\emph{Descent proof}: if $N^2-Nk-k^2=\pm1$ with $N,k\ge1$, then $(N,k)=(1,1)$ or $k<N\le2k$, and then $(k,N-k)$ is a smaller solution of the opposite sign. Descending, every solution comes from $(1,1)$ by $(N,k)\mapsto(N+k,N)$: $(N,k)=(F_{n+1},F_n)$ with sign $(-1)^n$; the value $+1$ forces $n=2m$. The root is $r^*=-k/N$, with the exact in-plane multiplier $g'(r^*)=-\tfrac{k(N+3k)}{Nk+1}=-\tfrac53,-\tfrac{21}{8},-\tfrac{296}{105},\dots$ (Proposition 8.5).

\textbf{(iii) This is the norm equation of the golden ring.} With $\phi=\tfrac{1+\sqrt5}{2}$, $\mathrm N(a+b\phi)=a^2+ab-b^2$, so
\begin{center}{\foureqfont $\displaystyle \mathrm N(N-k\phi)=N^2-Nk-k^2=1\iff N-k\phi=\phi^{-2m}=F_{2m+1}-F_{2m}\,\phi\quad(N,k\ge1)$}\end{center}
The flat crystals correspond exactly to the units of norm one in $\mathbb Z[\phi]$:
\begin{center}{\foursmallfont\centering
$(N,k)=(2,1),\ (5,3),\ (13,8),\ (34,21),\ \dots$\qquad parent algebras $\mathfrak{su}(N+k)=\mathfrak{su}(3),\ \mathfrak{su}(8),\ \mathfrak{su}(21),\ \dots$\\[1mm]
dimensions $d=k(k+3N)=7,\ 54,\ 376,\ \dots$\qquad eigenvalues $\lambda=\dfrac{N-k}{2k^2(k+3N)}=\dfrac1{14},\ \dfrac1{162},\ \dfrac5{6016},\ \dots$\par}\end{center}
The dynamical quantities converge in the same field $\mathbb Q(\sqrt5)$: $r^*=-k/N\to-1/\phi$, $g'\to\tfrac12-\tfrac{3\sqrt5}{2}$, $\kappa$-window $\to\tfrac{3\sqrt5-1}{11}$.

\textbf{(iv) The first unit is the octonions.} For $(N,k)=(2,1)$ ($\mathfrak{su}(3)\supset\mathfrak{su}(2)\oplus\mathfrak u(1)$, $d=7$), normalised to $\lVert T\rVert^2=42$, $a\times b=T(a,b,\cdot)$ is a cross product on $\mathbb R^7$ with $|a\times b|^2=|a|^2|b|^2-\langle a,b\rangle^2$: the $G_2$ 3-form of the imaginary octonions (checked numerically). Its seed valley in the direction of the octonion table leads into the period-two orbit of the octonion table, which the map singles out among the composition algebras through the Clifford relations.
\end{tcolorbox}

\begin{tcolorbox}[navybox,title={5. Supporting results}]
\smallfont
\begin{itemize}[leftmargin=1.1em,itemsep=4pt]
  \item \textbf{Clifford selection} (proved): real table fixed, complex annihilated, quaternion and octonion tables exactly period two, $\cos(T,\mathrm{Tri}\,T)=(n-2)/n$.
  \item \textbf{Uniqueness of $\mathfrak{su}(2)$}: only $\mathfrak{su}(2)$ has no component of $\mathrm{Sym}^2\mathfrak g$ with $C_2<2h^\vee$ (proved for all compact simple Lie algebras); the dynamical conclusion is exact for six algebras, conditional for the others.
  \item \textbf{Windows of the octonion table}: $\varepsilon^*\in[0.17720736,\,0.17721047]$ and $[0.33889678,\,0.33890273]$; great-circle edge $\theta^*\in{}$ $[49.1825967171568^\circ,\,49.1825967176451^\circ]$ (two precisions). Centre-manifold coefficient exactly $c=512/21$.
\end{itemize}\par
\centering
\includegraphics[width=0.60\linewidth]{fig_hexagon_4_en.png}
\end{tcolorbox}

\begin{tcolorbox}[amberbox,title={6. Limits, open problems and availability},after skip=0mm]
\smallfont
\textbf{Limits}: $\mathfrak{su}(5)$ was imposed, not shown to be required. The copies are $\mathbf5\oplus\bar{\mathbf5}$, not the $\bar{\mathbf5}\oplus\mathbf{10}$ of a Standard-Model generation. Attraction is local, from linear stability. The valleys are bottomless within the tested ranges. No general proof of $\mu_R=3-C_2/h^\vee$. The saddle index of the 54-dimensional crystal is not counted to the end.\\[3mm]
\textbf{Availability}: paper (English master, Japanese translation), LaTeX, Hexagon submission archive, and all programs, outputs and figures on Zenodo. Appendix C records every computation, including unused ones.\\[3mm]
\noindent
\begin{minipage}[c]{0.56\linewidth}
Concept DOI: \texttt{10.5281/zenodo.24734461}\\
Version DOI: \texttt{10.5281/zenodo.24734462}\\
GitHub: \texttt{WurabeSeiji/ai-chat-logs-open}\\[2mm]
{\fontsize{16}{21}\selectfont\color{MutedText} Computations and drafting under the author's direction with Claude (Anthropic) and Antigravity (Google Gemini). Text mainly AI-generated; the author's understanding scope is about 30\% by the author's own estimate.}
\end{minipage}\hfill
\begin{minipage}[c]{0.42\linewidth}
\centering
\begin{tabular}{@{}c@{\hspace{4mm}}c@{}}\includegraphics[width=0.46\linewidth]{qr_zenodo_24734461.png} & \includegraphics[width=0.46\linewidth]{qr_github_repo.png}\\{\fontsize{15}{19}\selectfont\color{MutedText} Paper (Zenodo)} & {\fontsize{15}{19}\selectfont\color{MutedText} GitHub code}\end{tabular}
\end{minipage}
\end{tcolorbox}

\end{minipage}
\end{document}
"""

FIGS = ["fig_poster_hexagon_seed_valley_{l}.png", "fig_poster_hexagon_copy_symmetry_{l}.png",
        "fig_poster_hexagon_kappa_windows_{l}.png", "fig_hexagon_4_{l}.png"]


def compile_poster(work, name, tex_src, out_pdf, out_tex, out_png):
    (work / f"{name}.tex").write_text(tex_src, encoding="utf-8")
    for run in (1, 2):
        res = subprocess.run(["lualatex", "-interaction=nonstopmode", "-halt-on-error", f"{name}.tex"],
                             cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             encoding="utf-8", errors="replace")
        if res.returncode != 0:
            print("\n".join(l for l in res.stdout.splitlines() if l.startswith("!") or "Error" in l))
            raise RuntimeError(f"lualatex failed for {name}")
    log = (work / f"{name}.log").read_text(encoding="utf-8", errors="replace")
    pi = subprocess.run(["pdfinfo", str(work / f"{name}.pdf")], capture_output=True, text=True, check=True).stdout
    pages = [l for l in pi.splitlines() if l.startswith("Pages:")][0].split()[1]
    assert pages == "1", f"{name}: {pages} pages (must be 1)"
    shutil.copy2(work / f"{name}.tex", BASE / out_tex)
    shutil.copy2(work / f"{name}.pdf", BASE / out_pdf)
    subprocess.run(["pdftoppm", "-png", "-r", "72", "-singlefile", str(work / f"{name}.pdf"), str(work / f"{name}_preview")], check=True)
    shutil.copy2(work / f"{name}_preview.png", RES / out_png)
    print(f"OK {out_pdf}: 1 page, Overfull {log.count('Overfull')}, missing characters {log.count('Missing character')}")


def main():
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        for l in ("ja", "en"):
            for f in FIGS:
                shutil.copy2(RES / f.format(l=l), work / f.format(l=l))
        for f in ("qr_zenodo_24734461.png", "qr_github_repo.png"):
            shutil.copy2(RES / f, work / f)
        compile_poster(work, "poster_hexagon_ja", JA_TEX, "ポスター_引き込みが要求する対称性_A0縦_20261202_ja.pdf",
                       "ポスター_引き込みが要求する対称性_A0縦_20261202_ja.tex", "preview_poster_hexagon_A0_20261202_ja.png")
        compile_poster(work, "poster_hexagon_en", EN_TEX, "poster_symmetry_required_by_attraction_A0_20261202_en.pdf",
                       "poster_symmetry_required_by_attraction_A0_20261202_en.tex", "preview_poster_hexagon_A0_20261202_en.png")


if __name__ == "__main__":
    main()
