#!/usr/bin/env python3
"""Generate A0 portrait physics conference posters (JA & EN) in LuaLaTeX and compile to PDF + PNG preview."""

from pathlib import Path
import shutil
import subprocess

BASE = Path(__file__).resolve().parent
RES = BASE / "results"
WORK = Path("/tmp/poster_compile_20261130")


JA_TEX = r"""\documentclass[10pt]{ltjsarticle}
\usepackage[paperwidth=841mm,paperheight=1189mm,margin=20mm]{geometry}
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
\setlength{\parskip}{6pt}

% Palette
\definecolor{Navy}{HTML}{102A43}
\definecolor{Steel}{HTML}{1B4965}
\definecolor{Indigo}{HTML}{2E3A87}
\definecolor{Teal}{HTML}{0F766E}
\definecolor{Crimson}{HTML}{B83227}
\definecolor{Gold}{HTML}{F0B429}
\definecolor{AmberDark}{HTML}{9A3412}
\definecolor{AmberBg}{HTML}{FFF7ED}
\definecolor{LightBg}{HTML}{F7FAFC}
\definecolor{IndigoBg}{HTML}{F5F7FF}
\definecolor{SlateBg}{HTML}{F1F5F9}
\definecolor{DarkText}{HTML}{102A43}
\definecolor{MutedText}{HTML}{486581}

\tcbset{
  posterbox/.style={
    enhanced,
    colback=LightBg,
    colframe=Steel,
    boxrule=2.2pt,
    arc=6mm,
    left=8mm,right=8mm,top=8.5mm,bottom=8.5mm,
    toptitle=5.8mm,bottomtitle=5.8mm,
    coltitle=white,
    colbacktitle=Steel,
    fonttitle=\fontsize{29}{35}\selectfont\bfseries,
    before skip=0mm,
    after skip=14.5mm,
  },
  indigobox/.style={
    posterbox,
    colback=IndigoBg,
    colframe=Indigo,
    colbacktitle=Indigo,
  },
  tealbox/.style={
    posterbox,
    colback=LightBg,
    colframe=Teal,
    colbacktitle=Teal,
  },
  warnbox/.style={
    posterbox,
    colback=AmberBg,
    colframe=AmberDark,
    colbacktitle=AmberDark,
  },
  qrbox/.style={
    posterbox,
    colback=white,
    colframe=Navy,
    colbacktitle=Navy,
  },
}

\newcommand{\bodyfont}{\fontsize{24.8}{36.8}\selectfont}
\newcommand{\smallfont}{\fontsize{20.2}{28.8}\selectfont}
\newcommand{\eqfont}{\fontsize{28}{36}\selectfont}
\newcommand{\badge}[2]{\tcbox[on line,arc=3mm,colback=#1,colframe=#1,left=4mm,right=4mm,top=1.5mm,bottom=1.5mm,boxrule=0pt]{\textcolor{white}{\fontsize{19}{23}\selectfont\bfseries #2}}}

\setlist[itemize]{leftmargin=10mm, itemsep=6.5pt, topsep=5pt, parsep=0pt}

\begin{document}
\color{DarkText}

% ================= HEADER =================
\begin{tcolorbox}[
  enhanced,
  colback=Navy,
  colframe=Navy,
  arc=7mm,
  left=12mm,right=12mm,top=10mm,bottom=10mm,
  borderline south={3.5pt}{0pt}{Gold},
  after skip=10mm
]
\begin{minipage}[c]{0.77\textwidth}
  {\fontsize{34}{44}\selectfont\bfseries\color{white}
  八元数符号配列「1 マスの傷」と単一反復則 $\mathrm{Tri}(T)$ から創発する\\
  過冷却多段階相転移・ヤン・ミルズ反遮蔽・標準模型対称性・$E_8$ 厳密結晶\par}
  \vspace{4.5mm}
  {\fontsize{21}{28}\selectfont\color{Gold!90!white}
  ― 背景時空・乱数なしでの重力反作用・急膨張構図と 18 論文自己再査読（時空読出し保留を含む） ―\par}
  \vspace{5.5mm}
  {\fontsize{19}{24}\selectfont\color{white!92!Navy}
  \textbf{木原 範昭}（株式会社 WF システム）\quad ORCID: \texttt{0009-0004-6753-4020} \quad Version DOI: \texttt{10.5281/zenodo.24667654}\par}
\end{minipage}\hfill
\begin{minipage}[c]{0.21\textwidth}
  \raggedleft
  \begin{tcolorbox}[colback=Steel,colframe=Gold,boxrule=2pt,arc=4mm,left=5mm,right=5mm,top=4mm,bottom=4mm]
    \centering
    {\fontsize{18}{24}\selectfont\bfseries\color{Gold}極小の前提\par}
    \vspace{2mm}
    {\fontsize{16.5}{23}\selectfont\color{white}
    式は 1 本のみ\\
    乱数ゼロ・決定論\\
    背景時空・外部作用なし\\
    初期値＝八元数符号のみ\par}
  \end{tcolorbox}
\end{minipage}
\end{tcolorbox}

% ================= 3 COLUMNS =================
\bodyfont
\noindent
\begin{minipage}[t]{255mm}\vspace{0pt}
% --- L1 ---
\begin{tcolorbox}[posterbox,title={1. たった 1 式の定義：状態 ＝ 作用}]
実数 3 階テンソル $T_{ijk}$ に対し、三角形の閉路縮約のみを反復する：
\begin{center}
  \begin{tcolorbox}[colback=white,colframe=Teal,boxrule=2pt,arc=4mm,left=4mm,right=4mm,top=3mm,bottom=3mm,width=0.96\linewidth]
    \centering
    {\eqfont $\displaystyle \mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq}\,T_{qjr}\,T_{rpk}$}\\[3mm]
    {\fontsize{18}{23}\selectfont $U^{(\tau+1)} = \dfrac{\mathrm{Tri}(U^{(\tau)})}{\|\mathrm{Tri}(U^{(\tau)})\|_F}$ \quad（乱数なし・パラメータなし）}
  \end{tcolorbox}
\end{center}
\begin{itemize}
  \item \textbf{状態 ＝ 作用}：状態配列 $U$ 自身がそのまま更新演算子として働く。
  \item \textbf{ゲージと曲率の内蔵}：外部から観測者・座標系・作用を与えない。
  \item \textbf{Hurwitz 選別}：乗積表を投入すると複素数 $\mathbb{C}$ は 1 歩で消滅し、\textbf{四元数 $\mathbb{H}$ と八元数 $\mathbb{O}$ のみ}が厳密な周期 2 結晶（$\mathrm{Tri}(T)=\lambda T$）として生き残る。
\end{itemize}
\end{tcolorbox}

% --- L2 ---
\begin{tcolorbox}[posterbox,title={2. 初期値＝八元数符号のみ＆「1 マスの傷」からの融解}]
初期値に連続関数は使わない。\textbf{八元数乗積表の符号（$\pm 1, 0$）だけ}を $8\times 8$ の直積 $O_8 \otimes O_8$（$64\times 64\times 64 = 262{,}144$ マス）に並べ、\textbf{たった 1 マスだけ}微小な傷（$+10^{-4}$ または丸め誤差 $10^{-16}$）を入れる。

\vspace{3mm}
\begin{center}
  \includegraphics[width=0.99\linewidth]{fig_poster_melt_3step_ja.png}
\end{center}
\vspace{-2mm}
{\smallfont\color{MutedText}\textbf{図 1：}$64^3$ 均一結晶（左）に 1 マスだけ傷を入れると、step 40 で $8\times 8$ の黒い「融解の溝」（中）が走り、step 500 で 512 マスの複合溶け残り $H=O_8\otimes M_8$（右）へ再結晶化する。}

\vspace{4mm}
\textbf{\color{Crimson}硬い結晶の「融解」と $10^{-200}$ 超の超多桁スケール変動：}
\begin{itemize}
  \item \textbf{圧倒的な剛性と自己修復}：背景 0 領域への $+0.1$ 摂動は \textbf{5 ステップで $10^{-165}$}（数歩で \textbf{$10^{-200}$ を超える極小スケール}）へ弾き返される。内部 512 マスの 1 マス穴あけも \textbf{1 ステップで完全修復}。
  \item \textbf{「結晶が溶ける」直感的写像}：硬い厳密結晶 $\mathrm{Tri}(T)=\lambda T$ が、局所傷や結合 $\kappa$ で部分的に溶け、低次元秩序へ落ちる。
  \item \textbf{8×8×8 虚数欠陥 448 通りの全数分類}：欠陥を置く位置により、32 マスの四元数中間相へ行く 336 通りと 8 マスの複素数固定点へ落ちる 112 通りへ厳密 \textbf{336 : 112（ちょうど 3 : 1）} に分かれる。
\end{itemize}
\end{tcolorbox}

% --- L3 ---
\begin{tcolorbox}[posterbox,title={3. 真空が内蔵する固定曲率半径 $R_0$}]
相転移で析出する直積背景 $H = O_8 \otimes M_8$（SVD 精度 7 桁直積）の完全真空は、外部スケールなしで厳密な幾何学半径を内蔵する：
\begin{center}
  \begin{tcolorbox}[colback=white,colframe=Steel,boxrule=1.5pt,arc=3mm,left=4mm,right=4mm,top=2.5mm,bottom=2.5mm,width=0.96\linewidth]
    \centering
    {\fontsize{19}{25}\selectfont $\displaystyle \left|\sum_{C=0}^{7} z_C^2\right| = \sum_{C=0}^{7} |z_C|^2 = R_0^2 = 2.534693$ \quad（比 \texttt{1.000000}）}\\[2mm]
    {\fontsize{18.5}{23}\selectfont \textbf{固定曲率半径 $R_0 = 1.592072$（6 桁不動）}}
  \end{tcolorbox}
\end{center}
\begin{itemize}
  \item 外側 $O_8$ に対する $SO(3)$ 反対称回転は $|\lambda|=1.000$（平坦）、対称伸縮変形は厳密に $(1/3)^\tau$ で復元する弾性を持つ。
  \item 2 局在塊は勝者総取りを起こさず厳密 1:1 で共存する。
\end{itemize}
\end{tcolorbox}

% --- L4 Gravity & Inflation ---
\begin{tcolorbox}[indigobox,title={3b. 重力場とインフラトン場なしの急膨張}]
\begin{itemize}
  \item \textbf{重力場（背景ゲージ $H$ 自身の反作用）【構図・仮説】}：$\mathrm{Tri}(H+\epsilon P) = H^3 + \epsilon(H^2 P + HPH + PH^2) + \epsilon^2(H P^2 + PHP + P^2 H) + \epsilon^3 P^3$。背景ゲージ $H$ 自体が同じテンソルの「状態」であるため、粒子 $P$ との交差項により曲率半径 $R_0 \to R_{\mathrm{loc}}$ が自動で歪む（4 クラス歪み・臨界崩壊 $\epsilon_c\in(0.270,0.275)$；※4 クラス歪みは全次数が混ざった結果であり、$HP^2$ 項のみの寄与分離は今後の検証課題）。
  \item \textbf{インフラトン場なしの急膨張【確立数値＋宇宙論読出し】}：$O_8\otimes O_8$ の 1 マス欠陥崩壊時、$\tau=36\text{--}69$ で背景三角形の対数辺長比 $\ln(L_1/L_3)$ が約 \textbf{1.82 e-fold/step} の一定割合で急膨張（事前反証条件を通過）し、再加熱バーストへ移行する。
\end{itemize}
\end{tcolorbox}
\end{minipage}\hfill
\begin{minipage}[t]{255mm}\vspace{0pt}
% --- C1 ---
\begin{tcolorbox}[posterbox,title={4. 過冷却と多段階相転移（4 段階・倍々カスケード）}]
512 マス状態 $H = O_8 \otimes M_8$ は終着点ではなく\textbf{「過冷却の中間相」}に過ぎなかった。$\tau = 10{,}000$ ステップまで厳密追跡すると、長い準安定プラトーののち\textbf{再加熱バースト}と\textbf{複数回の急峻な相転移}が自発的に連鎖する。

\vspace{3mm}
\begin{center}
  \includegraphics[width=0.99\linewidth]{fig_r2_four_stage_cascade_ja.png}
\end{center}
\vspace{-2mm}
{\smallfont\color{MutedText}\textbf{図 2：}過冷却 512 マス状態からの 4 段階・倍々エンタングルメント相転移（$\tau=0\text{--}10{,}000$）。(a) 局所種 Case 1 は $\tau=928$ で第 4 層へ。(b) 丸め誤差種 Case 2 は約 5,000 歩の第 3 層プラトー後 $\tau=6{,}541$ で急転移。(c) 再加熱バースト（nz: $512\to 3{,}072\to 1{,}560$）。(d) 外側 8 軸の自発的対称性の破れ（実数軸消失・虚数 3 軸が 84.8\%）。}

\vspace{3mm}
\begin{itemize}
  \item \textbf{倍々エンタングルメント}：SVD ランクが $\text{rank } 1 \to 2 \to 4$（3 重外積 $\times$ ベル状態ペア）へ段階的に倍増する解析構造が確立。
  \item 外部から温度制御や確率ノイズを一切入れず、\textbf{純粋に決定論的な 1 式}から過冷却 $\to$ 再加熱 $\to$ 多段階相転移が生じる。
\end{itemize}
\end{tcolorbox}

% --- C2 ---
\begin{tcolorbox}[posterbox,title={5. 同じ 1 式が全 5 例外リー代数・$248\text{D } E_8$ を厳密結晶化}]
任意の単純リー代数の構造定数 $f_{abc}$ に対し、三角形ループ積は二重コクセター数 $h^\vee$ を固有値とする\textbf{厳密固有結晶定理}を満たす：
\begin{center}
  \begin{tcolorbox}[colback=white,colframe=Indigo,boxrule=2pt,arc=4mm,left=4mm,right=4mm,top=2.5mm,bottom=2.5mm,width=0.96\linewidth]
    \centering
    {\eqfont $\displaystyle \mathrm{Tri}(f) = -\frac{h^\vee}{2}\, f$ \quad（248D $E_8$ 残差 $5.59\times 10^{-15}$）}
  \end{tcolorbox}
\end{center}
\vspace{1mm}
\begin{center}
  \includegraphics[width=0.99\linewidth]{fig_summary1_algebra_ladder_and_ssb_ja.png}
\end{center}
\vspace{-2mm}
{\smallfont\color{MutedText}\textbf{図 3：}(左) 全 5 例外リー代数（$G_2, F_4, E_6, E_7, 248\text{D } E_8$）を含む 10 リー代数の厳密結晶ラダー。(右) $248\text{D } E_8$ 結晶まわりの普遍接ヤコビアンスペクトル $[7/5, 14/15, 0, 0, 0]$ による選択的自発対称性破れ（SSB）。}

\vspace{3mm}
\begin{itemize}
  \item \textbf{選択的自発対称性破れ}：$SO(16)$ 方向は安定（固有値 $14/15 < 1$）である一方、\textbf{3 世代を含む $E_6 \times SU(3)_{\mathrm{gen}}$ および $G_2 \times F_4$ 方向のみ}固有値 $7/5 > 1$ で自発的に破れる。
\end{itemize}
\end{tcolorbox}

% --- C3 Takeaway ---
\begin{tcolorbox}[tealbox,title={まとめ：1 式・1 マス傷から広がる決定論的階層}]
\begin{itemize}
  \item \textbf{極小入力}：八元数符号配列（$64^3$）の\textbf{たった 1 マス変更}のみ。
  \item \textbf{豊かな相変化}：$10^{-165}\!\sim\!10^{-200}$ 超の自己修復剛性、硬い結晶の融解、過冷却からの\textbf{4 段階・倍々相転移}が乱数なしで発生。
  \item \textbf{深い代数接続}：同一演算が $SU(3)\times SU(2)\times U(1)$ の純ゲージ比 \textbf{3 : 2 : 0} から全 5 例外リー代数・$248\text{D } E_8$ の選択的 SSB まで一貫して支配する。
\end{itemize}
\end{tcolorbox}
\end{minipage}\hfill
\begin{minipage}[t]{255mm}\vspace{0pt}
% --- R1 ---
\begin{tcolorbox}[indigobox,title={6. 強い力・弱い力・電磁力・ヒッグス・ヤン・ミルズから $E_8$ へ}]
単一の反復則 $\mathrm{Tri}(T)$ の中から、\textbf{ヤン・ミルズ反遮蔽・標準模型の 3 つの力とヒッグス対称性破れ}が $E_8$ まで連鎖的に導出されている（確立した数学・決定的数値事実）：

\vspace{2.5mm}
\renewcommand{\arraystretch}{1.32}
{\fontsize{19}{25.8}\selectfont
\begin{tabular}{@{}p{0.35\linewidth}p{0.62\linewidth}@{}}
  \toprule
  \textbf{力・場・対称性セクター} & \textbf{確立した導出・決定的数値事実} \\
  \midrule
  \textbf{強い力・弱い力・電磁力（ヤン・ミルズ反遮蔽）} & $\mathrm{Tri}(f)=-\frac{1}{2}C_2(\mathrm{adj})f$ が非可換カラー因子を無パラメータ抽出。$SU(3)_C:SU(2)_L:U(1)_Y$ 比が純ゲージ $\frac{11}{3}C_2(\mathrm{adj})$ 比 \textbf{3 : 2 : 0} に一致（誤差 $3.77\times 10^{-16}$、電磁 $U(1)$ は厳密 0 で可換分離）。 \\
  \textbf{弱い力（パリティ最大破れ）＆ヒッグス場（SSB）} & $G_2\supset SO(4)=SU(2)_{\mathrm{SD}}\oplus SU(2)_{\mathrm{ASD}}$ で \textbf{SD 100\% : ASD 0\%} の厳密カイラル分離（残差 0）。$H$ 上で $\|W_1\|=\|W_2\|=\|W_3\|$ が 6 桁縮退立ち上がり、$e_4$ 固定残余 8D 対称群が保存。 \\
  \textbf{量子ノルム・自発 $\mathbb{C}$・CHSH} & $O(64)$ 共変かつ不変 $L^p$ は \textbf{$p=2$ のみ}一意。実数配列から複素構造 $J$ が自発選択され、形式密度行列で $S_{\mathrm{CHSH}}=2.828\approx 2\sqrt{2}$（操作的ベル検証ではなく形式的指標）。 \\
  \textbf{$Spin(8)$・スピン $1/2$・CAR} & 28D Triality 不変核、$2\pi$ 回転で $R_v=+I$ vs $R_s=R_c=-I$（スピン $1/2$）。$Cl_6$ CAR（誤差 0）と $Q=N/3$ の \textbf{1 : 3 : 3 : 1} 分解。 \\
  \textbf{3 世代 $J_3(\mathbb{O})$・自発 CP 破れ} & 24D $J_{\mathrm{off}}$ 厳密結晶から $F_4\supset SO(8)\supset G_2\supset SU(3)_C$ を抽出。3 世代 $8_v\oplus 8_s\oplus 8_c$ の $SU(3)_C$ カシミール完全一致、実テンソルから自発的複素 CP 破れ＆PMNS/CKM 2 相分離。 \\
  \textbf{アーノルドの舌＆三重交差} & 10D 厳密閉包から \textbf{Farey アーノルドの舌}（$p=23\to 24\to 49\to 25\dots$）が自発創発。64D ゲージ・24D $J_3(\mathbb{O})$・248D $E_8$ が $\kappa_q\in[0.6400, 0.6415]$（幅 \textbf{0.23\%}）で三重交差。 \\
  \bottomrule
\end{tabular}
}
\vspace{2.5mm}
{\smallfont\color{MutedText}\textbf{位置づけの注意：}結合定数や質量比の最終同定・フェルミオン/ヒッグス $\beta$ 寄与の比較は「仮説・検証待ち」として厳密に分離している。}
\end{tcolorbox}

% --- R2 ---
\begin{tcolorbox}[warnbox,title={7. 誠実な境界：明示的な取り下げと未解決課題}]
全 18 論文の自己再査読（第 2 次総括論文）に基づき、\textbf{未達成・誤読箇所を明示的に切り分けている}：

\vspace{2mm}
\badge{AmberDark}{明示的取り下げ・保留} \textbf{4 次元時空座標 $(x,y,z,t)$ の読出し}
\begin{itemize}
  \item 初期論文での「$(x,y,z,t)$ 読出しが閉じた」という主張および外側 $O_8$ の空間サイト解釈を\textbf{正式に取り下げ・保留}。
  \item \textbf{4 つの本質的困難}：① 発展問題（一般相対論）と光円錐構成の自己無撞着逆問題の断絶、② 先行研究（Stoica 2016, Bombelli et al.\ 1987 等）でも定説・一般解未確立、③ 部分投射とゲージ内蔵による外部観測者基準の喪失、④ 局所位相空間の多様性。
\end{itemize}

\vspace{3mm}
\badge{Steel}{最優先の次課題 3 点}
\begin{itemize}
  \item \textbf{(1) $\beta$ 係数の残部比較}：純ゲージ部分に加え、フェルミオン・ヒッグス寄与を対照検証する。
  \item \textbf{(2) 走行スケール $\mu$ の宣言}：離散ステップ $\tau$・結合 $\kappa$ と物理スケール $\mu$ の対応を明文化する。
  \item \textbf{(3) ヤコビアン全スペクトル分類}：$E_8$ 以外の分岐方向を含めた全固有モードを完全分類する。
\end{itemize}

\vspace{2mm}
\begin{tcolorbox}[colback=white,colframe=AmberDark!70!white,boxrule=1.2pt,arc=3mm,left=4mm,right=4mm,top=2.5mm,bottom=2.5mm]
  \centering
  {\fontsize{17}{23}\selectfont\bfseries\color{AmberDark}
  議論歓迎：光円錐逆問題・部分投射・例外リー代数力学について\\
  会場でのご批判・先行研究のご教示を歓迎いたします。}
\end{tcolorbox}
\end{tcolorbox}

% --- R3 ---
\begin{tcolorbox}[qrbox,title={8. 第 2 次総括論文（18 論文査読付）＆全再現コード}]
すべての数値結果（乱数なし）は下記リポジトリの Python スクリプトで再現可能です。
\vspace{4mm}
\begin{center}
  \begin{minipage}[t]{0.47\linewidth}
    \centering
    \includegraphics[width=68mm]{qr_zenodo_24667654.png}\\[2.5mm]
    {\fontsize{18}{23}\selectfont\bfseries Zenodo 第 2 次総括論文}\\
    {\fontsize{15}{20.5}\selectfont\texttt{10.5281/zenodo.24667654}\\日英 PDF・18 論文自己再査読}
  \end{minipage}\hfill
  \begin{minipage}[t]{0.47\linewidth}
    \centering
    \includegraphics[width=68mm]{qr_github_repo.png}\\[2.5mm]
    {\fontsize{18}{23}\selectfont\bfseries GitHub 再現コード}\\
    {\fontsize{15}{20.5}\selectfont\texttt{WurabeSeiji/ai-chat-logs-open}\\全スクリプト・データ・ログ公開}
  \end{minipage}
\end{center}
\vspace{2mm}
{\smallfont\color{MutedText}\textbf{主要出典：}第 1〜第 7 速報 (\texttt{24614040}–\texttt{24621787})、Part I〜XI (\texttt{24622200}–\texttt{24640678})、第 2 次総括論文 (\texttt{24667654}, 2026-11-30)。CC BY 4.0。}
\end{tcolorbox}
\end{minipage}

\end{document}
"""


EN_TEX = r"""\documentclass[10pt]{article}
\usepackage[paperwidth=841mm,paperheight=1189mm,margin=20mm]{geometry}
\usepackage{fontspec}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{booktabs}
\usepackage{array}
\usepackage{enumitem}
\usepackage[most]{tcolorbox}

\setmainfont{DejaVu Sans}
\setsansfont{DejaVu Sans}
\renewcommand{\familydefault}{\sfdefault}

\pagestyle{empty}
\setlength{\parindent}{0pt}
\setlength{\parskip}{6pt}

% Palette
\definecolor{Navy}{HTML}{102A43}
\definecolor{Steel}{HTML}{1B4965}
\definecolor{Indigo}{HTML}{2E3A87}
\definecolor{Teal}{HTML}{0F766E}
\definecolor{Crimson}{HTML}{B83227}
\definecolor{Gold}{HTML}{F0B429}
\definecolor{AmberDark}{HTML}{9A3412}
\definecolor{AmberBg}{HTML}{FFF7ED}
\definecolor{LightBg}{HTML}{F7FAFC}
\definecolor{IndigoBg}{HTML}{F5F7FF}
\definecolor{DarkText}{HTML}{102A43}
\definecolor{MutedText}{HTML}{486581}

\tcbset{
  posterbox/.style={
    enhanced,
    colback=LightBg,
    colframe=Steel,
    boxrule=2.2pt,
    arc=6mm,
    left=8mm,right=8mm,top=7.5mm,bottom=7.5mm,
    toptitle=5.5mm,bottomtitle=5.5mm,
    coltitle=white,
    colbacktitle=Steel,
    fonttitle=\fontsize{27}{33}\selectfont\bfseries,
    before skip=0mm,
    after skip=13mm,
  },
  indigobox/.style={
    posterbox,
    colback=IndigoBg,
    colframe=Indigo,
    colbacktitle=Indigo,
  },
  tealbox/.style={
    posterbox,
    colback=LightBg,
    colframe=Teal,
    colbacktitle=Teal,
  },
  warnbox/.style={
    posterbox,
    colback=AmberBg,
    colframe=AmberDark,
    colbacktitle=AmberDark,
  },
  qrbox/.style={
    posterbox,
    colback=white,
    colframe=Navy,
    colbacktitle=Navy,
  },
}

\newcommand{\bodyfont}{\fontsize{23}{33.5}\selectfont}
\newcommand{\smallfont}{\fontsize{19}{26.5}\selectfont}
\newcommand{\eqfont}{\fontsize{27}{35}\selectfont}
\newcommand{\badge}[2]{\tcbox[on line,arc=3mm,colback=#1,colframe=#1,left=4mm,right=4mm,top=1.5mm,bottom=1.5mm,boxrule=0pt]{\textcolor{white}{\fontsize{18}{21.5}\selectfont\bfseries #2}}}

\setlist[itemize]{leftmargin=10mm, itemsep=5pt, topsep=4pt, parsep=0pt}

\begin{document}
\color{DarkText}

% ================= HEADER =================
\begin{tcolorbox}[
  enhanced,
  colback=Navy,
  colframe=Navy,
  arc=7mm,
  left=12mm,right=12mm,top=10mm,bottom=10mm,
  borderline south={3.5pt}{0pt}{Gold},
  after skip=10mm
]
\begin{minipage}[c]{0.77\textwidth}
  {\fontsize{34}{43}\selectfont\bfseries\color{white}
  Supercooled Multi-Stage Transitions, Yang--Mills Anti-Screening,\\
  Standard Model Symmetries, and Exact $E_8$ Crystallization\par}
  \vspace{4.5mm}
  {\fontsize{20}{26}\selectfont\color{Gold!90!white}
  --- Deterministic Emergence from a Single-Cell Defect in an Octonion Sign Tensor $\mathrm{Tri}(T)$, with Gravity/Expansion Framing \& 18-Paper Self-Audit ---\par}
  \vspace{5.5mm}
  {\fontsize{18.5}{23}\selectfont\color{white!92!Navy}
  \textbf{Noriaki Kihara} (WF System Co., Ltd.) \quad ORCID: \texttt{0009-0004-6753-4020} \quad Version DOI: \texttt{10.5281/zenodo.24667654}\par}
\end{minipage}\hfill
\begin{minipage}[c]{0.21\textwidth}
  \raggedleft
  \begin{tcolorbox}[colback=Steel,colframe=Gold,boxrule=2pt,arc=4mm,left=5mm,right=5mm,top=4mm,bottom=4mm]
    \centering
    {\fontsize{17.5}{23}\selectfont\bfseries\color{Gold}Minimal Setup\par}
    \vspace{2mm}
    {\fontsize{15.5}{22}\selectfont\color{white}
    Single Equation Only\\
    Zero Randomness\\
    No Spacetime / Action\\
    Octonion Signs Only\par}
  \end{tcolorbox}
\end{minipage}
\end{tcolorbox}

% ================= 3 COLUMNS =================
\bodyfont
\noindent
\begin{minipage}[t]{255mm}\vspace{0pt}
% --- L1 ---
\begin{tcolorbox}[posterbox,title={1. Single-Equation Rule: State = Action}]
A real rank-3 tensor $T_{ijk}$ evolves solely by closed-triangle contraction:
\begin{center}
  \begin{tcolorbox}[colback=white,colframe=Teal,boxrule=2pt,arc=4mm,left=4mm,right=4mm,top=3mm,bottom=3mm,width=0.96\linewidth]
    \centering
    {\eqfont $\displaystyle \mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq}\,T_{qjr}\,T_{rpk}$}\\[3mm]
    {\fontsize{17.5}{22}\selectfont $U^{(\tau+1)} = \dfrac{\mathrm{Tri}(U^{(\tau)})}{\|\mathrm{Tri}(U^{(\tau)})\|_F}$ \quad (deterministic, parameter-free)}
  \end{tcolorbox}
\end{center}
\begin{itemize}
  \item \textbf{State = Action}: The state array $U$ itself serves as its own update operator.
  \item \textbf{Built-in Gauge \& Scale}: Neither external spacetime nor an external observer/gauge is presupposed.
  \item \textbf{Hurwitz Selection}: Feeding division-algebra multiplication tables annihilates $\mathbb{C}$ in 1 step and selects \textbf{only $\mathbb{H}$ and $\mathbb{O}$} as exact period-2 crystals ($\mathrm{Tri}(T)=\lambda T$).
\end{itemize}
\end{tcolorbox}

% --- L2 ---
\begin{tcolorbox}[posterbox,title={2. Octonion Signs Only \& 1-Cell Defect Melting}]
No continuous functions enter the initial condition. We arrange \textbf{only the signs ($\pm 1, 0$) of the octonion table} into an $8\times 8$ product $O_8\otimes O_8$ ($64^3 = 262{,}144$ cells) and perturb \textbf{just a single cell} ($+10^{-4}$ or $10^{-16}$ rounding seed).

\vspace{3mm}
\begin{center}
  \includegraphics[width=0.99\linewidth]{fig_poster_melt_3step_en.png}
\end{center}
\vspace{-2mm}
{\smallfont\color{MutedText}\textbf{Fig.\ 1:} A single-cell defect in the uniform $64^3$ crystal (left) carves $8\times 8$ melting grooves by step 40 (center) and recrystallizes into a 512-cell remnant $H=O_8\otimes M_8$ by step 500 (right).}

\vspace{4mm}
\textbf{\color{Crimson}Rigid Crystal Melting \& $>10^{-200}$ Multi-Decade Scales:}
\begin{itemize}
  \item \textbf{Extreme Rigidity \& Self-Healing}: A $+0.1$ perturbation in the zero background is expelled to \textbf{$10^{-165}$ in 5 steps} (exceeding \textbf{$10^{-200}$} within a few more steps). Punching a 1-cell hole inside the 512-cell crystal heals in \textbf{1 step}.
  \item \textbf{Crystal-Melting Map}: Rigid eigen-crystals ($\mathrm{Tri}(T)=\lambda T$) partially melt under a local defect or coupling $\kappa$ into lower-dimensional ordered phases.
  \item \textbf{448 Imaginary-Defect Sites in $8^3$}: Depending on defect placement, all 448 sites split strictly \textbf{336 : 112 (exact 3 : 1)} into 336 paths reaching a 32-cell quaternion intermediate phase and 112 paths landing on an 8-cell complex fixed point.
\end{itemize}
\end{tcolorbox}

% --- L3 ---
\begin{tcolorbox}[posterbox,title={3. Built-in Vacuum Curvature Radius $R_0$}]
The precipitated product background $H = O_8\otimes M_8$ (7-digit SVD product) locks an exact geometric radius in its pure vacuum without any external scale:
\begin{center}
  \begin{tcolorbox}[colback=white,colframe=Steel,boxrule=1.5pt,arc=3mm,left=4mm,right=4mm,top=2.5mm,bottom=2.5mm,width=0.96\linewidth]
    \centering
    {\fontsize{18.5}{24}\selectfont $\displaystyle \left|\sum_{C=0}^{7} z_C^2\right| = \sum_{C=0}^{7} |z_C|^2 = R_0^2 = 2.534693$ \quad (ratio \texttt{1.000000})}\\[2mm]
    {\fontsize{18}{22}\selectfont \textbf{Fixed Curvature Radius $R_0 = 1.592072$ (6-digit invariant)}}
  \end{tcolorbox}
\end{center}
\begin{itemize}
  \item Antisymmetric $SO(3)$ rotations on outer $O_8$ are flat ($|\lambda|=1.000$), while symmetric metric stretches restore strictly as $(1/3)^\tau$.
  \item Two localized lumps coexist at exact 1 : 1 amplitude without winner-take-all collapse.
\end{itemize}
\end{tcolorbox}

% --- L4 Gravity & Inflation ---
\begin{tcolorbox}[indigobox,title={3b. Gravity \& Inflaton-Free Rapid Expansion}]
\begin{itemize}
  \item \textbf{Gravity as Built-in Gauge Back-Reaction [Hypothesis/Framing]}: Expanding $\mathrm{Tri}(H+\epsilon P)=H^3+\epsilon(H^2 P+HPH+PH^2)+\epsilon^2(HP^2+PHP+P^2 H)+\epsilon^3 P^3$, the background gauge $H$ is itself a state in the same tensor. Cross terms automatically deform $R_0\to R_{\mathrm{loc}}$ (4-class distortion; critical collapse $\epsilon_c\in(0.270,0.275)$; note: the 4-class distortion mixes all orders, and isolating the $HP^2$ term alone remains future work).
  \item \textbf{Inflaton-Free Inflationary Expansion [Established + Framing]}: During 1-cell defect collapse of $O_8\otimes O_8$, the log edge-length ratio $\ln(L_1/L_3)$ expands at a steady \textbf{$\approx 1.82$ e-fold/step} over $\tau=36\text{--}69$ (passing prior falsification criteria), followed by a reheating burst.
\end{itemize}
\end{tcolorbox}
\end{minipage}\hfill
\begin{minipage}[t]{255mm}\vspace{0pt}
% --- C1 ---
\begin{tcolorbox}[posterbox,title={4. Supercooling \& 4-Stage Phase Transitions}]
The 512-cell phase $H = O_8\otimes M_8$ is not the final state but a \textbf{supercooled intermediate phase}. Deterministic tracking to $\tau = 10{,}000$ reveals a \textbf{reheating burst} followed by \textbf{multiple abrupt phase transitions}.

\vspace{3mm}
\begin{center}
  \includegraphics[width=0.99\linewidth]{fig_r2_four_stage_cascade_en.png}
\end{center}
\vspace{-2mm}
{\smallfont\color{MutedText}\textbf{Fig.\ 2:} Four-stage doubling-entanglement phase transitions ($\tau=0\text{--}10{,}000$). (a) Local seed Case 1 jumps to Layer 4 at $\tau=928$. (b) Rounding-error seed Case 2 sits on a ~5,000-step Layer-3 plateau before jumping at $\tau=6{,}541$. (c) Reheating burst (nz: $512\to 3{,}072\to 1{,}560$). (d) Spontaneous symmetry breaking of outer 8 axes (real axis vanishes; 3 imaginary axes carry 84.8\%).}

\vspace{3mm}
\begin{itemize}
  \item \textbf{Doubling Entanglement}: SVD rank doubles stepwise ($\text{rank } 1\to 2\to 4$, triple outer product $\times$ Bell-state pair), established analytically.
  \item Supercooling, reheating, and multi-stage transitions all emerge \textbf{without temperature baths or stochastic noise}.
\end{itemize}
\end{tcolorbox}

% --- C2 ---
\begin{tcolorbox}[posterbox,title={5. Exact Crystallization of All 5 Exceptional Lie Algebras ($E_8$)}]
For the structure constants $f_{abc}$ of any simple Lie algebra, $\mathrm{Tri}(f)$ satisfies an \textbf{exact eigen-crystal theorem} governed by the dual Coxeter number $h^\vee$:
\begin{center}
  \begin{tcolorbox}[colback=white,colframe=Indigo,boxrule=2pt,arc=4mm,left=4mm,right=4mm,top=2.5mm,bottom=2.5mm,width=0.96\linewidth]
    \centering
    {\eqfont $\displaystyle \mathrm{Tri}(f) = -\frac{h^\vee}{2}\, f$ \quad (248D $E_8$ residual $5.59\times 10^{-15}$)}
  \end{tcolorbox}
\end{center}
\vspace{1mm}
\begin{center}
  \includegraphics[width=0.99\linewidth]{fig_summary1_algebra_ladder_and_ssb_en.png}
\end{center}
\vspace{-2mm}
{\smallfont\color{MutedText}\textbf{Fig.\ 3:} (Left) Exact crystal ladder across 10 Lie algebras including all five exceptional algebras ($G_2, F_4, E_6, E_7, 248\text{D } E_8$). (Right) Selective spontaneous symmetry breaking (SSB) around the 248D $E_8$ crystal via the universal Jacobian spectrum $[7/5, 14/15, 0, 0, 0]$.}

\vspace{3mm}
\begin{itemize}
  \item \textbf{Selective SSB}: The $SO(16)$ direction is stable ($\mu=14/15 < 1$), whereas \textbf{only the 3-generation-bearing $E_6\times SU(3)_{\mathrm{gen}}$ and $G_2\times F_4$ directions} break spontaneously ($\mu=7/5 > 1$).
\end{itemize}
\end{tcolorbox}

% --- C3 Takeaway ---
\begin{tcolorbox}[tealbox,title={Takeaway: Deterministic Hierarchy from 1 Equation \& 1 Cell}]
\begin{itemize}
  \item \textbf{Minimal input}: Just a \textbf{single-cell defect} in an octonion sign tensor ($64^3$).
  \item \textbf{Rich dynamics}: $>10^{-200}$-scale self-healing rigidity, rigid-crystal melting, and \textbf{4-stage supercooled phase transitions} emerge with zero randomness.
  \item \textbf{Deep algebraic bridge}: The exact same rule governs the pure-gauge \textbf{3 : 2 : 0} ratio, all 5 exceptional Lie algebras, and selective $248\text{D } E_8$ SSB.
\end{itemize}
\end{tcolorbox}
\end{minipage}\hfill
\begin{minipage}[t]{255mm}\vspace{0pt}
% --- R1 ---
\begin{tcolorbox}[indigobox,title={6. Forces, Higgs, Yang--Mills \& SM Symmetries to $E_8$}]
From the single rule $\mathrm{Tri}(T)$, \textbf{Yang--Mills anti-screening, the three gauge forces, Higgs SSB, and SM symmetries} emerge deterministically up to $248\text{D } E_8$ (established facts):

\vspace{2.5mm}
\renewcommand{\arraystretch}{1.24}
{\fontsize{17.5}{23}\selectfont
\begin{tabular}{@{}p{0.34\linewidth}p{0.63\linewidth}@{}}
  \toprule
  \textbf{Force / Field / Symmetry} & \textbf{Established Derivation \& Deterministic Fact} \\
  \midrule
  \textbf{Strong, Weak \& EM (Yang--Mills)} & $\mathrm{Tri}(f)=-\frac{1}{2}C_2(\mathrm{adj})f$ extracts non-Abelian color factors parameter-free: $SU(3)_C:SU(2)_L:U(1)_Y$ matches pure-gauge $\frac{11}{3}C_2(\mathrm{adj})$ ratio \textbf{3 : 2 : 0} (err $3.77\times 10^{-16}$; Abelian EM $U(1)=0$). \\
  \textbf{Weak Chirality \& Higgs Field (SSB)} & $G_2\supset SO(4)=SU(2)_{\mathrm{SD}}\oplus SU(2)_{\mathrm{ASD}}$ gives exact \textbf{100\% SD : 0\% ASD} maximal parity violation (residual 0); $\|W_1\|=\|W_2\|=\|W_3\|$ rises to 6-digit degeneracy with preserved 8D $e_4$-fixed symmetry. \\
  \textbf{Quantum $L^2$, $\mathbb{C}$ \& CHSH} & $O(64)$-covariant; unique invariant norm is \textbf{$p=2$}. Real tensor spontaneously selects $\mathbb{C}$, with formal density-matrix $S_{\mathrm{CHSH}}=2.828\approx 2\sqrt{2}$ (formal measure, not an operational Bell test). \\
  \textbf{$Spin(8)$, Spin-$1/2$ \& CAR} & 28D triality kernel; $2\pi$ rotation yields $R_v=+I$ vs $R_s=R_c=-I$ (spin-$1/2$). Exact $Cl_6$ CAR (err 0) and $Q=N/3$ split \textbf{1 : 3 : 3 : 1}. \\
  \textbf{3-Gen $J_3(\mathbb{O})$ \& CP Violation} & 24D $J_{\mathrm{off}}$ crystal yields $F_4\supset SO(8)\supset G_2\supset SU(3)_C$ with identical $SU(3)_C$ Casimirs across $8_v\oplus 8_s\oplus 8_c$; spontaneous complex CP violation \& PMNS/CKM split. \\
  \textbf{Arnold Tongues \& Triple-Lock} & Emergent \textbf{Farey Arnold tongues} ($p=23\to 24\to 49\to 25\dots$) in 10D closure; 64D gauge, 24D $J_3(\mathbb{O})$, and 248D $E_8$ intersect at $\kappa_q\in[0.6400, 0.6415]$ (\textbf{0.23\%} width). \\
  \bottomrule
\end{tabular}
}
\vspace{2.5mm}
{\smallfont\color{MutedText}\textbf{Scope note:} Final physical coupling/mass identification and fermion/Higgs $\beta$-function comparisons are strictly separated in the hypothesis/pending tier.}
\end{tcolorbox}

% --- R2 ---
\begin{tcolorbox}[warnbox,title={7. Honest Boundaries: Explicit Retractions \& Open Tasks}]
Following a full self-review of all 18 prior papers (Second Synthesis Paper), \textbf{unresolved issues and retractions are stated explicitly}:

\vspace{2mm}
\badge{AmberDark}{Explicit Retraction / Suspended} \textbf{4D $(x,y,z,t)$ Readout}
\begin{itemize}
  \item Prior claims that 4D spacetime $(x,y,z,t)$ readout had closed—and the spatial-site interpretation of outer $O_8$—are \textbf{formally retracted and suspended}.
  \item \textbf{Four Fundamental Difficulties}: (1) gap between GR initial-value evolution and self-consistent light-cone reconstruction; (2) no consensus general solution even in the literature (Stoica 2016; Bombelli et al.\ 1987); (3) partial projection plus loss of external observer reference due to built-in gauge; (4) local phase-space diversity.
\end{itemize}

\vspace{3mm}
\badge{Steel}{Top-3 Next Priority Tasks}
\begin{itemize}
  \item \textbf{(1) Full $\beta$-function audit}: Compare fermion and Higgs contributions beyond the pure-gauge sector.
  \item \textbf{(2) Declare running scale $\mu$}: Formalize the mapping between discrete step $\tau$ / coupling $\kappa$ and scale $\mu$.
  \item \textbf{(3) Complete Jacobian spectrum}: Classify all eigenmodes beyond the tested $E_8$ breaking directions.
\end{itemize}

\vspace{2mm}
\begin{tcolorbox}[colback=white,colframe=AmberDark!70!white,boxrule=1.2pt,arc=3mm,left=4mm,right=4mm,top=2.5mm,bottom=2.5mm]
  \centering
  {\fontsize{16.5}{22}\selectfont\bfseries\color{AmberDark}
  Discussion Welcome: Comments and references on light-cone inverse problems,\\
  partial projection, and exceptional Lie-algebra dynamics are very welcome.}
\end{tcolorbox}
\end{tcolorbox}

% --- R3 ---
\begin{tcolorbox}[qrbox,title={8. Synthesis Paper (18-Paper Audit) \& Full Code}]
All deterministic results (zero random numbers) are reproducible from the open repository:
\vspace{4mm}
\begin{center}
  \begin{minipage}[t]{0.47\linewidth}
    \centering
    \includegraphics[width=64mm]{qr_zenodo_24667654.png}\\[2mm]
    {\fontsize{16}{20}\selectfont\bfseries Zenodo Synthesis Paper}\\
    {\fontsize{14}{19}\selectfont\texttt{10.5281/zenodo.24667654}\\EN/JA PDFs + 18-Paper Audit}
  \end{minipage}\hfill
  \begin{minipage}[t]{0.47\linewidth}
    \centering
    \includegraphics[width=64mm]{qr_github_repo.png}\\[2mm]
    {\fontsize{16}{20}\selectfont\bfseries GitHub Repository}\\
    {\fontsize{14}{19}\selectfont\texttt{WurabeSeiji/ai-chat-logs-open}\\All Scripts, Logs \& Data}
  \end{minipage}
\end{center}
\vspace{2mm}
{\smallfont\color{MutedText}\textbf{Sources:} Rapid Reports 1–7 (\texttt{24614040}–\texttt{24621787}), Parts I–XI (\texttt{24622200}–\texttt{24640678}), Second Synthesis Paper (\texttt{24667654}, 2026-11-30). CC BY 4.0.}
\end{tcolorbox}
\end{minipage}

\end{document}
"""


def compile_poster(name: str, tex_src: str, out_pdf_name: str, out_tex_name: str, out_png_name: str) -> None:
    tex_path = WORK / f"{name}.tex"
    tex_path.write_text(tex_src, encoding="utf-8")
    for run in (1, 2):
        res = subprocess.run(
            ["lualatex", "-interaction=nonstopmode", f"{name}.tex"],
            cwd=WORK,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        (WORK / f"{name}_{run}.log").write_text(res.stdout, encoding="utf-8")
        if res.returncode != 0:
            print(f"ERROR compiling {name} (run {run}):")
            for line in res.stdout.splitlines():
                if line.startswith("!") or "Error" in line or "Overfull" in line:
                    print(" ", line)
            raise RuntimeError(f"lualatex failed for {name}")
    shutil.copy2(tex_path, BASE / out_tex_name)
    shutil.copy2(WORK / f"{name}.pdf", BASE / out_pdf_name)
    # Render preview PNG at 72 dpi (~2384 x 3370 px for A0)
    subprocess.run(
        ["pdftoppm", "-png", "-r", "72", "-singlefile", str(WORK / f"{name}.pdf"), str(WORK / f"{name}_preview")],
        check=True,
    )
    shutil.copy2(WORK / f"{name}_preview.png", RES / out_png_name)
    print(f"OK: {out_pdf_name} ({(BASE / out_pdf_name).stat().st_size} bytes) + preview {out_png_name}")


def main() -> None:
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    # Copy required figures into /tmp working directory
    figs = [
        "fig_poster_melt_3step_ja.png",
        "fig_poster_melt_3step_en.png",
        "fig_r2_four_stage_cascade_ja.png",
        "fig_r2_four_stage_cascade_en.png",
        "fig_summary1_algebra_ladder_and_ssb_ja.png",
        "fig_summary1_algebra_ladder_and_ssb_en.png",
        "qr_zenodo_24667654.png",
        "qr_github_repo.png",
    ]
    for f in figs:
        shutil.copy2(RES / f, WORK / f)

    compile_poster(
        "poster_ja",
        JA_TEX,
        "ポスター_三角形ループ積の過冷却相転移とE8厳密結晶_A0縦_20261130_ja.pdf",
        "ポスター_三角形ループ積の過冷却相転移とE8厳密結晶_A0縦_20261130_ja.tex",
        "preview_poster_A0_20261130_ja.png",
    )
    compile_poster(
        "poster_en",
        EN_TEX,
        "poster_triangle_loop_supercooling_e8_crystal_A0_20261130_en.pdf",
        "poster_triangle_loop_supercooling_e8_crystal_A0_20261130_en.tex",
        "preview_poster_A0_20261130_en.png",
    )


if __name__ == "__main__":
    main()
