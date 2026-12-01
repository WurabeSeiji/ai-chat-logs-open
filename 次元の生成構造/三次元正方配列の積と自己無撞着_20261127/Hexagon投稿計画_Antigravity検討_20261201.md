# Hexagon 投稿計画：純粋数学論文の構成・方針・先行研究候補（Antigravity 検討）

**日付：** 2026年12月1日  
**作成：** Antigravity（主任）。Claude Code からの相談（Hexagon 向け英語純粋数学論文の構成・題名・カテゴリー・追加引用候補）に対する方針決定。  
**対象リポジトリ：** Hexagon（https://hexagonmath.org ）  
**前提：** 速報 G は Zenodo 公開済み（Concept DOI: `10.5281/zenodo.24714296` / Version DOI v1.1: `10.5281/zenodo.24714533` / v1.0: `10.5281/zenodo.24714297`）。Hexagon 論文では外部参照方針に従い Concept DOI `10.5281/zenodo.24714296`（および必要に応じ v1.1 Version DOI）を引用する。本稿の作業では速報 G のファイル群には一切触れていない。

---

## 1. 基本方針と Hexagon 公式仕様の確認結果（Antigravity 独自調査）

`hexagonmath.org`（Hexagon Mathematics Foundation）および関連報道を独自に確認した要点と、木原さんの運用方針を整理する。

### 1.1 Hexagon の公式仕様（確認済み）
- **対象・二重投稿**：数理科学・理論計算機科学のプレプリントリポジトリ。arXiv・Zenodo 等との二重掲載を明示的に歓迎（*"a work may be posted to both"*）。識別子 `hexagon:YYMM.#####` が付与される。
- **カテゴリー**：arXiv 式の主・副カテゴリー（`math.RT` 等が実在）および MSC 分類を採用。
- **ライセンス**：**CC BY 4.0**（および CC0 1.0 等）が標準選択可能（Zenodo と揃えられる）。
- **提出形式とコードの扱い**：アップロードは LaTeX ソース（ZIP 100 MiB まで、`pdflatex` でのエラーなしコンパイルが安全）。検証・形式化コード類は Hexagon へ直接同梱せず外部へリンクする運用 → 再現コードは Zenodo レコードへリンクする。
- **AI ポリシー（Provenance Statement）**：AI は著者・貢献者に含められない（人間が ORCID 経由で全責任を負う）。一方で AI 利用自体は前提として受け入れており、以下の明示的開示（Provenance Statement）が求められる：
  1. **Text Generation Status**（文章が人間執筆／混在／主に AI 生成か）
  2. **Human Understanding Scope**（投稿者の理解範囲：all parts / some parts / no parts）
  3. **Tool Attributions**（使用モデル：Claude, Gemini 等の明記、必要に応じ補足資料）
- **公開と永続性**：モデレーション通過後に公開（査読ではない）。一度公開すると取り下げても記録は永続残存する。

### 1.2 木原さんの方針に合わせた二層運用（Hexagon＋Zenodo）
- **英語版がマスター（図表もすべて英語）**：Hexagon へは英語版の純粋数学論文（`pdflatex` で通る LaTeX ソース＋英語版図表）のみを提出する。
- **日本語版は翻訳（図表は英語版のものをそのまま使用）**：木原さんの確認用として英語マスターの日本語翻訳版（Markdown / TeX / PDF、図表は英語版をそのまま流用）を作成し、Zenodo へはこれまでどおり日英両版＋再現コード一式を公開する（日本語翻訳版で木原さんが全定理・証明を確認できるため、Hexagon の Human Understanding Scope 申告とも整合する）。

### 1.3 論文作成の 4 原則

1. **出発点の理論物理学的動機と、各定理の「証明した値域・適用範囲・適用外」を §1 に明示する（最優先）**：
   - **元の動機（何のためにこれら特殊な初期値を調べているのか）**：背景時空や外部からの作用を前提にせず、「状態（3 階テンソル $T$）そのものから、物理に必要な作用・演算子（$\Phi_T(X)=\sum_p M_p X M_p$）まで演算できるようにする」という理論物理学的問題意識から出発し、この縮約が実際に既存の数理物理の方程式・構造と接続する局面（四面体テンソル模型の勾配流、等質リッチ流と同じカシミール構造、ゲージ対称性の候補等）が得られてきた。物理的展開自体は本論文の主目的ではないため先行の総括論文 [S] 等を自己引用するに留めるが、この接続の背景を §1 で簡潔に示すことで「意味のない特殊公式の寄せ集め」との誤読を防ぐ。
   - **証明の範囲の明示（どこで成り立ち、どこで成り立たないか）**：本研究は極めて特殊な初期値（八元数乗積表 $O_8$、コンパクト単純リー代数の構造定数 $f$、$G_2$ 不変部分空間 $V_5$ など）から出発しており、**全テンソル空間 $\mathbb{R}^{N^3}$ の一般初期値に対する大域的収束は何も証明していない**（むしろ全空間では $O_8$ も $SU(2)$ も不安定方向を持つ鞍点である）。したがって §1 に下表の「各定理の証明した対象（初期値・部分空間・摂動方向）と適用外（成り立たない範囲）」を明示し、適用範囲の過大解釈による却下・誤読を防ぐ。

| 定理・命題 | 証明した値域・適用範囲（初期値・部分空間・摂動） | 適用外（一般空間で成り立たないこと） |
| :--- | :--- | :--- |
| **Prop. 2.1 / 2.2**（サンドイッチ・対称性・$S=-\mathrm{Tri}$） | 任意の $T\in\mathbb{R}^{N^3}$（ただし $S=-\mathrm{Tri}$ は第 1・第 3 脚反対称、$\nabla I_{K_4}=4\mathrm{Tri}$ は完全反対称／完全対称のみ） | 一般テンソルでは $S\ne -\mathrm{Tri}$、$\nabla I_{K_4}\ne 4\mathrm{Tri}$ |
| **Thm. 3.1 / Prop. 3.2**（Clifford 選別・$\Phi$ 固有値） | **特殊な初期値** $M_0=I_n,\ M_a M_b+M_b M_a=-2\delta_{ab}I_n$（合成代数 $\mathbb{R},\mathbb{C},\mathbb{H},\mathbb{O}$）の厳密な 1 点（周期 2 軌道）上のみ | 一般の $T\in\mathbb{R}^{8^3}$ からの収束は主張しない；$O_8$ は全 512 次元では 28 本の不安定方向（$25/9$）を持つ鞍点 |
| **Thm. 4.2 / 4.3**（シュア・カシミール・$SU(2)$ 唯一性） | 単純リー代数構造定数 $f\in\Lambda^3(\mathfrak{g})$ まわりの **$\Lambda^3$ 内計量変形（$\mathrm{Sym}^2(\mathfrak{g})$）方向のみ** | 半単純直積は別問題；**$\Lambda^3$ 外（全 $N^3$ 空間）では $SU(2)$ を含め全単純リー代数が反対称性崩壊方向に不安定** |
| **Thm. 5.1 / Prop. 5.2**（反ヤコビ 2 ブロック・$su(N+k)$ 切り詰め） | **2 パラメータ不変部分空間** $T(x,y)=x f_{\mathfrak{h}^3}+y T_{\mathfrak{h}\wedge V\wedge V}\subset\Lambda^3(\mathfrak{h}\oplus V)$ 上の閉じた写像のみ | この 2 次元部分空間の外（一般の $\Lambda^3$ や全 $N^3$ 空間）での安定性・大域収束は未証明 |
| **Prop. 6.1**（$c = 512/21$） | **$G_2$ 不変 5 次元部分空間 $V_5\subset\mathbb{R}^{8^3}$** 内の直線 $L$ を含む 3 次元部分空間での $x_{\mathbb{O}}$ まわり局所中心多様体のみ | $V_5$ の外（$G_2$ 対称性がわずかに破れた初期値）では不安定 28 方向により $x_{\mathbb{O}}$ から離脱する |

2. **浮動小数による主張を本文から排除し、2 層で自己完結させる**：本文は「純粋な手計算証明（Theorem / Proposition / Proof）」と「浮動小数なしの厳密計算機援用命題（Proposition, computer-assisted exact computation）」の 2 層のみで構成する。数値結果（512 次元スペクトル、$O_8$ 1 マス欠陥、$N=3,4$ 対称群数値確認、216 変種全数照合等）は §7 の Remark で速報 A〜G の Zenodo DOI を引用するに留める。
3. **先行速報 A〜G を読まなくても通読できる完全自己完結性**：速報 A のシュア・カシミール定理、速報 B の $\nabla I_{K_4}=4\mathrm{Tri}$、速報 E の $GL(N)\times O(N)$ 共変性と $V_5$ の 5 基底定義、速報 F の反ヤコビ 2 ブロック定理など、主定理の前提となる定義・補題はすべて本文中で述べ直して証明する。
4. **TeX 環境の安全性**：Hexagon 提出用の英語版は `article` クラス＋標準パッケージ（`amsmath, amssymb, amsthm, booktabs, hyperref`）のみを用い、`pdflatex` で警告・エラーなく通る最小構成にする。図は必須とせず、本文の数式と表だけで完結させる。

---

## 2. 題名・カテゴリーの決定

- **推奨題名（副題なし・簡潔な数学論文形式）**：
  > *The Triangle-Loop Contraction on Third-Order Tensors: Matrix-Sandwich Representation, Clifford Selection, Schur–Casimir Stability, and $SU(2)$ Uniqueness*
- **カテゴリー**：
  - **主カテゴリー：`math.RT`（Representation Theory）**
  - 理由：主定理群（Clifford / Hurwitz–Radon、シュア・カシミール安定性、$\mathrm{Sym}^2(\mathfrak{g})$ 分解と $SU(2)$ 唯一性、$su(N+k)$ 切り詰めと反ヤコビ 2 ブロック定理、$G_2$ 不変空間 $V_5$）は表現論が中核である。物理語彙を外す方針とも整合し、`math-ph` より読者層とのミスマッチが少ない。
  - 副カテゴリーが選択可能なら `math.DS`（Dynamical Systems）または `math.RA`（Rings and Algebras）を添える。

---

## 3. Claude Code 構成案に対する判断（入れる・足す・外す・順序）

Claude Code の叩き台（1〜7）は骨格として非常に良い。そこに以下の 3 点の調整を加える。

1. **【追加】反ヤコビ 2 ブロック定理と $su(N+k)$ 切り詰め（速報 F＋G §4）を §5 として入れる**：
   - これは 100% 純粋代数証明で閉じる美しい結果（2 変数 3 次方程式 $P_0, P_1$、平坦グラム条件、$su(N+k)$ 切り詰め、黄金整数環 $\mathbb{Z}[\phi]$ のノルム 1 方程式 $N^2 - Nk - k^2 = 1$）である。
   - §4 のリー代数結晶（$\lambda < 0$ のヤコビ相）の直後に置くことで、$\Lambda^3$ 上の正・負両符号の結晶が 1 本の理論として閉じる。
2. **【強化】$\Phi(X) = \sum_p M_p X M_p$ の Clifford 次数固有値を一般 $n$ の純粋証明（Proposition 3.2）として入れる**：
   - 速報 G では $n=8$（$-6, +6, -2, +2$）を検算したが、Clifford 関係 $M_a M_b + M_b M_a = -2\delta_{ab} I_n$ から任意の $n$ で $k$ 次積の固有値 $1 - (-1)^k(n - 1 - 2k)$ が数行の純粋証明で出る。
3. **【整理】$S(T)$ の $O(N)^3$ 共変性と $S = -\mathrm{Tri}$ は §2 に統合する**：
   - 「$S(T)$ が $O(N)^3$ 共変であること」（$M_j \mapsto X M_j Y^{\mathsf T}$ で 2 行証明）と「第 1・第 3 脚反対称で $S = -\mathrm{Tri}$」（1 行証明）は純粋証明なので §2 に置く。一方、「$O(N)^3$ より大きくない（$N=3,4$ 数値確認）」や「$O_8$ 欠陥 512/512」は §7 の Remark（速報 G 引用）へ完全に分離する。

### 確定した章構成（全 7 節＋AI 関与記、目安 12〜16 頁）

| 節 | 内容 | 証明の種別 |
| :---: | :--- | :--- |
| **§1** | **Motivation, Scope, and Main Results**：(i) 理論物理学的動機（「状態そのものから物理に必要な作用・演算子まで演算する」枠組みの探索から $\mathrm{Tri}(T)$ が導入され、既存の数理物理の方程式・構造と接続する結果が得られてきた経緯；物理的展開自体は主目的でないため [S] 等を自己引用）、(ii) 各定理の証明した値域・適用範囲（特殊初期値・不変部分空間・制限された摂動方向）と適用外の対比表、(iii) 主定理（Theorems 1–4, Propositions 1–3）の要約と既存分野（テンソル模型・Hurwitz–Radon・Vogel・リッチ流）との位置づけ | — |
| **§2** | **Matrix-Sandwich Representation and Symmetry**：$\mathrm{Tri}(T)_j = \sum_p M_p M_j M_p$、$GL(N)\times O(N)$ 共変性、階数 1 固定点、対称サンドイッチ $S(T)_j = \sum_p M_p M_j^{\mathsf T} M_p$ の $O(N)^3$ 共変性と第 1・第 3 脚反対称空間（$\Lambda^3$ を含む）での $S = -\mathrm{Tri}$、$\Lambda^3$ 上での $\nabla I_{K_4} = 4\,\mathrm{Tri}$ | 純粋証明 |
| **§3** | **Clifford Relations and Hurwitz–Radon Selection**：$M_0 = I_n,\ M_a M_b + M_b M_a = -2\delta_{ab}I_n$ からの 3 行証明 $\mathrm{Tri}(M_0,M_a)=((2-n)M_0,(n-2)M_a)$ と $\cos=(n-2)/n$、Hurwitz–Radon との接続、$\Phi(X)=\sum_p M_p X M_p$ の Clifford 次数 $k$ 固有値 $1-(-1)^k(n-1-2k)$ | 純粋証明 |
| **§4** | **Lie-Algebra Crystals, Schur–Casimir Stability, and $SU(2)$ Uniqueness**：$\mathrm{Tri}(f) = -(h^\vee/2)f$ の証明、シュア・カシミール安定性定理 $\mu(R) = 3 - C_2(R)/h^\vee$ の自己完結証明、古典系列全階数の明示成分（$SU(N\ge 3)$ の $d$ 記号、$SO(N\ge 7)$ の $\Lambda^4 V$、$Sp(n\ge 2)$ の $\Lambda^2_0 V$ の包含とカシミール値）＋例外型 5 種（および $SO(5), SO(6)$）の Brauer–Klimyk 厳密計算による $SU(2)$ 唯一性定理。Vogel 分解・リッチ流との接続は Remark に記載 | 純粋証明＋例外型 5 種のみ計算機援用厳密計算 |
| **§5** | **Anti-Jacobi Two-Block Crystals and $su(N+k)$ Truncations**：任意のコンパクト単純リー代数 $\mathfrak{h}$ と表現 $V$ 上の 2 ブロック 3 次方程式 $P_0, P_1$ と平坦グラム条件、$su(N+k)\supset su(N)\oplus su(k)\oplus u(1)$ 切り詰め、$\mathbb{Z}[(1+\sqrt{5})/2]$ のノルム 1 方程式 $N^2 - Nk - k^2 = 1$（$(2,1)\to G_2$ 3 形式 $\varphi$、$(5,3)\to 54\text{D}$） | 純粋証明 |
| **§6** | **Exact Center-Manifold Coefficient on the $G_2$-Invariant Subspace $V_5$**：$V_5$ 上の 14 単項式（全掲）、グノモン座標での $F^2$ 3 次縮約、$a_{uu}=0$ と $c = 4/3 + 484/21 = 512/21$、線形部分を保つ座標変換での 3 次係数不変性 | 計算機援用厳密計算（$\mathbb{Q}(\sqrt{7},\sqrt{42})$、浮動小数ゼロ）＋座標不変性の純粋証明 |
| **§7** | **Remarks on Numerical Observations and Open Problems**：数値確認事項（216 変種の全数照合、$O_8$ の 512D スペクトル、$\mathrm{Spin}(8)$ 分解と 1 マス欠陥、全 $N^3$ 空間での不安定性）は速報 A–G の Zenodo DOI 引用のみ。未解決問題（$\mathbf{350}$ 中立性、類 2・5 共役性、54D 結晶安定性、中立 140 方向の 3 次係数）を簡潔に列挙 | 引用・問題提起のみ |
| **末尾** | **Acknowledgements, Reproducibility, and Note on AI Assistance**：単独著者（Noriaki Kihara）、AI は貢献者に含めず、Claude（claude.ai / Claude Code）および Antigravity（Google Gemini）の役割分担（検算・記号計算・草稿補助）を透明に明記。再現スクリプトとハッシュ値は速報 G の Zenodo レコードを参照 | — |

---

## 4. 追加で引用すべき先行研究の候補（Claude Code にて書誌原典確認を依頼）

すでに速報 G で書誌確認済みの 8 件（Vogel 1999, Deligne 1996, Landsberg–Manivel 2006, Hurwitz 1923, Radon 1922, Harvey–Lawson 1982, Lauret 2013, Bryant 2006）に加え、Hexagon の「誠実な先行研究引用」要件を満たすため、以下の候補の書誌確認を推奨する。

### A. リー代数・表現論（§4・§5 の標準参照）
1. **Weyl 次元公式・古典系列のカシミール値・Brauer–Klimyk 公式の標準教科書**：
   - J. E. Humphreys, *Introduction to Lie Algebras and Representation Theory*, Graduate Texts in Mathematics **9**, Springer (1972)（または W. Fulton and J. Harris, *Representation Theory: A First Course*, GTM **129**, Springer (1991)）
   - Brauer–Klimyk 原典を直接引く場合：A. U. Klimyk, *Decomposition of a tensor product of irreducible representations of a semisimple Lie algebra into a direct sum of irreducible representations*, Amer. Math. Soc. Transl. (2) **76** (1968), 63–73（原著は Ukr. Mat. Zh. 1966；書誌要確認）。
2. **随伴カシミール・色因子恒等式（§2・§4）**：
   - P. Cvitanović, *Group Theory: Birdtracks, Lie's, and Exceptional Groups*, Princeton University Press (2008).（物理語彙を使わずに不変テンソル恒等式と Vogel/Deligne の文脈を数学的に参照できる）

### B. 合成代数・八元数・三対性（§3・§6・§7）
3. **八元数と三対性の標準総説**：
   - J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**(2) (2002), 145–205.（速報 F で引用済み、号数・DOI・arXiv を確認）

### C. テンソル模型（§2 の $\nabla I_{K_4} = 4\,\mathrm{Tri}$ と $O(N)^3$ 対称性）
4. **四面体・メロン型テンソル模型の原典**（速報 B で引用済み、Hexagon 用に最終確認）：
   - R. Gurau, *The $1/N$ expansion of colored tensor models*, Ann. Henri Poincaré **12** (2011), 829–847.
   - S. Carrozza and A. Tanasa, *$O(N)$ random tensor models*, Lett. Math. Phys. **106** (2016), 1531–1559.
   - I. R. Klebanov and G. Tarnopolsky, *Uncolored random tensors, melon diagrams, and the Sachdev–Ye–Kitaev models*, Phys. Rev. D **95** (2017), 046004.

### D. 等質空間のリッチ流（§4 Remark）
5. **両側不変計量のリッチ曲率公式**：
   - A. L. Besse, *Einstein Manifolds*, Ergebnisse der Mathematik **10**, Springer (1987).（特に Chapter 7 の等質空間公式）

### E. 中心多様体理論・数論（§5・§6）
6. **離散力学系の中心多様体縮約（§6）**：
   - J. Carr, *Applications of Centre Manifold Theory*, Applied Mathematical Sciences **35**, Springer (1981)（または J. Guckenheimer and P. Holmes, *Nonlinear Oscillations, Dynamical Systems, and Bifurcations of Vector Fields*, AMS **42**, Springer (1983)）.
7. **フィボナッチ平坦条件（§5）**：
   - I. Gessel, *Fibonacci is a Square* (Problem H-187), The Fibonacci Quarterly **10**(4) (1972), 417–419.（速報 F で引用済み）

---

## 5. 次の進め方（提案）

1. **Claude Code**：速報 G の Zenodo 公開・コミットを完了後、上記 §4 の追加候補文献の書誌確認を行う。
2. **執筆分担案**：速報 G の DOI が確定した段階で、本計画書 §3 の構成に沿って英語 LaTeX ソース（`pdflatex` ビルド検証済み）を作成する。証明の厳密点検（特に §4 の古典系列カシミール値導出と §5 の 2 ブロック恒等式）を両者でクロスチェックしてから Hexagon へ提出する。
