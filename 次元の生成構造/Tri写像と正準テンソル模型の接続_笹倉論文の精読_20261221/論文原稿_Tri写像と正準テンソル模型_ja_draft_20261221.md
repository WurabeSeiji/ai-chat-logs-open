# Tri 写像とテンソル模型：三角形の縮約の反復から見た、先行研究の課題への答えと共通の課題（原稿）

木原 範昭（株式会社WFシステム）

（原稿。1〜4 章の骨組み。2026-12-21）

---

## 1. 動機

本稿の著者は、3 添字の配列 T に三角形ループ積

　Tri(T)_ijk = Σ_{p,q,r} T_ipq T_qjr T_rpk

を繰り返し掛ける系を調べてきた。この系では、状態と規則が同じ 1 つの配列である。そこから時空と粒子を読み出すことを試みてきた。前報 [K1] では、この写像の固定点に状態が引き込まれるために、どのような対称性が要るかを調べた。

前報の参考文献として Tri に関する先行研究を精査しなおしたところ、笹倉による一連の研究が、極めて接近したものであることに気づいた。

- 笹倉 [S05a] は、3 添字のテンソルであいまいな空間（fuzzy space）を定め、その運動方程式として Tri(C) = λC と同じ形の方程式を立てた。そして、その解をリー群の不変テンソルから作った。
- 笹倉 [S07b, S10] は、同じ三角形の縮約を、テンソル模型の繰り込み（粗視化）の 1 歩として提案した。

著者が八元数の三角形ループから出発してたどり着いた写像は、笹倉がおよそ 20 年前に、別の動機から立てていたものであった。前報では [S10] だけを引用し、三角形の縮約による繰り込みの提案を [S10] のものとして書いていた。この提案は [S07b] が先である。この点は前報の v1.5 で訂正した。

そこで改めて、笹倉の 2005 年から 2026 年までの論文 33 本を精読し、Tri 写像との関係を整理しなおした。笹倉はその後、正準テンソル模型へ進み、波動関数がリー群対称な配位にピークをもつことを示している [OS17a, OS17b, S21, KS21]。著者は、Tri を発展そのものとして反復し続け、固定点のまわりの倍率を厳密な有理数で求めてきた。入り方は異なるが、共通する点が 3 つある。3 添字の配列だけを変数とすること、対称性を仮定せずに選ばれるものとして扱うこと、テンソルから時空をどう読むかを問うことである。

本稿は次の 3 つを述べる。

1. 笹倉の研究で課題として残されていた点のうち、Tri の反復の側で答えを与えた点（2 章、本稿の主張）。
2. 笹倉の論文で示されていて、著者が気づいていなかった点（3 章）。
3. 両者に共通の課題と、笹倉の論文から気づいた課題（4 章）。

2 章の答えは、いずれも Tri の反復という系での答えである。正準テンソル模型そのものの中での答えではない。

---

## 2. 主張：先行研究の課題に、Tri の反復の側で答えを与えた点

各項は、笹倉の論文に書かれた課題と、それに対する本稿・前報の結果の組である。

### 2.1 対称性は選ばれるのか

- **課題**：[S05a] の結びは、解のうちどれだけがリー群対称かを問い、多くがそうなら「この世界の対称性の起源」の説明になると書く。[S13b] の結びは、対称性が好まれるかを調べるのは興味深いと書く。一方 [S09a] は、対称な配位は配位の空間で体積ゼロであり、実際上無視できるとする。
- **答え**：[K1] の命題 11.1。54 次元の結晶 U* = su(5) ⊕ 3(5 ⊕ 5bar) は、全空間では鞍型の特異点である。それでも、su(5) とともに 3 つの複製に既約に作用する対称性を要求した不変部分空間の中では、局所的に引き込む。その部分空間の上の DTri(U*) の特性多項式は (x−3)(x+21/8)(x−33/16)⁸ で、有理数で厳密に求めた。体積ゼロの対称な配位が、引き込みの条件によって選ばれる。

### 2.2 対称な固定点の安定性

- **課題**：[S13a] 4 節では、群対称な配位（例：3j 記号）が正準テンソル模型の古典の流れの固定点になるが、安定性は解析されていない。[S07a, S08] は作用を S = W² にとるので、解は作り方から安定であり、安定性そのものは問われていない。
- **答え**：[K1] は、結晶の安定性を写像の倍率で厳密に与えた。全空間では不安定な向きをもつ鞍であること、不変部分空間の中では引き込むこと、減衰 κ の窓（しきい値 3/4、16/29、210/401、…）で引き込みが開くこと、を示した。

### 2.3 作用を選ぶ原理が無い

- **課題**：[S07a, S08, S09b, S12b, ST19] は、ガウス解をもつ作用が複雑で不自然であり、作用を選ぶ原理が無いことを繰り返し課題として挙げる。
- **答え**：著者の系は作用を選ばない。Tri だけを置き、状態がそのまま規則として働く。前報群の結果は、全てこの 1 つの写像から出ている。

### 2.4 反対称の側

- **課題**：[S06, S07a, S11a IV 節, S12a 7 節] は、重力を目標として完全対称なテンソルに絞った。反対称の部分は「解析を簡単にするため」に置かれた。
- **答え**：[K1] の結果は、リー代数の構造定数の側（Λ³）にある。結晶とその倍率を、反対称の側で厳密に求めた。

### 2.5 計算の大きさと厳密さ

- **課題**：[S06, S07a, S08] では、計算資源のために L = 2〜10 が限界であり、4 次元は単精度に落としている。
- **答え**：著者は、N = 64 と 512 の配列で反復を長く走らせ [K2, K3, K4]、固定点の倍率と安定性を有理数・整数で厳密に求めた [K1, K3]。

### 2.6 振動と時間

- **課題**：[S13b] の結びは、N = 2 の波動関数に振動が無いことを指摘し、「時間は振動を数えて測る」「振動を含まない理論は捨てるべき」と書く。[CSS16] の結びは、運動方程式が時間について 1 階であり、波の伝播をどう実現するかは分かっていないと書く。
- **答え**：Tri の反復は振動を含む。2×2×2 の符号配列を敷き詰めた状態は、2 歩ごとに符号が行って戻る [K3]。そこに種を入れると、周期と種の強さの積がほぼ一定（約 120）の長い周期のうなりが現れる [K4]。

### 2.7 テンソルから空間を読む

- **課題**：[S05a] 5 節は、解からラプラシアンのスペクトルを得られず、解を空間として読めなかったと書く。
- **答え（仮説）**：[K4] は、種なしの詰めた状態から、0〜7 次の 8 本の倍音と、全体に対するベース波を読み、位相差で等間隔の格子を読む方法を示した。倍音の構造は整数で厳密に確かめた。格子と読むことは仮説であり、検証が要る。

### 2.8 本稿で新しく示すこと（1）：波動関数の分母の中の Tri

- **背景**：[S13b] の N = 2 の厳密な波動関数の分母は −(1/4)Σ Tr[M^(a), M^(b)]² で、局所性の尺度である。[NSS14] の式 (3.14) の B(P) と同じものである。[NSS14] 4.1 節は、N = 3 の S3 不変部分空間で波動関数が発散しうる面を 4 つ挙げ、そのうち 2 つ（2x₂ + x₃ = 0、−x₁ + x₃ = 0）には運動学的な特徴づけが見つからず「力学に根ざしている」と書いている。
- **恒等式（一般の N）**：M^(a)_bc = P_abc とおく。
  - 完全対称な P では、B = 輪 − 四面体 = ½ Σ ‖[M^(a), M^(b)]‖² ≥ 0。四面体の勾配は 4 Tri(P)、輪の勾配は 4 Sym(P·K)（K_ab = P_acd P_bcd）。したがって、球面の上の B の停留点の式は Sym(P·K) − Tri(P) = μP である。
  - 証明は添字の数え方による。Σ Tr(M^a M^b M^a M^b) の 4 つの P はどの 2 つも 1 本の添字で結ばれ四面体になる。Σ Tr(M^a M^a M^b M^b) は Tr K² になる。対称行列の交換子は反対称なので Tr C² = −‖C‖² である。
  - 実験 1（N = 2・3）と実験 4 [A]（N = 4）で、記号の厳密計算により確かめた。
  - 完全反対称な P（Λ³）では、½ Σ ‖[M^(a), M^(b)]‖² = 四面体 + 輪 になり、四面体の符号が逆になる（実験 4 [B]、N = 5・6）。
- **B = 0 の上**：全ての M^(a) が可換で、局所性が最大の場所である。そこでは P = Σ p_i u_i u_i u_i（正規直交基底）と書け、Tri は各点の重みを 3 乗する写像 p_i → p_i³ になる（実験 1）。[S12b] の「可換かつ結合的なら独立な点の集まり」と同じ事実である。
- **N = 2**：λ ≠ 0 の Tri の固定点は全て B = 0 の上にある（実験 1、図 2）。
- **N = 3（S3 不変部分空間）**（実験 2、図 3）：
  - 実数の固定点は射影的に 7 個ある（核 1 個を含む）。
  - B = 0 となる実数の点はちょうど 3 個で、3 個とも λ ≠ 0 の Tri の固定点である。(1,1,1)（1 点）、(1,0,0) と (1,2/5,−4/5)（同じ重みの 3 点）である。
  - 発散面の上で B を因数分解すると、L3 の上で 18x₂²(2x₁ − 5x₂)²、L4 の上で 18(x₁ − x₂)⁴ になる。どちらも、実数の零点はちょうど Tri の固定点である。「力学に根ざしている」とされた 2 つの面について、そこで B が消える点は Tri の固定点である、という特徴づけが得られる。
  - 部分空間の中の倍率（規格化した写像 F の倍率。動径方向の 3 を除く）は、B = 0 の 3 点で {0, 0} または {0, 1} で、反発する向きが無い。B ≠ 0 の 3 点は反発する（(3 ± √33)/2 など）。
- **全空間では鞍**（実験 4 [C]）：完全対称なテンソル全体（N = 3 で 10 次元）では、1 点 (1,1,1) は倍率 0（7 重）と 1（回転の向き）で強く引き込む。同じ重みの 3 点は、重みの差の 2 つの向きに倍率 3 をもつ鞍である。部分空間の中では反発せず、全空間では鞍になる。これは [K1] の結晶 U* と同じ形である。

### 2.9 本稿で新しく示すこと（2）：結晶 U* と 2005 年の解の形

実験 3（整数の厳密計算、図 4）。

- [S05b] の形 C_iBC = k (J_i)_BC（i は群の側、B, C は表現の側）をそのまま置くと、Tri(C) = 0 になる（Tri の核）。Tri の輪では C_ipq の 3 番目の添字が次の C_qjr の 1 番目に入るが、この形では 1 番目は群の側、3 番目は表現の側にしか値がないので、輪がつながらない。
- この形を全反対称化したブロック（Σ_c B_cc）だけでは、Tri の固定点にならない。
- 構造定数のブロック B_f とこのブロックの張る平面 x B_f + y Σ_c B_cc の上で、Tri は平面を自身に写し、固定点の条件は y (5x + 3y)(5x² − 8xy + 5y²) = 0 である。実数の固定点は 2 つだけで、純粋なリー代数（1 : 0）と U*（−3/5 : 1）である。
- したがって U* は、[S05a] の言う「リー群の不変テンソルから作る解」の一つである。[S05b] の生成子のブロックを全反対称化し、構造定数と決まった比で混ぜたときにだけ、Tri の固定点になる。

---

## 3. 気づき：笹倉の論文で示されていて、著者が気づいていなかった点

- **Tri の固定点はリー群の不変テンソルから一般に作れる** [S05a] 3 節。著者の結晶（リー代数の構造定数、八元数の積表）はこの構成の例に当たる。
- **ガウス型の固定点のまわりの倍率** [S10] 4 節。繰り込みの写像の線形化の固有値（K = 0 で 3、K = 2 で 1、K = 3 で (3/5)^(3/2)、…）が求められている。固定点を写像の倍率で調べることは、笹倉が先に行っていた。K = 0 の 3 は、Tri が 3 次の斉次式であることから来る動径の倍率で、[K1] の特性多項式の (x − 3) と同じ由来である。
- **非結合性は物理的に必要** [S11a] 脚注 34。有限な結合的代数は行列代数になってしまう（ウェダーバーンの定理）。著者が八元数（非結合）を出発点にしたことと合う。
- **可換かつ結合的なら、独立な点の集まりにすぎない** [S12b] 式 (2.20)。2.8 節の「B = 0 の上で Tri は各点の重みを 3 乗する」と同じ事実の別の面である。
- **巡回対称な実テンソル = 完全対称 + 完全反対称**、そして複素の一般化エルミートなテンソルと同じ自由度 [S11a] 式 (1)〜(5)。著者の反対称の結晶は、この枠の中に入る。
- **対称性で動かない部分空間に制限すると厳密に解ける** [NSS14] 4 節（S₃ で動かない部分空間に沿う流れは Σ_a H_a の 1 本だけ）。[K1] で su(5) 不変部分空間に制限して特性多項式を出したのと同じ手続きである。
- **計量はテンソルの 2 次のモーメントとして読める** [SS15] 式 (36)、[CSS16] 式 (31)。局所的な完全対称テンソルから計量を読む式が、具体的に与えられている。
- **ベクトル・行列の模型では重力が出ず、3 添字が最小** [S11b]。**ユークリッド符号は矛盾する** [S11b]。
- **対称性の高いピークは高いが少なく、低いピークは低いが多い**（高さと多さの競争）[ST19, S20a]。
- **宇宙の始まりは、非対称な配位を捨てていく過程** [S21]。

---

## 4. 課題

### 4.1 共通の課題

- テンソルから時空を読む手続き（読出し）。笹倉はランク分解とパーシステントホモロジー [KOS18]、2 次のモーメント [SS15, CSS16]、著者は位相差と倍音 [K4]。
- 時間の扱い。笹倉は 1 階のハミルトン流と、2 階の現象（波の伝播）の欠如。著者は反復の歩みと、発展方向の目盛りに種が要ること [K4]。
- 大きな N で、対称な配位が支配するか。
- ゲージ対称性の由来。笹倉 [NSS14] の結びは「なぜ宇宙がさまざまなゲージ対称性をもつ一様な時空か」に触れる。著者 [K1] は引き込みが要求する対称性として扱う。

### 4.2 笹倉の論文から気づいた課題

- 著者の結晶は、正準テンソル模型の波動関数のピークの一つか。反対称の側を含む一般化エルミートな模型 [S11b] で問う必要がある。
- N = 3 では、S3 不変部分空間の外で B = 0 と Tri の固定点の関係を調べていない。N ≥ 4 では、厳密な波動関数が無い。B ≠ 0 の固定点（N = 3 で 3 個）が、波動関数の何に当たるかも分かっていない。
- 完全対称な側で Tri が強く引き込む先は 1 点（ランク 1）の配位である。[KOS18] の古典解では、ランク 1 の配位が宇宙の誕生（t = −1）に当たる。この 2 つの関係は調べていない。
- 著者の状態から、[SS15, CSS16] の 2 次のモーメントで計量を読むとどうなるか。
- [CSS16] の臨界次元 d = 6 と、著者の 2×2×2・3 方向の読みとの関係。
- 高さと多さの競争 [ST19] を、Tri の引き込みの窓（κ のしきい値）と比べること。

---

## 5. 計算と図の一覧

全て記号・有理数・整数の厳密計算で、乱数・規格化・浮動小数点による判定は使っていない（図の格子の評価と、実験 2 の補助の確認だけ浮動小数点）。

| 実験 | 内容 | 結果 |
|---|---|---|
| 1 | B = 輪 − 四面体、勾配、停留点の式、対角な配位、N = 2 の固定点と B の停留点 | N = 2・3 で恒等式が成立。N = 2 の λ ≠ 0 の固定点は全て B = 0 |
| 2 | N = 3 の S3 不変部分空間の固定点（グレブナー基底）、発散面、B = 0 の点、部分空間の中の倍率 | 実数の固定点 7 個。B = 0 の点 3 個は全て固定点で、L3・L4・L1 の上 |
| 3 | 結晶 U* と [S05b] の形の照合 | 形そのものは Tri の核。平面の上の固定点はリー代数と U* の 2 つだけ |
| 4 | 恒等式の N = 4、反対称の側（N = 4・5・6）、N = 3 の固定点の全空間での倍率 | N = 4 で成立。Λ³ では ½Σ‖[M,M]‖² = 四面体 + 輪。同じ重みの点は全空間で倍率 3 の鞍 |

図 1：主張のパネル。図 2：N = 2 の球面の上の B と固定点。図 3：N = 3 の S3 不変部分空間の B、発散面、固定点。図 4：U* の平面の上の固定点。

プログラム：このフォルダの `exp01_…py`〜`exp04_…py`、`figure_tri_and_canonical_tensor_model_…py`。出力は `results/` の同名の txt と png。実験 3 は [K1] の実験 11 のプログラムを読み込んで同じ整数の基底を使う。

---

## 参考文献

### 外部の論文

書誌は INSPIRE-HEP から取得した（`fetch_bibliography_…py`、出力は `results/` の同名の txt と json）。キーの年は arXiv に公開された年で、雑誌の年と異なるものがある（例：[S07b] は arXiv 2007 年、雑誌 2008 年）。

- [S05a] N. Sasakura, "An Invariant approach to dynamical fuzzy spaces with a three-index variable", Mod.Phys.Lett.A 21 1017 (2006), doi:10.1142/S0217732306020329, arXiv:hep-th/0506192
- [S05b] N. Sasakura, "An Invariant approach to dynamical fuzzy spaces with a three-index variable: Euclidean models", Bulg.J.Phys. 33(s1) 457 (2006), arXiv:hep-th/0511154
- [S06] N. Sasakura, "Tensor model and dynamical generation of commutative nonassociative fuzzy spaces", Class.Quant.Grav. 23 5397 (2006), doi:10.1088/0264-9381/23/17/017, arXiv:hep-th/0606066
- [S07a] N. Sasakura, "The Fluctuation spectra around a Gaussian classical solution of a tensor model and the general relativity", Int.J.Mod.Phys.A 23 693 (2008), doi:10.1142/S0217751X08038536, arXiv:0706.1618
- [S07b] N. Sasakura, "The Lowest modes around Gaussian solutions of tensor models and the general relativity", Int.J.Mod.Phys.A 23 3863 (2008), doi:10.1142/S0217751X0804130X, arXiv:0710.0696
- [S08] N. Sasakura, "Emergent general relativity on fuzzy spaces from tensor models", Prog.Theor.Phys. 119 1029 (2008), doi:10.1143/PTP.119.1029, arXiv:0803.1717
- [S09a] N. Sasakura, "Gauge fixing in the tensor model and emergence of local gauge symmetries", Prog.Theor.Phys. 122 309 (2009), doi:10.1143/PTP.122.309, arXiv:0904.0046
- [S09b] N. Sasakura, "Emergent general relativity in the tensor models possessing Gaussian classical solutions", AIP Conf.Proc. 1243(1) 76 (2010), doi:10.1063/1.3460182, arXiv:0911.1170
- [S10] N. Sasakura, "A Renormalization procedure for tensor models and scalar-tensor theories of gravity", Int.J.Mod.Phys.A 25 4475 (2010), doi:10.1142/S0217751X10050433, arXiv:1005.3088
- [S11a] N. Sasakura, "Tensor models and 3-ary algebras", J.Math.Phys. 52 103510 (2011), doi:10.1063/1.3654028, arXiv:1104.1463
- [S11b] N. Sasakura, "Canonical tensor models with local time", Int.J.Mod.Phys.A 27 1250020 (2012), doi:10.1142/S0217751X12500200, arXiv:1111.2790
- [S12a] N. Sasakura, "Uniqueness of canonical tensor model with local time", Int.J.Mod.Phys.A 27 1250096 (2012), doi:10.1142/S0217751X12500960, arXiv:1203.0421
- [S12b] N. Sasakura, "Fuzzy spaces from tensor models, cyclicity condition, and n-ary algebras", PoS CORFU2011 059 (2011), doi:10.22323/1.155.0059, arXiv:1203.6170
- [S13a] N. Sasakura, "A canonical rank-three tensor model with a scaling constraint", Int.J.Mod.Phys.A 28 1350030 (2013), doi:10.1142/S0217751X13500309, arXiv:1302.1656
- [S13b] N. Sasakura, "Quantum canonical tensor model and an exact wave function", Int.J.Mod.Phys.A 28 1350111 (2013), doi:10.1142/S0217751X1350111X, arXiv:1305.6389
- [NSS14] G. Narain, N. Sasakura, Y. Sato, "Physical states in the canonical tensor model from the perspective of random tensor networks", JHEP 01 010 (2015), doi:10.1007/JHEP01(2015)010, arXiv:1410.2683
- [SS15] N. Sasakura, Y. Sato, "Constraint algebra of general relativity from a formal continuum limit of canonical tensor model", JHEP 10 109 (2015), doi:10.1007/JHEP10(2015)109, arXiv:1506.04872
- [CSS16] H. Chen, N. Sasakura, Y. Sato, "Equation of motion of canonical tensor model and Hamilton-Jacobi equation of general relativity", Phys.Rev.D 95(6) 066008 (2017), doi:10.1103/PhysRevD.95.066008, arXiv:1609.01946
- [OS17a] D. Obster, N. Sasakura, "Symmetric configurations highlighted by collective quantum coherence", Eur.Phys.J.C 77(11) 783 (2017), doi:10.1140/epjc/s10052-017-5355-y, arXiv:1704.02113
- [OS17b] D. Obster, N. Sasakura, "Emergent symmetries in the canonical tensor model", PTEP 2018(4) 043A01 (2018), doi:10.1093/ptep/pty038, arXiv:1710.07449
- [KOS18] T. Kawano, D. Obster, N. Sasakura, "Canonical tensor model through data analysis: Dimensions, topologies, and geometries", Phys.Rev.D 97(12) 124061 (2018), doi:10.1103/PhysRevD.97.124061, arXiv:1805.04800
- [ST19] N. Sasakura, S. Takeuchi, "Numerical and analytical analyses of a matrix model with non-pairwise contracted indices", Eur.Phys.J.C 80(2) 118 (2020), doi:10.1140/epjc/s10052-019-7591-9, arXiv:1907.06137
- [S20a] N. Sasakura, "Numerical and analytical studies of a matrix model with non-pairwise contracted indices", PoS CORFU2019 192 (2020), doi:10.22323/1.376.0192, arXiv:2004.07419
- [S21] N. Sasakura, "Phase profile of the wave function of canonical tensor model and emergence of large space—times", Int.J.Mod.Phys.A 36(29) 2150222 (2021), doi:10.1142/S0217751X21502225, arXiv:2104.11845
- [KS21] T. Kawano, N. Sasakura, "Emergence of Lie group symmetric classical spacetimes in the canonical tensor model", PTEP 2022(4) 043A01 (2022), doi:10.1093/ptep/ptac045, arXiv:2109.09896

### 著者の論文（自己引用）

- [K1] 木原 範昭『引き込みが要求する対称性：三角形ループのテンソル写像の鞍型特異点と、リー代数・黄金数体・八元数の必然的な接続』(Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions), Zenodo, v1.5 (2026-12-21), doi:10.5281/zenodo.25466554（Concept DOI 10.5281/zenodo.24734461）; Hexagon hexagon:2612.00191; XSci doi:10.66977/xsci.2612.001g
- [K2] 木原 範昭『三次元正方配列の三角形ループ積で、全ての状態に毎歩シードを入れ続ける数値実験』(Numerical Experiment of Adding a Seed to Every State at Every Step in the Triangle-Loop Product of a 3D Cubic Array), Zenodo, v1.3 (2026-12-21), doi:10.5281/zenodo.25467178（Concept DOI 10.5281/zenodo.25260553）; XSci doi:10.66977/xsci.2612.001i
- [K3] 木原 範昭『三次元正方配列の三角形ループ積で、基点として使える初期値』(An Initial Value Usable as a Base Point in the Triangle-Loop Product of a 3D Cubic Array), Zenodo, v1.3 (2026-12-21), doi:10.5281/zenodo.25467177（Concept DOI 10.5281/zenodo.25323242）; XSci doi:10.66977/xsci.2612.001h
- [K4] 木原 範昭『三次元正方配列の三角形ループ積で、種なしの状態にある局在した倍音構造とベース波』(Localized Harmonic Structure and Base Wave in the Seedless State of the Triangle-Loop Product of a 3D Cubic Array), Zenodo, v1.2 (2026-12-21), doi:10.5281/zenodo.25467179（Concept DOI 10.5281/zenodo.25454507）; XSci doi:10.66977/xsci.2612.001j
