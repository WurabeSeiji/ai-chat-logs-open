# Hexagon 調査：Lecca・Velasco 論文と三角形ループ積 Tri の接点（確認と検算）

- 日付：2026-12-13
- 位置づけ：次の論文の材料の一つ。Hexagon に出ている他の方の論文を読んで得た接点を、引用元とあわせて記録する。
- 作業：調査メモ（付録 A、木原が Claude との会話で作成）を受けて、Claude Code が原 PDF の確認と検算を行い、続けて Hexagon 論文（木原、hexagon:2612.00191v1）第 13 節の未解決 2 点を調べた。
- 状態：2 節から 5 節の式は、6 節のプログラムで確かめた。4 節の証明は手で書いたもので、他の方の確認はまだ受けていない。

## 1. 引用元

**[LV]** Yuri Ximenes Lecca, Willian Goulart Gomes Velasco, *Algebra-Valued Yang-Mills-Type Theories: Polynomial Obstructions and Holonomy Reductions*, Hexagon, hexagon:2611.00413v2（区分 math-ph）。

- 要旨のページ：https://hexagonmath.org/2611.00413v2
- PDF：https://hexagonmath.org/pdf/2611.00413v2
- 読んだ PDF の sha256：`03de3a71fd6635cb6110fb7dfaab5050f32df4a2d581b4473d900b06ab1ab4b7`（2026-12-13 取得、31 ページ）
- 版の日付：調査メモの表では 2026-11-13。要旨のページには 11/13 と 11/25 の両方が出ている（どちらが v2 の日付かは確かめていない）。

**[K]** Noriaki Kihara, *Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions*, Hexagon, hexagon:2612.00191v1（区分 math.DS、2026-12-02）。https://hexagonmath.org/2612.00191v1

以下、[LV] の式は読んだ PDF のページで示す。記法は [K] に合わせる。

$$\mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}T_{qjr}T_{rpk}$$

## 2. [LV] の該当箇所と、原文の確認

[LV] に Tri は出てこない。三重線形の対象はヤコビエーターだけである。接点は G₂ の箇所（命題 4.7、p.21〜23）の縮約恒等式にある。

### 2.1 原文に印刷されている式

| 場所 | 印刷されている内容 |
|---|---|
| p.3、(2.1)(2.2) | $[x,y]_*=x*y-y*x$、$\mathrm{Assoc}_*(x,y,z)=(x*y)*z-x*(y*z)$、$\mathrm{Jac}(x,y,z)=[[x,y],z]+[[y,z],x]+[[z,x],y]$ |
| p.9 | $\mathrm{Im}(\mathbb O)$ で $\mathrm{Jac}(x,y,z)=6\,\mathrm{Assoc}_{\mathbb O}(x,y,z)$、リー核は自明 |
| p.21、命題 4.7 | $\varphi_{abc}(*\varphi)_{bcde}=4\varphi_{ade}$（Fano 平面の向きで） |
| p.22、命題 4.7 の証明 | $\varphi_{eab}\varphi_{ecd}=\delta_{ac}\delta_{bd}-\delta_{ad}\delta_{bc}-(*\varphi)_{abcd}$ |
| p.23 | $\varphi_0=e^{123}+e^{145}+e^{167}+e^{246}-e^{257}-e^{347}-e^{356}$、$*\varphi_0=e^{4567}+e^{2367}+e^{2345}+e^{1357}-e^{1346}-e^{1256}-e^{1247}$ |
| p.21〜22、命題 4.7(2) | 3 次のはんだ付け形式の $\mathfrak g_2$ 成分は、$\Lambda^3\mathbb R^7=\Lambda^3_1\oplus\Lambda^3_7\oplus\Lambda^3_{27}$ が $\Lambda_{14}$ を含まないのでシューアの補題により消える |
| p.25、定理 5.3 | リー型（$\mathrm{Jac}=0$）と非リー型（$\mathrm{Jac}\neq0$）の二分 |
| p.27〜28 | 八元数の例：無質量の安定化部分は 2 次元、直交する 6 次元が質量 $v$ |
| p.29、6.2 節 | $\mathfrak u(k;CD^l(\mathbb R))$ は $l\in\{1,2\}$ でリー代数、$l\ge3$ で非リー |

### 2.2 符号の食い違い（p.22）

p.23 の $\varphi_0$ と $*\varphi_0$ をそのまま使って整数で計算すると、次のとおりになる。

- 印刷された $*\varphi_0$ は、$\varphi_0$ のホッジ双対（向き $e^{1\cdots7}$）に一致する。
- p.21 の $\varphi_{abc}(*\varphi)_{bcde}=+4\varphi_{ade}$ は成り立つ。
- p.22 の恒等式は、印刷の「$-(*\varphi)_{abcd}$」では成り立たず、「$+(*\varphi)_{abcd}$」で成り立つ。

$$\varphi_{eab}\varphi_{ecd}=\delta_{ac}\delta_{bd}-\delta_{ad}\delta_{bc}+(*\varphi)_{abcd}$$

p.22 の符号は、同じ論文の p.21 と p.23 に対して逆である。誤植と見えるが、著者には確かめていない。[LV] の (4.9)〜(4.11) がこの符号にどう依存するかは調べていない。

調査メモ（付録 A の 5.4）は、p.22 の「$-(*\varphi)$」をそのまま使い、p.21 を「$-4$」として引いていた。2 か所の符号が逆で、打ち消し合って結論は正しい。

### 2.3 Tri(φ) の検算

正しい符号で、$\mathrm{Tri}(\varphi)_{ijk}=\varphi_{ipq}\varphi_{qjr}\varphi_{rpk}$ に $\varphi_{qjr}\varphi_{rpk}=\delta_{qp}\delta_{jk}-\delta_{qk}\delta_{jp}+(*\varphi)_{qjpk}$ を入れる。

- 第 1 項：$\varphi_{ipq}\delta_{qp}\delta_{jk}=0$
- 第 2 項：$-\varphi_{ipq}\delta_{qk}\delta_{jp}=-\varphi_{ijk}$
- 第 3 項：$\varphi_{ipq}(*\varphi)_{qjpk}=+4\varphi_{ijk}$
- 合計：$\mathrm{Tri}(\varphi)=3\varphi$。$\lVert\varphi\rVert^2=42$ なので $U=\varphi/\sqrt{42}$ に対して $\mathrm{Tri}(U)=\tfrac1{14}U$。

[K] の値（G₂ 3 形式で $\lambda=1/14$）と一致する。整数の計算で各項を確かめた。あわせて、$\mathrm{Im}(\mathbb O)$ で $\mathrm{Jac}=6\,\mathrm{Assoc}$ が成り立つこと、結合子の成分が $\mathrm{Assoc}(e_a,e_b,e_c)_d=2(*\varphi)_{abcd}$ であることも確かめた。

[K] のプログラムの $\varphi$（ケーリー＝ディクソン表の虚部）は [LV] の $\varphi_0$ と成分が違う規約で、自分のホッジ双対に対しては $-(*\varphi)$ の側が成り立つ。$\mathrm{Tri}(\varphi)=3\varphi$ は規約によらない。

## 3. 一般の恒等式：Tri = リー項 ＋ ヤコビエーター項

調査メモの提案（付録 A の 5.5）は、厳密な恒等式として立つ。

**恒等式。** 完全反対称な $f$ について

$$\mathrm{Tri}(f)=-\tfrac12K\!\cdot\!f+\tfrac12C(f)$$

ここで $K_{ir}=\sum f_{ipq}f_{rpq}$（1 脚のグラム行列）、$(K\!\cdot\!f)_{ijk}=\sum K_{ir}f_{rjk}$、$J_{abcd}=\sum_e(f_{abe}f_{ecd}+f_{bce}f_{ead}+f_{cae}f_{ebd})$（ヤコビエーターの成分）、$C(f)_{ijk}=\sum f_{ipq}J_{qjpk}$ である。

*導出。* $\sum f_{ipq}J_{qjpk}$ の 3 項は、順に $\mathrm{Tri}(f)_{ijk}$、$\sum f_{ipq}f_{jpr}f_{rqk}=\mathrm{Tri}(f)_{ijk}$（$p$ と $q$ を入れ替えて反対称性を 2 回使う）、$\sum f_{ipq}f_{pqr}f_{rjk}=(K\!\cdot\!f)_{ijk}$ である。よって $C=2\,\mathrm{Tri}+K\!\cdot\!f$。$\square$

| 対象 | リー項 $-\tfrac12K\!\cdot\!f$ | ヤコビエーター項 $\tfrac12C$ | Tri |
|---|---|---|---|
| $\mathfrak{su}(2)$（$f=\varepsilon$） | $-1$ | $0$ | $-1$ |
| G₂ の $\varphi$ | $-3$ | $+6$ | $+3$ |
| $\mathfrak{su}(5)$（54 次元結晶の中のブロック） | $-1/288$ | $0$ | $-1/288$ |
| 54 次元結晶 $U^*$（$\lVert U\rVert=1$） | $-1/108$ | $+5/324$ | $+1/162$ |

（各行は「その数 × $f$」の意味。$\varphi$ と $\mathfrak{su}(2)$ は整数の厳密計算、ほかは倍精度で残差 $10^{-17}$ 以下。）

- **リー代数では $J=0$** なので $\mathrm{Tri}(f)=-\tfrac12K\!\cdot\!f=-\tfrac{h^\vee}2f$ となり、[K] の命題 7.1 の別証明になる。
- **結晶条件の言い換え。** グラムが平坦（$\lVert U\rVert=1$、$K=I/N$）なら、$\mathrm{Tri}(U)=\lambda U$ は $C(U)=(2\lambda+\tfrac1N)U$ と同値である。$\lambda>0$ の結晶は、ヤコビエーター項がリー項を上回るもの、と言える。
- **調査メモの「$-1$ から $+3$ へ」は分け方が違う。** メモの $-1+4$ は $\delta\delta$ の項と $*\varphi$ の項への分け方で、G₂ に固有の恒等式に頼っている。一般化できるのは上の $-3+6$ のほうである。
- **54 次元結晶**（フィボナッチ族 $(N,k)=(5,3)$）：$C(U)=\tfrac5{162}U$ が残差 $9\times10^{-18}$ で成り立つ。ヤコビエーターの大きさは $\lVert J\rVert^2=5/54$ で、$\mathfrak{su}(5)$ の脚が 2 本の成分に $8/9$、0 本（3 つの複製の間だけ）の成分に $1/9$ ある。
- **同じ作り方の族** $T(x)=x f_{\mathfrak{su}(5)}+T_{\mathfrak h\wedge V\wedge V}$ の 7 点（$x=-1,-\tfrac35,-\tfrac12,0,\tfrac12,\tfrac35,1$）では、$C$ が $T$ に比例するのは $x=-\tfrac35$ だけだった。$x=+\tfrac35$ はグラムが平坦でも結晶にならない。

## 4. リー乗数公式 $\mu_R=3-C_2(R)/h^\vee$ の一般証明

[K] の命題 7.3 は 6 つの代数で厳密に確かめただけで、一般の証明は「未解決」としていた（7.2 節、第 13 節、付録 B の 1）。証明に向けた候補の恒等式 (\*\*) は 8 つの代数で数値的に確かめてあった（`hexagon_exp4c`）が、(\*\*) そのものも、(\*\*) から公式までの段階も証明していなかった。以下でこの 2 つを埋める。

結論を先に書くと、3 節の分解は証明には要らなかった。鍵は、対称行列を階数 1 の和に分けると (\*\*) がヤコビ則そのものになることである。

### 4.1 設定（[K] 7.1 節、7.2 節と同じ）

$f$ はコンパクト単純リー代数の完全反対称な構造定数で、$\sum f_{abc}f_{dbc}=h\,\delta_{ad}$。$(T_a)_{bc}=-f_{abc}$（$T_a=\mathrm{ad}\,e_a$）、$T(x)=\sum x_aT_a$。対称行列 $A$ に対して

$$\Omega(A)=\sum_pT_pAT_p,\qquad Z_j(A)=\sum_{p,c}f_{jpc}T_pAT_c,\qquad W_j(A)=\sum_pT(Ae_p)\,T_jT_p$$

とおく。$\delta_Af$ の $j$ スライスは $AT_j+T_jA+T(Ae_j)$ である。

### 4.2 補題（階数 1）

$A=aa^{\mathsf T}$、$\mathrm{ad}_a=T(a)$ のとき

$$\Omega(aa^{\mathsf T})=\mathrm{ad}_a^2,\qquad W_j=\mathrm{ad}_a\,T_j\,\mathrm{ad}_a,\qquad Z_j=-\mathrm{ad}_a\,T_j\,\mathrm{ad}_a.$$

*証明。* 内積の不変性 $\langle[x,y],z\rangle=\langle x,[y,z]\rangle$ を使う。

- $\Omega(aa^{\mathsf T})v=\sum_p[e_p,a]\,\langle a,[e_p,v]\rangle=\sum_p[e_p,a]\,\langle e_p,[v,a]\rangle=[[v,a],a]=\mathrm{ad}_a^2v$。
- $Ae_p=a\,\langle a,e_p\rangle$ なので $W_j=\sum_p\langle a,e_p\rangle\,\mathrm{ad}_a\,T_j\,T_p=\mathrm{ad}_a\,T_j\,\mathrm{ad}_a$。
- $\sum_cf_{jpc}T_c=\mathrm{ad}[e_j,e_p]$ なので $Z_jv=\sum_p[e_p,a]\,\langle a,[[e_j,e_p],v]\rangle$。$w=[v,a]$ とおくと $\langle a,[[e_j,e_p],v]\rangle=\langle[e_j,e_p],w\rangle=-\langle e_p,[e_j,w]\rangle$。よって $Z_jv=-[[e_j,w],a]=-\mathrm{ad}_a\,T_j\,\mathrm{ad}_a\,v$。$\square$

### 4.3 恒等式 (\*\*)

全ての対称な $A$ と全ての $j$ について

$$\Omega(A)T_j+T_j\Omega(A)+4Z_j(A)+2W_j(A)=T(\Omega(A)e_j).$$

*証明。* 両辺は $A$ について線形で、対称行列は $\pm aa^{\mathsf T}$ の和に書けるので、$A=aa^{\mathsf T}$ で示せばよい。補題により左辺は $\mathrm{ad}_a^2T_j+T_j\mathrm{ad}_a^2-2\,\mathrm{ad}_aT_j\mathrm{ad}_a=[\mathrm{ad}_a,[\mathrm{ad}_a,\mathrm{ad}_{e_j}]]$、右辺は $\mathrm{ad}([a,[a,e_j]])$ である。$\mathrm{ad}$ は準同型（ヤコビ則）なので両者は等しい。$\square$

（[K] の `hexagon_exp4c` で、対称でない $B$ では (\*\*) が成り立たなかったことも、この証明と合う。）

### 4.4 定理

**定理。** 全ての対称な $A$ について

$$D\mathrm{Tri}_f(\delta_Af)=-\frac h2\,\delta_Af+\delta_{\Omega(A)}f.$$

したがって $A$ がカシミール値 $C_2(R)$ の成分 $R\subset\mathrm{Sym}^2\mathfrak g$ にあれば、補題 7.2（$\Omega(A)=(\tfrac{C_2(R)}2-h)A$）により

$$D\mathrm{Tri}_f(\delta_Af)=\Big(\frac{C_2(R)}2-\frac{3h}2\Big)\delta_Af=\lambda_0\Big(3-\frac{C_2(R)}h\Big)\delta_Af,\qquad\lambda_0=-\frac h2.$$

*証明。* $D\mathrm{Tri}_f(\delta)$ の $j$ スライスは $\sum_p(\delta M_pT_jT_p+T_p\,\delta M_j\,T_p+T_pT_j\,\delta M_p)$ である。$\delta M_j=AT_j+T_jA+T(Ae_j)$ を入れ、$\sum_pT_pT_jT_p=-\tfrac h2T_j$（命題 7.1）を使うと

$$D\mathrm{Tri}_f(\delta_Af)_j=-\frac h2\big(AT_j+T_jA+T(Ae_j)\big)+2\,\Omega(AT_j+T_jA)+2W_j.$$

（$A$ が外側に出る 3 項が $-\tfrac h2$ の項、$A$ が内側に入る 4 項が $2\Omega(AT_j+T_jA)$、$T(Ae_p)$ が入る 2 項が $2W_j$ になる。）次に $T_pAT_jT_p=T_pAT_pT_j+T_pA[T_j,T_p]$ と $T_pT_jAT_p=T_jT_pAT_p+[T_p,T_j]AT_p$ から

$$\Omega(AT_j)+\Omega(T_jA)=\Omega(A)T_j+T_j\Omega(A)+2Z_j.$$

よって $D\mathrm{Tri}_f(\delta_Af)_j=-\tfrac h2(\delta_Af)_j+2\{\Omega(A),T_j\}+4Z_j+2W_j$。ここに (\*\*) を使うと、後ろの 3 項は $\{\Omega(A),T_j\}+T(\Omega(A)e_j)$ になる。$\Omega(A)$ は対称なので、これは $\delta_{\Omega(A)}f$ の $j$ スライスである。$\square$

[K] の以前の草稿にあった「内側の挿入に重み $1/3$」という扱いは要らない。

### 4.5 $\delta_Af$ が 0 になる条件

[K] 第 13 節のもう一つの穴（定理 7.4 の成分についての $\delta_Af\neq0$）も、次で埋まる。

**命題。** 全ての対称な $A$ について

$$\lVert\delta_Af\rVert^2=3\big(h\,\mathrm{tr}(A^2)-2\,\mathrm{tr}(A\,\Omega(A))\big).$$

成分 $R$ の中では $\lVert\delta_Af\rVert^2=3h\,\mu_R\,\mathrm{tr}(A^2)$ である。

*証明。* $\delta_Af$ は 3 本の脚への $A$ の作用の和で、$f$ は完全反対称なので $\lVert\delta_Af\rVert^2=3\lVert L_1f\rVert^2+6\langle L_1f,L_2f\rangle$。$\lVert L_1f\rVert^2=\sum A_{ia}A_{ib}f_{ajk}f_{bjk}=h\,\mathrm{tr}(A^2)$、$\langle L_1f,L_2f\rangle=\sum A_{ia}A_{jb}f_{ajk}f_{ibk}=-\sum_k\mathrm{tr}(AT_kAT_k)=-\mathrm{tr}(A\,\Omega(A))$。成分 $R$ では $\Omega(A)=(\tfrac{C_2}2-h)A$ なので $3(h-C_2+2h)\mathrm{tr}(A^2)$。$\square$

**系。**

- $\delta_Af=0$ となるのは $\mu_R=0$、すなわち $C_2(R)=3h^\vee$ のときに限る。$\mathfrak{su}(2)$ の $\mathbf5$（$C_2=6=3h^\vee$）がこの場合である。
- $\mathrm{Sym}^2\mathfrak g$ のどの成分でも $C_2(R)\le3h^\vee$、すなわち $\mu_R\ge0$ である。
- 定理 7.4 の成分（$C_2(R)<2h^\vee$）では $\mu_R>1$ で、$\delta_Af\neq0$ である。

### 4.6 確かめた範囲

- 整数の厳密計算：$\mathfrak{so}(3),\mathfrak{so}(5),\mathfrak{so}(6),\mathfrak{so}(7)$ で、補題の 3 式、(\*\*)、定理の式、ノルムの式。決定論的な整数の $a$ と $A$（成分に射影していない一般の対称行列）で、全て一致。
- 倍精度：$\mathfrak{su}(2,3,4)$、$\mathfrak{so}(5,7,8)$、$\mathfrak{sp}(2,3)$ で、(\*\*) と定理の式の相対誤差が $1.5\times10^{-14}$ 以下。$\mathrm{Sym}^2\mathfrak g$ の全成分で、$\Omega$ の固有値から出した $\mu$ が $3-C_2/h$ の表と合い、$\lVert\delta_Af\rVert^2=3h\mu$ も合う。$\mathfrak{su}(4)$、$\mathfrak{sp}(2)$、$\mathfrak{sp}(3)$ は [K] の表になかった代数である。
- 例外型では計算していない。証明は代数の型によらないが、計算での確認は古典型だけである。

### 4.7 [LV] との関係

(\*\*) の中身はヤコビ則である。$f$ がリー代数でないとき、(\*\*) の左辺と右辺の差は $[\mathrm{ad}_a,[\mathrm{ad}_a,\mathrm{ad}_j]]-\mathrm{ad}([a,[a,e_j]])$ で、これはヤコビエーターで書ける量である。[LV] がゲージ共変性とビアンキ恒等式の破れを「ちょうどヤコビエーターの分」と述べているのと同じ形で、$\varphi$ や 54 次元結晶の計量変形の乗数にもヤコビエーターの補正が入る、という見通しになる。この補正は計算していない。

## 5. $J_3(\mathbb O)$ との関係

[K] 第 13 節の最後は、サンドイッチの形 $\mathrm{Tri}(T)_{\cdot j\cdot}=\sum_pU_{M_p}(M_j)$（$U_a(b)=aba$）が $J_3(\mathbb O)$ との関係を示唆する、と書いて調べていなかった。

### 5.1 関係の形

- $U_a(b)=aba$ は結合的な行列環の中の式で、特殊ジョルダン代数（$M_N(\mathbb R)$ にジョルダン積を入れたもの）の二次表現である。$J_3(\mathbb O)$ は例外型で、行列環のジョルダン積の部分代数としては実現できない。したがって、Tri のスライス $M_j$ を $J_3(\mathbb O)$ の元と読む直接の対応は作れない。
- 作れるのは次の対応である。ジョルダン代数 $J$ の、トレース形式の正規直交基底 $e_a$ での構造テンソル $c_{abc}=\langle e_a\circ e_b,e_c\rangle$ は 3 次元正方配列で、そのスライスは掛け算作用素 $L_j$ である。したがって

$$\mathrm{Tri}(c)_{\cdot j\cdot}=\sum_pL_pL_jL_p.$$

Tri は、$J$ の中の二次表現 $U_{e_p}=2L_p^2-L_{e_p\circ e_p}$ ではなく、掛け算作用素が作る結合的な環の中のサンドイッチとして働く。この形なら $J_3(\mathbb O)$ にもそのまま当てられる。

### 5.2 計算（$J_3(\mathbb K)$、$\mathbb K=\mathbb R,\mathbb C,\mathbb H,\mathbb O$、$d=\dim\mathbb K=1,2,4,8$）

次元は $3d+3=6,9,15,27$。$u$ を単位元の単位ベクトル、$c_0$ を $c$ の 3 本の脚をトレース 0 の部分に射影したものとする。$c=\tfrac1{\sqrt3}\big(u\otimes u\otimes u+(u\text{ を 1 本の脚に置いた 3 種})\big)+c_0$ である。

| | $J_3(\mathbb R)$ | $J_3(\mathbb C)$ | $J_3(\mathbb H)$ | $J_3(\mathbb O)$ | $d$ での形 |
|---|---|---|---|---|---|
| $\sum_pU_{e_p}$：単位元の方向 | $2$ | $3$ | $5$ | $9$ | $d+1$ |
| $\sum_pU_{e_p}$：トレース 0 の部分 | $\tfrac12$ | $0$ | $-1$ | $-3$ | $1-\tfrac d2$ |
| $\sum_pL_p^2$：トレース 0 の部分 | $\tfrac54$ | $\tfrac32$ | $2$ | $3$ | $1+\tfrac d4$ |
| $\mathrm{Tri}(c_0)=\nu\,c_0$ の $\nu$ | $-\tfrac18$ | $-\tfrac14$ | $-\tfrac12$ | $-1$ | $-\tfrac d8$ |
| $c_0$ のグラム（トレース 0 の部分で恒等の何倍か） | $\tfrac7{12}$ | $\tfrac56$ | $\tfrac43$ | $\tfrac73$ | $\tfrac{3d+4}{12}$ |
| $\lVert c_0\rVert^2$ | $\tfrac{35}{12}$ | $\tfrac{20}3$ | $\tfrac{56}3$ | $\tfrac{182}3$ | $\tfrac{(3d+2)(3d+4)}{12}$ |
| $U=c_0/\lVert c_0\rVert$ の $\lambda$ | $-\tfrac3{70}$ | $-\tfrac3{80}$ | $-\tfrac3{112}$ | $-\tfrac3{182}$ | $-\tfrac{3d}{2(3d+2)(3d+4)}$ |
| $\mathrm{Tri}(c)$ の $c_0$ の係数 | $\tfrac78$ | $\tfrac34$ | $\tfrac12$ | $0$ | $1-\tfrac d8$ |

（倍精度の計算で、分数は値から読んだもの。残差は $10^{-15}$ 程度。右端の列は 4 点に合う式で、$d$ についての証明はしていない。）

読み取れること：

- **$c_0$ は結晶である。** 4 つとも $\mathrm{Tri}(c_0)\propto c_0$ が残差 $10^{-15}$ で成り立ち、グラムは平坦である。$J_3(\mathbb O)$ では、トレース 0 の $\mathbf{26}$ の 3 階テンソルの $F_4$ 不変量は定数倍を除いて 1 つなので、比例はシューアの補題から従う。G₂ の $\varphi$（$\mathbf7$ の 3 階の不変量が 1 つ）と同じ仕組みである。
- **符号は負である。** $\lambda<0$ で、$\varphi$ 型（$\lambda>0$）ではなくリー型の側にある。$J_3(\mathbb C)$ の $c_0$ は $\mathfrak{su}(3)$ の $d$ 記号にあたる。
- **$c$ 全体は結晶ではない。** $\mathrm{Tri}(c)$ は不変テンソルの 5 本の基底の中に閉じる（基底の外の成分は $10^{-16}$）が、$c$ に比例しない。
- **八元数でだけ起きること。** $\mathrm{Tri}(c)$ の $c_0$ の係数は $1-\tfrac d8$ で、$d=8$ のときちょうど 0 になる。$J_3(\mathbb O)$ では、Tri を 1 回当てると構造テンソルの 3 次形式の部分が消え、単位元を含む部分だけが残る。
- **$\sum_pU_{e_p}$** は、単位元の方向とトレース 0 の部分のそれぞれでスカラーである。トレース 0 の部分の値 $1-\tfrac d2$ は $d=2$ で符号を変える。

### 5.3 調べていないこと

- $c_0$ の接空間の安定性（乗数）、$F_4$ 不変な 5 次元の族の中での Tri の力学、その中の他の結晶。
- 行列式の 3 次形式（$E_6$ の不変量）との関係。Tri の共変性の群は $GL(N)\times O(N)$ で、$E_{6(-26)}$ の作用はこの形でないので、残る対称性は $F_4$ だけと見ているが、確かめていない。
- 11 月の Part VII（$J_3(\mathbb O)$ の 24 次元の結晶）と、ここでの $c_0$ との関係。Part VII は読み直していない。
- 右端の列の式の、$d$ についての証明。

## 6. プログラムと出力

すべてこのフォルダにある。乱数は使っていない。

| プログラム | 内容 | 出力（`results/`） |
|---|---|---|
| `hexagon_followup_lecca_velasco_tri_jacobiator_check_20261213.py` | 2 節、3 節。引数に [LV] の PDF を渡すと sha256 を記録する | 同名の `.txt` と `.json` |
| `hexagon_followup_lie_multiplier_proof_and_jordan_check_20261213.py` | 4 節、5 節 | 同名の `.txt` と `.json` |

既存のプログラムから、$\varphi$ の作り方（`cmp_ops_g2_phi_spectrum_v0.py`）、54 次元結晶（`hexagon_exp6_54d_kappa_v0.py`）、リー代数の作り方（`hexagon_exp4c_casimir_identity_check_v0.py`）、ケーリー＝ディクソンの表（`cmp_ops_common_v0.py`）を読み込んでいる。

## 7. 次の論文で使うときの注意

- [LV] を引くときは、p.22 の符号を上の 2.2 のとおり確かめた上で、$+(*\varphi)$ の形で使う。
- 4 節の証明は、[K] の「未解決」2 点（付録 B の 1 と第 13 節）を閉じる内容である。出す前に、例外型での計算の確認と、他の方の目での確認が要る。
- 5 節の $d$ での式は 4 点からの読み取りで、定理ではない。
- [LV] のほかの並行点（ケーリー＝ディクソン族の境界が [LV] では $l\ge3$、[K] の定理 3.1 では八元数と十六元数の間で、一段ずれること。シューア型の議論）は、付録 A の 5.6 にある。こちらは確かめ直していない。

## 付録 A. 調査メモ（2026-12-13、原文のまま）

以下は、木原が Claude との会話で作成した調査メモである。5.4 の符号は本文 2.2 のとおり 2 か所で逆になっている。

---

### Hexagon 調査メモ：八元数・背景空間なしの理論物理・三角ループ演算 Tri

- 日付：2026-12-13
- 対象サイト：Hexagon（https://hexagonmath.org）
- 調べ方：サイト内検索（語句一致）と、2論文の PDF 全文の範囲分割読み。取得ツールの抽出を通した読みなので、式の細部は原 PDF での確認が必要。

#### 1. Hexagon とは

- 数学と理論計算機科学を対象にしたプレプリント型リポジトリ。2026年9月下旬ごろ公開ベータ開始。運営は Hexagon Mathematics Foundation（デラウェア州の非営利法人）。
- AI 支援・AI 生成の数学的成果を受け入れる方針で、arXiv の補完という位置づけ。
- 分野区分：数学（math.*）、理論計算機科学（cs.*）、関連分野として math-ph、quant-ph、stat.TH。

（当初「hydrogen」として探したが該当サイトはなく、正しくは Hexagon だった。）

#### 2. 八元数に触れている論文（検索語 octonion、10件）

| ID | 題名 | 投稿者 | 区分 | 日付 |
|---|---|---|---|---|
| 2612.01008v1 | On Albert's theorem and the cone without amplitudes | Robert R. MacGregor | quant-ph | 2026-12-10 |
| 2612.00711v2 | The Space of Grain Boundaries as a Stiefel Manifold | Ian Chesser | math.MP | 2026-12-07 |
| 2612.00191v1 | Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions | Noriaki Kihara | math.DS | 2026-12-02 |
| 2612.00141v1 | Distinction Observable Theory (Part II) | Igor Zhuk | math.CO | 2026-12-01 |
| 2611.01171v3 | On the planes of Cartan's cubics and the missing seven | Robert R. MacGregor | math.RA | 2026-11-27 |
| 2611.00655v1 | Flip-connectivity of octonion bracketing classes | Jesus Vilela Jato | math.RA | 2026-11-19 |
| 2611.00620v3 | On sequential ideal measurements in the exceptional Jordan algebra | Robert R. MacGregor | math-ph | 2026-11-19 |
| 2611.00413v2 | Algebra-Valued Yang-Mills-Type Theories: Polynomial Obstructions and Holonomy Reductions | Yuri Ximenes Lecca, Willian Goulart Gomes Velasco | math-ph | 2026-11-13 |
| 2611.00340v2 | On the local geometry of the tight 39-point code in the octonionic projective plane | Robert R. MacGregor | math.MG | 2026-11-12 |
| 2610.00379v1 | Octonionic Heisenberg-Robertson-Schrodinger and Maccone-Pati Uncertainty Principles | K. Mahesh Krishna | math.MP | 2026-10-20 |

物理に近いもの：

- 2611.00413v2：非結合的・非リー的な代数に値を取る接続のゲージ理論と、その障害。
- MacGregor の一連：例外ジョルダン代数（アルバート代数）と量子論を理想測定の列で区別できるか、など。
- 2610.00379v1：八元数ヒルベルト空間上の不確定性不等式。

#### 3. 背景空間を仮定しない論文（検索語 spacetime、9件中の該当）

- 2612.00616v1　Omnidimensional Hypercomplex Spectral System (OHSS-17)（Maged Soltan、math.RA）：物理的な空間・時間を前提にしない順序関係から、相対論と量子力学へ組み上げる。未査読の草稿。
- 2610.00411v1　Beyond the Event Horizon: An Operator-First Theory of Persistent Geometry…（Jeromie Beasley、math-ph）：時空計量を使わず、四体の形状空間に固有の運動計量の上で構造を作る。ブラックホールとの対応は構造上の比較。
- 2612.00191v1（木原）：時空背景なしでテンソル写像からゲージ対称性の構造を導く。得られる世界が我々の時空かどうかは未解決としている。

#### 4. 三角ループ演算 Tri に触れている論文

- 検索語「triangle-loop」：1件（木原 2612.00191v1 のみ）。
- 検索語「triangle loop」「cubic tensor map」：0件。
- 語句一致の検索なので、別名で同じ演算を扱う論文は拾えない。「Tri」単体は短すぎるため未検索。

#### 5. Lecca・Velasco 論文（2611.00413v2）と Tri の対応

##### 5.1 結論

Tri そのものは出てこない。ただし G₂ の箇所に、Tri(φ) を手計算できる恒等式が載っており、そこが接点になる。

##### 5.2 同論文の骨子

- 設定：次数付き代数 A（結合的・可換・単位的のいずれも仮定しない）。積を交換子とジョルダン積に分ける。
- 曲率：F = dD + ½ D∧D（交換子で書くと dD + ¼ D∧[·,·]D）。作用は ∫⟨F, F⟩。
- ビアンキ恒等式とゲージ共変性は、ちょうどヤコビエーター Jac(D,D,D) の分だけ破れる。リー核に値を取る主ゲージ変換は常に無矛盾。
- 多項式的障害：チャーン＝ヴェイユ型と自己双対型の汎関数の消滅、カルタン＝ヤンミルズ型（n ≥ 8 で全体が消滅）、チャーン＝サイモンズ型（結合子商で三重積が消える。リー／非リーの二分）。
- G₂（n = k = 7）：3次のはんだ付け形式が ∗φ の縮約で決まり、g₂ 成分はシューアの補題で消える。
- 例：ケーリー＝ディクソン族 u(k; CD^l(R)) は l = 1, 2 でリー代数、l ≥ 3 で非リー。八元数（マルツェフ）ではヤコビエーターが結合子に比例し、Im(O) のリー核は自明。
- ヒッグス／プロカ：八元数の例で安定化部分は2次元で無質量、残り6モードが質量 v を得る。

##### 5.3 Tri が出てこない理由

- 同論文の三重線形の対象はヤコビエーター Σ_cyc [[x,y],z] だけ。構造定数で書けば f の2次で、ループを含まない。
- Tri は f の3次で、添字が三角形に閉じた縮約：Tri(T)_{ijk} = Σ_{p,q,r} T_{ipq} T_{qjr} T_{rpk}。
- 同論文は代数を固定し、多様体上の束とホッジ双対の上で理論を組む。代数を反復写像で選ぶ発想も、背景なしの立場もない。

##### 5.4 接点：G₂ の恒等式から Tri(φ) を手計算（Claude の手計算）

同論文の G₂ の節にある縮約恒等式：

    φ_{abe} φ_{cde} = δ_{ac}δ_{bd} − δ_{ad}δ_{bc} − (∗φ)_{abcd}

これを Tri(φ)_{ijk} = φ_{ipq} φ_{qjr} φ_{rpk} に代入する。

1. φ_{qjr} φ_{rpk} = δ_{qp}δ_{jk} − δ_{qk}δ_{jp} − (∗φ)_{qjpk}
2. 第1項：φ_{ipq}δ_{qp} = 0
3. 第2項：−φ_{ipq}δ_{qk}δ_{jp} = −φ_{ijk}（su(2) の ε で Tri(ε) = −ε となるのと同じ「リー型」の寄与）
4. 第3項：−φ_{ipq}(∗φ)_{jkpq} = +4φ_{ijk}（恒等式 φ_{ipq}(∗φ)_{abpq} = −4φ_{iab} を使用）
5. 合計：Tri(φ) = 3φ
6. 正規化：‖φ‖² = 42 なので U = φ/√42 に対し Tri(U) = (3/42)U = (1/14)U

木原論文の値（G₂ 3形式で λ = 1/14）と一致する。

読み：∗φ は虚八元数の結合子に対応する4形式であり、同論文の八元数の例ではヤコビエーターが結合子に比例する。したがって +4φ はヤコビ則の破れに由来する寄与で、リー代数なら負になる固有値を、非結合性が −1 から +3 へ押し上げている。

##### 5.5 そこから出せる提案

- 上の分解を一般化して「Tri(f) = リー項 + ヤコビエーターの縮約項」という恒等式を立てる。
- 結晶条件 Tri(U) = λU を「ヤコビエーター項が f に比例すること」と言い換えられる見込みがある。
- 検証：フィボナッチ族 (N,k) = (5,3) の54次元結晶などで、この項を数値計算する。
- 木原論文が未解決に挙げている J₃(O) との関係、リー乗数公式 µ_R = 3 − C₂(R)/h∨ の一般証明への足がかりになりうる。

##### 5.6 ほかの並行点

- ケーリー＝ディクソン族の境界：同論文は l ≥ 3（八元数以降）で非リー。木原論文の定理3.1では、八元数の表は周期2軌道を保ち、十六元数の表はその性質を失う。境界は一段ずれるが、同じ系列を扱っている。
- シューア型の議論：同論文の G₂ の3次形式（命題4.7）と、木原論文の命題11.1（su(5)×G 不変部分空間で、G が R³ 上既約のとき乗数 33/16 の方向が消える）。

##### 6. 未実施・保留

- 5.5 の分解の (5,3) での数値検算と、系列フォルダへの保存（提案済み、未着手）。→ 本文 3 節で実施。
- OHSS-17（2612.00616v1）など他論文の全文読みは未実施。

##### 参照 URL

- Hexagon トップ：https://hexagonmath.org
- 木原論文：https://hexagonmath.org/2612.00191v1 （PDF：https://hexagonmath.org/pdf/2612.00191v1）
- Lecca・Velasco 論文：https://hexagonmath.org/2611.00413v2 （PDF：https://hexagonmath.org/pdf/2611.00413v2）
- Hexagon の紹介記事：https://djalil.chafai.net/blog/2026/10/20/hexagonmath-org/
