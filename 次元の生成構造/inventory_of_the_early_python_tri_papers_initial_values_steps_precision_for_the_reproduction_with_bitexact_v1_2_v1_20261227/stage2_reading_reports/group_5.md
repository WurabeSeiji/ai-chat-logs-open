# 第 2 段の読み取り報告 group_5（速報 G・H・I・J・K）

作成日 2026-12-27。読み取りのみで作った。研究プログラムは 1 本も実行していない。既存ファイルは変更していない。

## 0. この報告の読み方

- 構成は論文の主張ごとである。各主張に、論文本文がその主張の出どころとして名指ししているプログラム（名指しの md 行つき）と、再現に要る実験条件を付けた。
- 開いたプログラムは、本文が主張の出どころとして名指ししているものだけである。それ以外は各論文の末尾に名前だけを 1 行で並べた。
- 「走行」は初期配列から Tri を 1 歩ずつ繰り返し適用する計算を指す。「静的」は固有値・恒等式・係数表・1 回だけの Tri 適用などを指す。
- 「縮約写像の走行」は、配列全体の Tri ではなく、少数の変数に落とした多項式写像を繰り返す計算である。配列の初期値は持たない。走行とは分けて書いた。
- 行番号の書式は `ファイル名:行`。ファイルはすべて次のフォルダにある（以下 D1 と書く）。
  `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`
- 論文 md の略号：
  - G.md = `行列サンドイッチ表示とVogel普遍分解による速報A-F統一・SU2唯一性・c512_21厳密導出・対称サンドイッチ型の発見_速報G_20261201.md`
  - H.md = `三角ループ積の2粒子サンドイッチ展開による3世代質量階層・PhaseI-II自動相分離・多殻自動可換化と単純統一群不可欠性_速報H_20261202.md`
  - I.md = `三角形ループ積の54D物質存在上限壁・K3完全閉包3系入れ子交差・同時破れレプトン凍結・異種2体SM選択則と512D多殻スペクトル定理_速報I_20261202.md`
  - J.md = `三角形ループ積の一般Casimir表現選択定理・114Dと122D厳密有理閉包・単一セクター自発停止不存在証明およびSM破れ4セクターCKM同時凍結_速報J_20261203.md`
  - K.md = `三次元正方配列の三角形ループ積における関係3軸フレーム・2モード脱同期・直交チャネル共存と3層創発_速報K_20261203.md`
- 数の型は、開いた全プログラムで numpy の float64（一部 complex128）である。多倍長・有理数で走行しているプログラムは無い。
- 出力ファイルの有無は D1/results の一覧で確かめた。

## 0.1 全体の結論（先に）

配列全体の Tri を N = 8・64・512 のどれかで 1 歩ずつ走らせている主張は、5 本のうち次の 3 群だけである。

| 群 | 論文 | N | 内容 | プログラム |
|---|---|---|---|---|
| ア | G | 8 | O8 の 1 マス欠陥 512 通り × 150 歩（Tri は対照、主役は対称サンドイッチ S） | `cmp_ops_sym_sandwich_analysis_v0.py` |
| イ | H | 64 | O8⊗O8 に (0,1,0)+1e-4、200 歩（結果は 2 体頂点の照合に使う。走行そのものの数値主張は無い） | `tri_loop_2body_vertex_shells_v0.py`（表でのみ名指し） |
| ウ | K | 64 | Case 2（200 歩 → SVD 再構成 → 10,000 歩）とその保存状態からの追跡 20〜1,000 歩 | `tri_loop_n64_tau10000_sweep_save_v0.py` ほか 8 本 |

残りの走行は、54 次元・114 次元の配列全体の走行（N が 8・64・512 でない）か、縮約写像の走行である。K には N = 128 と、N = 512 を 128³ に切り取った走行もある。

---

# 1. 速報 G

## A. ヘッダ

- 論文 md：D1/G.md（287 行）。
- 一行の内容：Tri を行列サンドイッチ M_j' = Σ_p M_p M_j M_p と書き直し、Vogel 分解・SU(2) 唯一性・c = 512/21・216 変種の分類・対称サンドイッチ S(T) を報告する。

## B. 計算に基づく主張の一覧

| 番号 | 主張（md 行） | 名指しのプログラム（md 行） | 種別 |
|---|---|---|---|
| G1 | 式 (2) の恒等式。5×5×5 テンソルで最大差 2.1e-14（G.md:49） | `cmp_ops_sandwich_clifford_vogel_check_v0.py`（G.md:49） | 静的 |
| G2 | 全単純リー代数での SU(2) 唯一性（G.md:96） | `cmp_ops_sym2_vogel_all_simple_v0.py`（G.md:96） | 静的 |
| G3 | V5 の 14 単項式と c = 512/21（G.md:137） | `cmp_ops_c512_21_exact_v0.py`（G.md:137） | 静的 |
| G4 | 216 変種 648 表示で最大差 3.03e-14（G.md:163） | `cmp_ops_216_sandwich_classification_v0.py`（G.md:163） | 静的 |
| G5 | 条件 (C) と 10 変種の一致 10 = 10（G.md:167） | `cmp_ops_216_sandwich_theorem_v0.py`（G.md:167） | 静的 |
| G6 | S の対称性、Spin(8)・Spin(7) 分解、Λ³ で S = −Tri（差 2.2e-16）（G.md:201-208） | `cmp_ops_sym_sandwich_analysis_v0.py`（G.md:199） | 静的 |
| G7 | O8 の 1 マス欠陥 512 通り・150 歩：Tri は 448 通りが離脱し 64 通りが距離 1e-3 以内、S は 512/512 が射影距離 9.0e-5 以内（G.md:209） | 同上（G.md:199） | **走行（N = 8）** |
| G8 | 350 成分が ε = 1e-2・1e5 歩で 8.29e-3 → 9.28e-4、局所べき指数 −0.433（G.md:209） | 同上（G.md:199） | 走行（N = 8、ただし S の反復で Tri ではない） |
| G9 | 図 1・図 2（G.md:92, 211）。図 2 の数値はログからの転記（G.md:211, 258） | `plot_sandwich_vogel_figures_v0.py`、`plot_rapidG_figures_v0.py`（G.md:257-258） | 作図 |

## C. 静的な主張の条件（G1〜G6）

- G1：Tri は `cmp_ops_sandwich_clifford_vogel_check_v0.py:23` の `np.einsum('ipq,qjr,rpk->ijk',T,T,T,optimize=True)`。テンソルは同 :42 の `rng=np.random.default_rng(0); T=rng.standard_normal((5,5,5))`（固定シード 0 の乱数、5×5×5）。論文は「一般テンソルの恒等式確認のみ固定シード」と書く（G.md:236）。歩を進める繰り返しは無い。出力 `results/cmp_ops_sandwich_clifford_vogel_check_v0.txt` はある。
- G2：有理数と整数のみ（G.md:96）。G3：SymPy の有理数と √7・√42 のみ、浮動小数・反復なし（G.md:137）。
- G4：Tri 相当の適用は 2 回（`cmp_ops_216_sandwich_classification_v0.py:210-211`）、F² のヤコビ行列は同 :516-527。歩を進める繰り返しは無い。
- G2〜G6 の各ログ `results/<プログラム名>.txt` はある。

## D. 走行の主張の条件（G7・G8）

プログラム：`cmp_ops_sym_sandwich_analysis_v0.py`。

- 初期値：`O8 = cd_table(8)`（:230）、`U0 = O8/‖O8‖`（:231）。cd_table は `cmp_ops_common_v0.py:82-87`（float64）。N = 8、非ゼロ 64 個。
- 乱れ（G7）：512 マスのそれぞれについて `U[pos] += 1e-4`（:360）、続けて `U /= np.linalg.norm(U)`（:361）。乱数なし。
- 歩数（G7）：`for _ in range(150)`（:363）。演算子 S と Tri の両方で行う（:356-365）。
- 正規化：毎歩 `Pn = op(U)`（:364）、`U = Pn / np.linalg.norm(Pn)`（:365）。フロベニウスノルムで割る。
- Tri の実装：`cmp_ops_common_v0.py:46` の `TRI_SPEC = "ipq,qjr,rpk->ijk"` を einsum に渡す（同 :51-54）。S は `S_SPEC = "izx,yjx,yzk->ijk"`（`cmp_ops_sym_sandwich_analysis_v0.py:37`）。
- 長時間反復（G8）：eps は (1e-4, 1e-2)（:379）、マス (1,2,4)（:381）、`for n in range(0, 100001)`（:385）、記録歩 {0,10,100,1000,10000,100000}（:383）、`Pn = op_S(U)`（:389）。**S の反復であり Tri の走行ではない。**
- 数の型：float64。
- 出力：`results/cmp_ops_sym_sandwich_analysis_v0.txt`（ある）。ログ 76 行目に S の 512/512・最大距離 9.01e-05、81 行目に Tri の 64/512・最大距離 9.99e-01、93-99 行目に 8.291147e-03 → 9.282196e-04・指数 −0.4331 がある。状態ファイルは保存していない。

## E. 厳密な再現を妨げる点（G）

- G7 の Tri 側は「距離 1e-3 以内の個数」という閾値つきの数え上げで、歩ごとに float64 のノルムで割っている。丸めの無い走行系と個数が一致するかは、このファイルからは分からない。
- G8 は S の反復なので、Tri の走行系では再現の対象にならない。
- G1 は乱数（固定シード 0）で、N = 5。大きさ 8・64・512 の外。
- 論文は丸め誤差の大きさの値が環境で変わることに触れている（G.md:260）。

## F. 本文で主張の出どころになっていないプログラム（開いていない扱い）

`build_tex_rapidG_20261201.py`、`zenodo_publish_rapidG_20261201.py`、依存モジュールとして名前だけ挙がる `bm_product_algebra_tables_v0.py`・`cmp_ops_prepub_checks_v0.py`・`cmp_ops_steps123_v0.py`・`cmp_ops_step4_e8_mel_v0.py`・`tri_loop_part11_e8_crystal_and_lock_v0.py`（G.md:260）。`cmp_ops_common_v0.py` は Tri の定義の行だけ引いた。

---

# 2. 速報 H

## A. ヘッダ

- 論文 md：D1/H.md（248 行）。
- 一行の内容：54 次元結晶 U* 上の 2 体サンドイッチ展開、厳密 2 行写像、鞍点通過による 3 世代階層、κ の相分離、多殻 O8 の偶奇、標準模型部分空間を報告する。

## B. 計算に基づく主張の一覧

| 番号 | 主張（md 行） | 名指しのプログラム（md 行） | 種別 |
|---|---|---|---|
| H1 | 54D の 2 体頂点 55 ペアの閉包、漏れ 9.37e-15（H.md:47） | `tri_loop_2body_vertex_54d_v0.py`（H.md:47） | 静的 |
| H2 | 厳密 2 行写像 (1)（H.md:59） | `tri_loop_54d_yukawa_matrix_map_v0.py`（H.md:59） | 静的 |
| H3 | κ = 0.25・30 段で 2 行写像と 54 次元直接 Tri 反復が最大誤差 < 2e-13（8.19e-14、再実行 1.3e-13）（H.md:88） | `tri_loop_54d_saddle_hierarchy_v0.py`（H.md:88） | 走行（配列全体、54³） |
| H4 | κ = 0.25、ε = 1e-3、φ = 0.330π：n = 61 で y2/y1 = 9.236e-3、y3/y1 = 4.299e-5、n = 80・120 で R32 = 0.004604（H.md:96） | 同上（H.md:88） | 縮約写像の走行 |
| H5 | κ_c = 16/29、0.601776、0.690184（H.md:103-104） | `tri_loop_54d_kappa1_kappa2_phases_v0.py`、独立監査 `fixed`（H.md:103） | 静的（閾値）＋縮約写像の走行 |
| H6 | Phase I で r(n) → −0.200000、Phase II κ = 0.6408 で r(599) = −2.157、r(600) = +1.379（H.md:106-107） | 同上（H.md:103） | 縮約写像の走行 |
| H7 | κ1 = 0.4832 で n = 50 に 1.410e-8、n = 100 に 6.536e-23（H.md:109） | 独立監査 `fixed`＝`tri_loop_rapidH_independent_audit_v0.py`（H.md:109, 194） | 縮約写像の走行 |
| H8 | n = 25 でレプトン 0.1559／1.570e-3、クォーク 1.099e-3／2.570e-6（H.md:111） | 本文に名指し無し（節の冒頭 H.md:103 のプログラムの節内）。出どころのプログラムは不明 | 縮約写像の走行 |
| H9 | 42D の 6 変数閉包、漏れ 4.37e-16（H.md:122） | `tri_loop_42d_sm_matrix_map_v0.py`（H.md:122） | 静的（閉包）＋縮約写像の走行 |
| H10 | 最小 SM＋3Q_L の 5 変数閉包、漏れ 3.44e-16、共存点（H.md:128） | `tri_loop_sm_QL_coexistence_v0.py`（H.md:128） | 静的（閉包）＋縮約写像の走行 |
| H11 | 54D の 10 変数閉包（漏れ 1.38e-16）、不安定 2 本、X/Y を 1−1e-3 に抑えたときの sin²θW の初期の動き（H.md:131、表 H.md:210） | `tri_loop_54d_su5_to_sm_breaking_v0.py`（H.md:131） | 静的＋走行（配列全体、54³） |
| H12 | O8 の 2 体頂点 10 個が残差 0、符号 (−,+,+,+)・比 1:3（H.md:142） | `tri_loop_2body_vertex_o8_v0.py`（H.md:142） | 静的 |
| H13 | 連成 K 殻真空のグラム因数分解、誤差 < 1e-12；64 次元直接照合 < 1e-14（H.md:144、表 H.md:201） | `tri_loop_coupled_multishell_54d_v0.py`（H.md:144）、検証 B＝`tri_loop_2body_vertex_shells_v0.py`（H.md:201） | 静的（B は内部で **N = 64 の走行 200 歩**を使う） |
| H14 | 4 ブロック基底で 64 個のサンドイッチが漏れ 4.08e-16 で閉じる。K = 2・64³ 直接照合 2.17e-18（H.md:163） | `tri_loop_o8_higherK_dynamics_v0.py`、独立監査 `blocks`（H.md:163） | 静的 |
| H15 | F² で K ≥ 2 は鞍点、μ = 121/81（H.md:165） | 検証 L＝`tri_loop_o8_multishell_dynamics_v0.py`（H.md:165, 211） | 静的＋縮約写像の走行 |
| H16 | 偶数殻：|c_R| は n = 150 で 0.9939–0.9971、|c_R|² は n = 3000 で 0.9996–0.9998（H.md:168） | 検証 M・N、独立監査 `multishell`（H.md:167） | 縮約写像の走行 |
| H17 | 奇数殻：比 1.44115、1.41713、1.41454、1.41425。K = 3・κ = 0.4832 は n = 3000 で 0.0626。最小成分 4.9e-324（H.md:169） | 同上（H.md:167） | 縮約写像の走行 |
| H18 | スケーリング底・K_c(ε)・指数 p = 0.704710（表 H.md:208） | `tri_loop_multishell_critical_Kc_v0.py`（表でのみ名指し H.md:208） | 静的 |

## C. 配列全体の走行の条件

### H3：`tri_loop_54d_saddle_hierarchy_v0.py` の [1]

- 初期値：54 次元結晶 U* に非対角複素摂動 H_pert を足す（:87-91）。y* = √5/12、a* = −y*/5（:79-80）。eps_chk = 1e-2（:85）。U* は `hexagon_exp6_54d_kappa_v0.py:50-73` の `build_54`。
- N = 54（8・64・512 の外）。非ゼロ個数は不明。
- 歩数：30 歩（:99-103）。
- 更新と正規化：`tr54 = m.tri(T_54)`（:101）、`T_54 = (1.0 - kappa_chk) * T_54 + kappa_chk * (tr54 / np.linalg.norm(tr54))`（:102）、続けて正規化（:103）。κ = 0.25（:84）。符号因子は無い。
- Tri の実装：`hexagon_exp6_54d_kappa_v0.py:76-85` のサンドイッチ、einsum `"pil,jplk->jik"`（:80）。
- 出力：`results/tri_loop_54d_saddle_hierarchy_v0.txt`（ある）。状態の保存は無い。

### H11：`tri_loop_54d_su5_to_sm_breaking_v0.py`

- 初期値：v_star_raw（:133）。X/Y に当たる添字 (2,3,4,9) の成分を ×(1−1e-3)（:190-191）。N = 54。
- 歩数：`for n in range(1, 81)`（:197）。κ は (0.25, 0.4832)（:187）。報告歩は :203。
- 更新と正規化：`tr = m.tri(T)`（:198）、符号 sgn（:200）、`T = (1.0 - kap) * T + kap * (sgn * tr / n_tr)`（:201）、正規化（:202）。
- 出力：`results/tri_loop_54d_su5_to_sm_breaking_v0.txt`（ある）。

### H13 の検証 B：`tri_loop_2body_vertex_shells_v0.py`（N = 64）

- 初期値：`O8 = np.array(make_mult_table(8), dtype=np.float64)`（:96）、`T0 = tensor_prod_3d(O8, O8)`（:102）。N = 64。
- 乱れ：`U[0, 1, 0] += 1e-4`（:104）、`U /= np.linalg.norm(U)`（:105）。最初だけ。乱数なし。
- 歩数：`for _ in range(200): U, nrm_u = step_tri64(U)`（:106-107）。
- 正規化：`step_tri64`（:88-91）で `P = tri_prod_fast(U)`、`return P / nrm, nrm`。毎歩フロベニウスノルムで割る。κ の混合は無い。
- Tri の実装：`tri_loop_large_crystal_v0.py:24-35` の `tri_prod_fast`（行列積 2 回。:31 と :33-34）。
- 走行の後：SVD で M8 を取り出す（:110-117）。走行は 2 体頂点の照合の材料を作るためで、走行そのものの数値は論文本文に無い。
- 出力：`results/tri_loop_2body_vertex_shells_v0.txt`（ある）。状態の保存は無い。

## D. 縮約写像の走行の条件（配列の初期値を持たない）

| 主張 | プログラム | 写像と繰り返しの行 | 初期値・κ・歩数 |
|---|---|---|---|
| H4 | `tri_loop_54d_saddle_hierarchy_v0.py` | `tri_aY` :33-38、`step_G_kappa_aY` :41-48 | :127（90 歩、eps 1e-3、diag(1+eps,1,1−eps)）、:158（150 歩、κ ∈ (0.10,0.25,0.40,0.55,0.65) × φ）、:200（199 歩） |
| H5・H6 | `tri_loop_54d_kappa1_kappa2_phases_v0.py` | 2 行写像のみ | :77（300 歩、a*(1+1e-4)、κ の一覧 :70）、:108（35 歩、κ 0.4832／0.6408） |
| H7 | `tri_loop_rapidH_independent_audit_v0.py` | `step_G` :329-335、`series_diag` :391-399 | :419（120 歩）、:427（200 歩）、:433（600 歩、−0.2+1e-6 から）、:445（201 歩、98 軌道） |
| H9 | `tri_loop_42d_sm_matrix_map_v0.py` | 6 変数多項式 | :347（400 歩）、v_su5 = [-0.6,-0.6,1,1,1,1]（:343）、κ の一覧 :344、符号 :353 |
| H10 | `tri_loop_sm_QL_coexistence_v0.py` | 5 変数 | :372（500 歩）、κ (0.20,0.35,0.4832,0.55)（:369） |
| H15 | `tri_loop_o8_multishell_dynamics_v0.py` | `tri_K` :76-110 | u1 = (1,√3,1,√3)/√8（:74）、`uK + eps0*(eRK+eQK)`、eps0 = 1e-3（:174, :188）、300 歩（:190）、K = 1〜3 |
| H16・H17 | `tri_loop_o8_2step_and_coupled_lock_v0.py`（M） | `F2_K` :66-70、`xn = (1.0 - kap) * x + kap * f2x`（:92） | :90（150 歩）、:125（80 歩） |
| H16・H17 | `tri_loop_o8_higherK_dynamics_v0.py`（N） | `tri_fast_K` :69-75 | :110（150 歩、K = 1〜6）、κ (0.4832,0.6408,0.7,1.0)（:107） |
| H16・H17 | `tri_loop_rapidH_independent_audit_v0.py`（multishell） | `run_G2` :205-215（繰り返し :209） | nmax 3000、K = 1〜9（:223-225）、K = 11 は 500 歩（:258） |

- H16・H17 の n = 3000 の値は独立監査の `run_G2` から出る（M と N は 150 歩まで）。
- 出力：各 `results/<プログラム名>.txt`、独立監査のログ 5 本 `results/tri_loop_rapidH_independent_audit_v0_{blocks,multishell,map54,fixed,logs}.txt`、`results/rapidH_data/`（13 ファイル）はある。

## E. 厳密な再現を妨げる点（H）

- 配列全体の走行は 54³（H3・H11）と 64³（検証 B）。54 は大きさ 8・64・512 の外。
- H4〜H10・H15〜H17 は縮約写像で、配列を走らせる走行系では直接は再現できない。配列全体に戻すには、縮約前の配列の初期値を作る必要がある（H3 がその照合を 30 歩だけ行っている）。
- H17 の奇数殻の離脱は、プログラム自身が「滞在が終わる段は丸め誤差がきっかけで、実行ごとに変わりうる」と書く（`tri_loop_rapidH_independent_audit_v0.py:265`）。論文も「丸め誤差を契機に離脱」と書く（H.md:169）。離脱の段は再現の対象にできない。
- H8 は出どころのプログラムが本文から特定できない（不明）。
- 正規化は全走行で毎歩フロベニウスノルム割り。正規化なしの走行系とは別の写像である。

## F. 本文で主張の出どころになっていないプログラム

`build_tex_rapidH_20261202.py`、`zenodo_publish_rapidH_20261202.py`、`plot_rapidH_figures_v0.py`（作図、H.md:195）、`rapidH_manifest_v0.py`（ハッシュ記録、H.md:196）。

---

# 3. 速報 I

## A. ヘッダ

- 論文 md：D1/I.md（206 行）。
- 一行の内容：54D の 2 行写像の物質存在上限壁、連成系の K = 3 生存帯、フル 54³ での同時破れ、異種 2 体頂点の選択則、511 次元スペクトル定理、α の 3 経路の判定を報告する。

## B. 計算に基づく主張の一覧

| 番号 | 主張（md 行） | 名指しのプログラム（md 行） | 種別 |
|---|---|---|---|
| I1 | 壁 κ ≥ 0.69300（監査 n = 800 で 0.69240、検証 P n = 1000 で 0.69275–0.69300）（I.md:34） | `tri_loop_54d_kappa_bifurcation_07_v0.py`、`tri_loop_rapidI_independent_audit_v0.py`（I.md:30） | 縮約写像の走行 |
| I2 | 周期 2 ロック窓 [0.6200, 0.6660]、κ ≥ 0.6695 で崩壊、周期窓の列（I.md:37） | 同上（I.md:30） | 縮約写像の走行 |
| I3 | 表 1：Case 1〜3（例 Case 2 n = 45 で L 0.9384／0.8053、sin²θW 0.3315；Case 3 n = 30 で比 1972.6）（I.md:50-52） | `tri_loop_54d_simultaneous_sm_gen_v0.py`（I.md:46） | **走行（配列全体、54³）** |
| I4 | G_κ^(2) では全 κ で物質が崩壊。対称成分の漏れ 0.5774、0.8165（I.md:67-68） | `tri_loop_coupled_o8K_54d_dynamics_v0.py`（I.md:66） | 縮約写像の走行＋静的 |
| I5 | 7 次元完全閉包、漏れ 6.340e-16。n = 300 で κ_wall(2) = 0.69925、(4) = 0.69836（I.md:69-71） | `tri_loop_coupled_exact_closure_audit_v0.py`（I.md:69） | 静的＋縮約写像の走行 |
| I6 | 4D 射影の壁 0.69935、0.69852（I.md:71） | `tri_loop_coupled_matter_wall_K1_5_v0.py`（I.md:71） | 縮約写像の走行 |
| I7 | K = 3・κ = 0.6408 で |Y| = 0.6331、階層比 3.791。K = 5 は崩壊（I.md:72） | 検証 S（I.md:69 の項の内） | 縮約写像の走行 |
| I8 | K = 3 の生存帯 [0.6350, 0.6550]、|Q|/|R| = 1.29904、3.795 倍（I.md:77） | `tri_loop_K3_exact_survival_window_v0.py`（I.md:76） | 縮約写像の走行 |
| I9 | 異種 2 体頂点の選択則（I.md:91） | `tri_loop_electron_photon_2body_readout_v0.py`、`tri_loop_em_projected_vertex_K_v0.py`（I.md:91） | 静的 |
| I10 | 外部 10 ペアの 4 段階の底（I.md:101） | `tri_loop_4forces_2body_Kscaling_v0.py`（I.md:101） | 静的 |
| I11 | 定理 1：‖[L1, L2]‖ = 6.88e-16、μ_F(m) = α1^m + 2 α2^m（I.md:119-126） | `tri_loop_mshell_scale_selection_v0.py`（I.md:117） | 静的 |
| I12 | K_max = 6、κ = 0.6408 で n = 15–20 に W(2) = 0.0453、n = 25–60 に W(6) = 0.473、W(5) = 0.331、W(4) = 0.149（I.md:128） | 同上（I.md:117） | 縮約写像の走行 |
| I13 | 偶数殻の壁：n = 300 で K = 2 0.699211、K = 4 0.698305；n = 600 で 0.694898、0.694164（I.md:140） | `tri_loop_alpha_routes_and_wall_limit_v0.py`（I.md:137） | 縮約写像の走行 |

## C. 配列全体の走行の条件（I3）

プログラム：`tri_loop_54d_simultaneous_sm_gen_v0.py`。

- 初期値（:107-111）：`T = -0.6 * (Bf3 + Bf2 + (1.0 - eps_sm) * (Bf3X + Bf2X + Bf1X))` に、世代の重み `1.0 + eps_gen * d_gen[c]` を掛けた物質部分を足し、正規化する。N = 54。非ゼロ個数は不明。
- 条件（:138-142）：κ = 0.25／0.25／0.4832、eps_sm = 1e-3／1e-2／1e-3、eps_gen = 1e-3、φ = 0.25π、歩数 45／45／30。
- 更新と正規化（:116-121）：`tr = m.tri(T)`（:117）、符号 sgn（:119）、混合と正規化（:120-121）。報告歩は :122。
- Tri の実装：`hexagon_exp6_54d_kappa_v0.py:76-85`（H3 と同じ）。
- 乱数なし。float64（複素数を含むかは初期値の d_gen の作りによる。型の宣言行は確かめていない＝不明）。
- 出力：`results/tri_loop_54d_simultaneous_sm_gen_v0.txt`（ある）。状態の保存は無い。

## D. 縮約写像の走行の条件

| 主張 | プログラム | 写像と繰り返しの行 | 初期値・κ・歩数 |
|---|---|---|---|
| I1・I2 | `tri_loop_54d_kappa_bifurcation_07_v0.py` | 2 行写像、走査 :68 | 捨て 800 歩＋記録 200 歩（:41）、`a = r_fp * (1.0 + 1e-3)`（:61）、κ の格子 :115, :119（刻み 0.0005）、:136（1000 歩） |
| I1・I2 | `tri_loop_rapidI_independent_audit_v0.py` | `two_line_step` :32-43 | :58（800 歩）＋:61（32 歩）、:77（600 歩）＋:80（32 歩）。残りは他のログの読み取り |
| I4 | `tri_loop_coupled_o8K_54d_dynamics_v0.py` | `tri_coupled_K` :104-128（einsum :126, :127） | :178（150 歩、2 ステップ）、:219（150 歩、1 ステップ、符号 :224-226）、外部 eps 1e-3（:165）、内部 Z3 1e-3・φ = 0.25π（:150-155） |
| I5・I7 | `tri_loop_coupled_exact_closure_audit_v0.py` | `run_1step_exact` :144-172（:156、:161-163） | 二分法 :178-187（11 回、300 歩）、:188／:194（150 歩） |
| I6 | `tri_loop_coupled_matter_wall_K1_5_v0.py` | `run_1step` :94-120（:106） | 二分法 :126-135（12 回） |
| I8 | `tri_loop_K3_exact_survival_window_v0.py` | `eval_kap` :121-138（:123） | X0 :84-104、走査 :145（κ 0.40–0.72、刻み 0.01、300 歩）、:157-159（0.500–0.710、刻み 0.005、300 と 600 歩） |
| I12 | `tri_loop_mshell_scale_selection_v0.py` | `tri_fast_6` :169-173、`F2_6` :175-177 | 初期値 :180-192（各スケール 1e-3/√6）、κ = 0.6408（:196）、`for n in range(0, 61)`（:197）、:203-204 |
| I13 | `tri_loop_alpha_routes_and_wall_limit_v0.py` | `eval_wall` :129-159（:146） | 二分法 10 回（:143）、範囲 0.688–0.704（:142）、(K, n) = [(2,300),(2,600),(4,300),(4,600),(6,200)]（:164） |

- 出力：各 `results/<プログラム名>.txt`、`results/tri_loop_rapidI_independent_audit_v0.txt`、`results/rapidI_data/`（7 ファイル）はある。

## E. 厳密な再現を妨げる点（I）

- 配列全体の走行は I3 の 54³ だけで、N = 54 は大きさ 8・64・512 の外。
- I1・I2・I13 の壁の値は、歩数（800・1000・300・600）と二分法の回数で変わる量として論文自身が書いている（I.md:34, 140）。カオス帯を含むので、丸めの違う走行系で同じ桁が出るかは分からない。
- I4〜I8・I12・I13 は縮約写像で、配列を走らせる走行系では直接は再現できない。
- 正規化は全走行で毎歩ノルム割り。

## F. 本文で主張の出どころになっていないプログラム

`build_tex_rapidI_20261202.py`、`zenodo_publish_rapidI_20261202.py`、`plot_rapidI_figures_v0.py`（作図、I.md:159）、`rapidI_manifest_v0.py`（I.md:160）。

---

# 4. 速報 J

## A. ヘッダ

- 論文 md：D1/J.md（278 行。250 行以降は文献）。
- 一行の内容：一般 Casimir 表現選択定理、114D・122D の厳密有理閉包、単一セクターの自発停止の不存在、SM 破れでの 4 セクターと CKM 角の同時凍結を報告する。
- 本文はプログラム名を直接は書かず「検証 Z1〜Z5」「独立監査」と書く。対応は表（J.md:238-242）と J.md:232 にある。以下の「名指し」はその対応による。

## B. 計算に基づく主張の一覧

| 番号 | 主張（md 行） | 名指しのプログラム（md 行） | 種別 |
|---|---|---|---|
| J1 | Model A：κ = 0.25・n = 60 で ‖Y10‖/‖Y5‖ = 1.330e-7、κ = 0.4832 で 1.779e-15（J.md:50） | Z1＝`tri_loop_114d_su5_5_10_yukawa_map_v0.py`（節 J.md:43、表 J.md:238） | 縮約写像の走行 |
| J2 | 4 群 8 表現でフル空間 Tri と理論式が最大誤差 2.22e-15（J.md:56） | Z2＝`tri_loop_114d_4var_exact_and_casimir_theorem_v0.py`、独立監査（J.md:56, 239） | 静的 |
| J3 | 4 変数スライスの閉包漏れ 2.143e-15、多項式の相対誤差 2.918e-16（J.md:82） | Z1・Z2（J.md:82） | 静的 |
| J4 | 最小ギャップ 0.4818（10）、0.9959（16）、不動点の種類（J.md:22, 124） | Z3＝`tri_loop_negative_c3_finite_hierarchy_fp_v0.py`（J.md:108, 240） | 静的 |
| J5 | 表 3：5 は n = 100 で 1.94e-3／6.96e-5；10 は n = 200 で 0.977／3.07e-4、n = 500 で 2.65e-3／1.53e-25；16 は n = 200 で 0.970／1.24e-4、n = 500 で 1.71e-7／6.22e-26（J.md:132-134） | Z3（J.md:128） | 縮約写像の走行 |
| J6 | Run 1：破れなし対照は n = 50 で Q = u^c = e^c = 0.2289。破れありは e^c (0.7587, 0.0972)、Q (0.2893, 0.0189)、u^c (3.638e-3, 1.667e-4)（J.md:164） | Z4＝`tri_loop_114d_sm_breaking_freeze_v0.py`、独立監査＝`tri_loop_rapidJ_independent_audit_v0.py`（J.md:144, 232, 241） | **走行（配列全体、114³）** |
| J7 | Run 2・n = 40 の表 4b：10 の比 0.5756／0.5721／0.6011 対 0.5668、CKM 角 19.4829°、L 0.0512 対 1.882e-4、d^c 1.786e-4（J.md:165-174） | Z4、独立監査のログと CSV（J.md:165） | **走行（配列全体、114³）** |
| J8 | Z1 の Model A・B で 10 の比 0.9999／0.9807 付近、CKM 角 19.6888° で凍結（J.md:181） | Z1（J.md:181） | 走行（Model B は配列全体、114³） |
| J9 | 122D の 7 変数閉包、漏れ 1.520e-15、多項式誤差 2.600e-16（J.md:24, 191） | Z5＝`tri_loop_122d_su5_su3f_yukawa_closure_v0.py`（J.md:189, 242） | 静的 |

## C. 配列全体の走行の条件

### J8：`tri_loop_114d_su5_5_10_yukawa_map_v0.py` の Model B

- 初期値（:375-385）：θ0 = 20°、eps = 1e-2、`T = make_T(-0.20, 0.30 * z3_5, 0.30 * z3_10) + 0.05 * T_yuk`、正規化。N = 114。
- 歩数：`for n in range(1, 41)`（:387）。
- 更新と正規化：`Tr = tri(T)`（:388）、`T = 0.75 * T + 0.25 * (Tr / np.linalg.norm(Tr))`（:389）、正規化（:390）。符号因子は無い。κ = 0.25 に当たる。
- Tri の実装：`hexagon_exp6` 系のモジュールからの import（:15）。

### J6：`tri_loop_114d_sm_breaking_freeze_v0.py` の Run 1

- 初期値（:386-388）：`make_T_114_SM(-0.5,-0.5,-0.5,Z3,Z3,Y10_0×3)`、Y10_0 = diag(1, 0.7, 0.3)。N = 114。
- 歩数：`for n in range(1, 51)`（:390）。n == 16 で破れを入れる（:391-392）。破れは `break_to_SM`（:377-382）で、添字 12:24 の成分を 0 にして正規化し直す。
- 更新：`T = 0.85 * T + 0.15 * (Tr / np.linalg.norm(Tr))`（:395）。
- 論文は「n = 15 で X, Y = 0」と書き（J.md:164）、プログラムは n == 16 の歩の頭で破る（:391-392）。数え方の対応はこのファイルだけでは確定しない（不明）。

### J7：同プログラムの Run 2

- 初期値（:409-418）：θ0 = 20°、0.30·diag(1, 0.7, 0.3)、+0.05·T_yuk。
- 歩数：`for n in range(1, 41)`（:420）。n == 11 で破れ（:421-422）。更新：`T = 0.80 * T + 0.20 * (...)`（:425）。

### J6・J7 の対照：`tri_loop_rapidJ_independent_audit_v0.py`

- Run 1 と破れなし対照：:427-454（繰り返し :432、対照 :445-447）。Run 2 と対照：:484-517（:489、:505-507）。
- 出力：`results/rapidJ_data/*.csv`（10 ファイル、ある）、`results/tri_loop_rapidJ_independent_audit_v0.txt`（ある）。

## D. 縮約写像の走行の条件

| 主張 | プログラム | 写像と繰り返しの行 | 初期値・κ・歩数 |
|---|---|---|---|
| J1 | `tri_loop_114d_su5_5_10_yukawa_map_v0.py`（Model A） | `step_G` :273-280 | 初期値 :287-295（a = −0.25、Y5 = Y10 = diag(z3)、eps 1e-3、φ = 0.32π）、`for n in range(1, 61)`（:298）、κ (0.25, 0.4832)（:285） |
| J5 | `tri_loop_negative_c3_finite_hierarchy_fp_v0.py` | `map_tri` :45-51、`x = (1.0 - kappa) * x + kappa * xp`（:155） | :152（500 歩、x = [-0.5,1.0,0.7,0.3] :149、κ = 0.15 :151）、:168（500 歩、eps 1e-3、φ = 0.32π）、セクター :185-194 |
| J5 の検算 | `tri_loop_rapidJ_independent_audit_v0.py` | `run_traj` :293-313（:301） | 500 歩 |

- 環境：Python 3.9.6、NumPy 2.0.2（J.md:231）。

## E. 厳密な再現を妨げる点（J）

- 配列全体の走行はすべて 114³。N = 114 は大きさ 8・64・512 の外。
- J6 は歩の途中で成分を 0 にして正規化し直す操作（破れ）を含む。走行系の側に同じ操作が要る。
- J1・J5 は縮約写像。
- J6 の破れの歩の数え方（15 か 16 か）が論文とプログラムで食い違って見える。確定していない。

## F. 本文で主張の出どころになっていないプログラム

`plot_rapidJ_figures_v0.py`（作図、J.md:233）、`rapidJ_manifest_v0.py`（J.md:234）。

---

# 5. 速報 K

## A. ヘッダ

- 論文 md：D1/K.md（192 行）。
- 一行の内容：N = 64（O8⊗O8）の Case 2 の保存状態 S0〜S5（τ = 0, 100, 1000, 5000, 6541, 10000）を、関係 3 軸・2 モード・MDS・統合読出し・256 歩 FFT・直交チャネル注入で読み、N = 128 の対照と N = 512（128³ 切り取り）の不成立を記録する。
- **この論文の主張はほぼすべて、N = 64 の配列全体の Tri の走行に基づく。**

## B. 計算に基づく主張の一覧

| 番号 | 主張（md 行） | 名指しのプログラム（md 行） | 種別 |
|---|---|---|---|
| K0 | Case 2 の保存データ（6 スナップショット）を 0-diff で再現（K.md:57, 160） | `tri_loop_n64_tau10000_sweep_save_v0.py --case 2 --max-tau 10000`（K.md:160） | **走行（N = 64、200＋10,000 歩）** |
| K1 | 全 6 状態で内側 512 チャネルの 100.000000 % が背景 8 チャネル。非ゼロ座標は延べ 3,015 個（K.md:59） | `tri_loop_case2_all_states_atlas_v0.py`（K.md:57） | 静的（保存状態の読み取り） |
| K2 | 20 歩反復で S2 は ‖P‖ = 0.431 一定、S3 は頂点が静止 4・振動 10・上昇 7・下降 7、σ ≈ 0.002（K.md:60） | 同上（K.md:57, 94） | 走行（N = 64、20 歩） |
| K3 | D1'：S1 は x²/im が 0.483 → 0.975（0→40 歩）、S2・S3 は 0.97483 一定、|e3·v3|² = 1.0000（K.md:71-73、K.md:21） | `tri_loop_D1_case2_thawed_relational_axes_v0.py`（K.md:95, 162） | 走行（N = 64、0〜40 歩） |
| K4 | D1' の判定：固有値差 ≤ 2.8e-17、FAIL_G2_LEAK 3.5e-9〜2.0e-8、S3 のみ 2.5e-9 が残る（K.md:95） | 同上 | 走行（N = 64、5 歩 × 2 本） |
| K5 | D2'：S3 の ani/rot = 0.5367（coh 0.949）、W² = 0.02317 ± 2.2e-9、S2 は 0.02317 ± 2.6e-17（K.md:72-73、K.md:96） | `tri_loop_D2_case2_thawed_clocks_and_W_v0.py`（K.md:96, 163） | 走行（N = 64、60 歩） |
| K6 | D3'：d_eff 14.00（S0）、5.43（S2）、5.38（S3）、6.79（S4・S5）。全 6 点 NON_3D（K.md:70-75、K.md:97） | `tri_loop_D3_case2_thawed_mds_gram_v0.py`（K.md:97, 164） | 走行（N = 64、0〜40 歩） |
| K7 | D4'：rot_std の列、PARTIAL／FAIL（K.md:70-75、K.md:98） | `tri_loop_D4_case2_integrated_xyzt_readout_v0.py`（K.md:98, 165） | 走行（N = 64、0〜100 歩） |
| K8 | 256 歩 FFT：S0〜S3 は平らな広帯域、クレスト比 S2 1.368、S1 1.509、S3 1.556、S4・S5 は DC 100 %（K.md:110、K.md:99） | `tri_loop_case2_harmonics_search_v0.py`（K.md:99, 166） | 走行（N = 64、256 歩） |
| K9 | 注入 60 歩：S2_PatA_eps1.00 は [0.25×4] で共存、S2_PatC は [0.8205, 0.1154, 0.0513, 0.0128] を保存、PatB2 は消滅、S3_PatA_eps0.50 は 0.9336／0.8652／‖P‖ = 0.794、S3_PatA_eps1.00 は [0.2839, 0.0103, 0.1199, 0.5859]（K.md:120-122、K.md:100） | `tri_loop_case2_harmonic_channel_injection_v0.py`（K.md:100, 167） | 走行（N = 64、60 歩 × 16 ケース） |
| K10 | 注入 1,000 歩：対照は回り続け Θ1 = 1528.9、1610.1 rad。注入 4 例は 100〜750 歩で停止。終着 ‖P‖ = 0.8658、0.796、0.408（K.md:124-126、K.md:101） | `tri_loop_D1_to_D4_harmonic_injected_v0.py`（K.md:101, 168） | 走行（N = 64、1,000 歩 × 6 ケース） |
| K11 | 無追加の Case 2 は約 6,400 歩で第 4 層に着く（S4・S5：0.8655／0.668／0.0035）（K.md:125） | 本文に名指し無し。K0 の走行のログに当たる | 走行（N = 64） |
| K12 | N = 128：200 歩で 512 マスの結晶、‖P‖ = 0.091251、d1 = 0.6614、1,000 歩のあいだ解凍なし（K.md:151、K.md:102） | `tri_loop_n128_case2_init_save_v0.py`、`tri_loop_n128_case2_sweep_save_v0.py`（K.md:149, 169） | 走行（N = 128、200＋1,000 歩） |
| K13 | N = 512（O8⊗O8⊗M8 を 128³ に切り取り）：τ ≈ 190 で非ゼロ 32 個へ崩壊。同じ仕組みの N = 64 対照は τ = 1000 で ‖P‖ = 0.3775、厳密版は 0.4310（K.md:103, 152） | `tri_loop_n512_thaw_long_run_v0.py`（K.md:103, 152） | 走行（切り取った 128³ と 16³） |
| K14 | 図 1〜3（K.md:66, 115, 117） | `plot_D_xyzt_and_harmonics_figures_v0.py`（K.md:170） | 作図 |

## C. 走行の条件

### C.1 K0・K11：`tri_loop_n64_tau10000_sweep_save_v0.py`（全体の出発点）

- 数の型：float64。`O8 = np.array(make_mult_table(8), dtype=np.float64)`（:42）。
- 前段の初期値：`T0 = tensor_prod_3d(O8, O8)`（:43）。N = 64。非ゼロ個数はプログラムに出力が無く、不明（八元数の積表の非ゼロ 64 個どうしのクロネッカー積なら 4,096 個になるが、このプログラムでは数えていない）。
- 前段の乱れ：`U[0, 1, 0] += 1e-4`（:45）、`U /= np.linalg.norm(U)`（:46）。最初だけ。乱数なし。
- 前段の歩数：`for _ in range(200): U, _ = step_tri(U)`（:47-48）。
- 正規化：`step_tri`（:19-24）。`P = tri_prod_fast(U)`、`nrm = float(np.linalg.norm(P))`、`nrm < 1e-15` なら零配列、そうでなければ `return P / nrm, nrm`。毎歩フロベニウスノルムで割る。
- Tri の実装：`tri_loop_large_crystal_v0.py:24-35` の `tri_prod_fast`（行列積 2 回）。
- SVD 再構成（Case 2 の初期値の作り方）：`H6 = U.reshape(8,8,8,8,8,8).transpose(0,2,4,1,3,5).reshape(512,512)`（:50）、`np.linalg.svd(H6, full_matrices=False)`（:51）、`outer = Uu[:, 0].reshape(8,8,8)`（:52）、`inner = Vtv[0, :].reshape(8,8,8)`（:53）、Case 2 は `U = tensor_prod_3d(outer, inner)`（:62）、`U /= np.linalg.norm(U)`（:66）。
- Case 2 の種：追加の種は置かない。ラベルは「大域丸め誤差種 ~1e-16, SVD再構成」（:61）。つまり乱れは float64 の SVD と再構成の丸め誤差そのものである。
- Case 1（参考、論文は使わない）：`out_r[0, 1, 0] += 1e-4`（:58）。
- 本走行の歩数：`for tau in range(0, max_tau + 1)`（:84）。`--max-tau` の既定は 10000（:160）。τ = 0 は Tri を 1 回計算してノルムを記録するだけで状態は進めない（:85-88）。
- 保存する歩：`save_taus = {0, 100, 1000, 5000, 6541, 10000}`（:77）。`saved_states[f"U_tau{tau}"] = U.copy()`（:98）。
- 記録する歩：checkpoints（:72-76）と、|Δ‖P‖| > 2e-3 の急変点（:101, :104）。非ゼロの判定閾値は 1e-5（:106）。
- 出力：`results/tri_loop_n64_tau10000_case2_repro_check.txt`（:147、ある）、`results/tri_loop_n64_tau10000_case2_exact_states.npz`（:152-153、ある。中身は U_tau0・U_tau100・U_tau1000・U_tau5000・U_tau6541・U_tau10000 の 6 配列、各 64×64×64 の float64）。
- ログの値：τ = 0 で nz = 512、‖P‖ = 0.046873（ログ 4 行目）。τ = 89 に最初の急変（nz = 2336）。τ = 100 で nz = 1608、‖P‖ = 0.063235（17 行目）。τ = 1000 で ‖P‖ = 0.430963、rank 2（43 行目）。τ = 5000 で ‖P‖ = 0.430965、rank 4（49 行目）。τ = 6300 台で急変が続く（58-65 行目）。τ = 10000 で ‖P‖ = 0.865466、d1 = 0.000、rank 8（101 行目）。
- 「0-diff」について：元のログ `results/tri_loop_n64_tau10000_case2.txt` と再現ログは同じ大きさ（13,301 バイト）だが、109 行目で内容が違う（再現ログの 109 行目は所要時間の行）。それ以外の行が一致するかは 108 行目まで差が出なかったことから分かる。

### C.2 K1〜K10：保存状態から始める追跡（共通）

- 初期値：すべて `results/tri_loop_n64_tau10000_case2_exact_states.npz` から読む。追加の乱れは K9・K10 の注入以外に無い。
- 1 歩：各プログラムが同じ `step_tri` を自分の中に持つ（`tri_prod_fast` → ノルム割り、`nrm < 1e-15` で零配列）。float64。乱数なし。

| 主張 | プログラム | 読み込み | step_tri | 繰り返しの行と歩数 | 出力（すべてある） |
|---|---|---|---|---|---|
| K1・K2 | `tri_loop_case2_all_states_atlas_v0.py` | :32, :690 | :57 | `analyze_dynamics` :543、`for t in range(1, steps + 1)` :573、`DYN_STEPS = 20` :54 | `results/tri_loop_case2_all_states_atlas_v0.{txt,json}`、`results/atlas_*.csv` 4 本（:33-38） |
| K3・K4 | `tri_loop_D1_case2_thawed_relational_axes_v0.py` | :32, :265 | :50-55 | 本線 `for step in range(MAX_STEPS + 1)` :359、進める行 :410-411、`MAX_STEPS = 40` :46、記録歩 [0,1,2,5,10,20,40] :47。G2 回転の比較は元と回転後の 2 本を 5 歩（:301-309） | `results/tri_loop_D1_case2_thawed_relational_axes_v0.{txt,json}`、`results/D1_case2_relational_axes_trajectory_v0.csv` |
| K5 | `tri_loop_D2_case2_thawed_clocks_and_W_v0.py` | :35, :345 | :56 | `for t in range(1, n_steps + 1)` :168、`N_STEPS = 60` :49 | `results/tri_loop_D2_case2_thawed_clocks_and_W_v0.{txt,json}`、`results/D2_case2_clock_summary_v0.csv` |
| K6 | `tri_loop_D3_case2_thawed_mds_gram_v0.py` | :35, :168 | :54 | `for step in range(MAX_STEPS + 1)` :195、進める行 :256、`MAX_STEPS = 40` :49、記録歩 [0,10,20,40] :50 | `results/tri_loop_D3_case2_thawed_mds_gram_v0.{txt,json}`、`results/D3_case2_mds_gram_summary_v0.csv` |
| K7 | `tri_loop_D4_case2_integrated_xyzt_readout_v0.py` | :35, :298 | :53 | `for step in range(n_steps + 1)` :137、進める行 :234、`N_STEPS = 100` :49、記録歩 :50 | `results/tri_loop_D4_case2_integrated_xyzt_readout_v0.{txt,json}`、`results/D4_case2_xyzt_trajectory_v0.csv` |
| K8 | `tri_loop_case2_harmonics_search_v0.py` | :27, :326 | :47 | `for t in range(n_steps)` :162、進める行 :179-181、`N_STEPS = 256` :42、非ゼロ閾値 1e-6 :43 | `results/tri_loop_case2_harmonics_search_v0.{txt,json}`、`results/case2_harmonics_{peaks,summary}_v0.csv` |
| K9 | `tri_loop_case2_harmonic_channel_injection_v0.py` | :35, :245 | :43-48 | `run_case` :153、`for t in range(1, n_steps + 1)` :167-168、`N_STEPS = 60` :40 | `results/tri_loop_case2_harmonic_channel_injection_v0.{txt,json}`、`results/case2_harmonic_injection_summary_v0.csv` |
| K10 | `tri_loop_D1_to_D4_harmonic_injected_v0.py` | :43, :247 | :56-61 | `run_d1_to_d4` :64、`for t in range(1, n_steps + 1)` :122-123、`N_STEPS = 1000` :48、確認歩 (100,250,500,750,1000) :49。G2 比較は 5 歩（:71-75） | `results/tri_loop_D1_to_D4_harmonic_injected_v0.{txt,json}`、`results/D1_to_D4_harmonic_injected_summary_v0.csv` |

- K3〜K7・K10 の読出しの関数は別のモジュールから取り込んでいる（`tri_loop_D1_relational_axes_readout_v0`、`tri_loop_D3_hp2_gravity_and_multishell_gram_v0` など。例 `tri_loop_D1_case2_thawed_relational_axes_v0.py:25`、`tri_loop_D3_case2_thawed_mds_gram_v0.py:28`）。これらの中身は読んでいない（論文本文が主張の出どころとして名指ししていないため）。読出しの定義を再現するにはこれらが要る。

### C.3 K9・K10 の注入の作り方

`tri_loop_case2_harmonic_channel_injection_v0.py` の `build_injected_state`（:64-101）。

- 基底の状態：S2 は `U_tau1000`、S3 は `U_tau5000`（:260）。
- 写しを作る：内側 i 軸の {4,5} 面を角 phi だけ回す（`rotate_inner_45` :51-61）。その b ∈ {0,1} の部分を取り（:78）、空きスロット b0 = 2·(slot−1)（:76）へ `U6[:, :, :, b0:b0 + 2, :, :] += eps * cand`（:98）。最後に全体をノルムで割る（:101）。
- phi の値：0.25、0.50、0.75 をそのまま `np.cos(phi)` に渡している（:56、:269-271）。単位はラジアンで、π は掛かっていない。
- ケース（:263-297）：対照（注入なし）、PatA（eps = 0.05, 0.20, 0.50, 1.00、3 スロット同じ eps）、PatC（eps = 0.375, 0.250, 0.125）、PatB1（外側の重み `1.0 + 0.3 * np.cos(slot_idx * np.pi * c / 4.0)` :88、eps = 0.20、ノルムを合わせる :90-94）、PatB2（外側 i↔k 転置 :85、eps = 0.20）。S2・S3 それぞれ 8 ケースで計 16。
- K10 の 6 ケース：`tri_loop_D1_to_D4_harmonic_injected_v0.py:254-261`（S2_ctrl、S2_PatA_eps1.00、S2_PatC_windowed、S2_PatB1_outer_mod、S3_ctrl、S3_PatC_windowed）。

### C.4 K12：N = 128

`tri_loop_n128_case2_init_save_v0.py`：

- 初期値：`O8 = make_mult_table(8)`（:50）、`H4 = make_mult_table(4)`（:51）、`H16 = tensor_prod_3d(H4, H4)`（:52）、`T0 = tensor_prod_3d(O8, H16)`（:60）。N = 128。
- 乱れ：`U[0, 1, 0] += 1e-4`（:62）、正規化（:63）。歩数：`for s in range(1, 201)`（:69）。
- SVD 再構成：:89-90、`outer`（:94）、`inner`（:95）、`U_case2_tau0 = tensor_prod_3d(outer, inner)`（:100）、正規化（:101）。
- 出力：`results/tri_loop_n128_case2_init_exact.npz`（:113-120、ある。U_raw_200・U_case2_tau0・outer_8・inner_16・sv_top10）、`results/tri_loop_n128_case2_init_exact.txt`（ある）。

`tri_loop_n128_case2_sweep_save_v0.py`：

- 初期値：上の npz の `U_case2_tau0`（:54-56）。歩数：`for tau in range(0, max_tau + 1)`（:77）、`--max-tau` の既定 1000（:161）。
- 静止の判定：d1 < 1e-12 が 50 歩続いたら終了（:92-98, :105, :131-134）。
- 保存する歩：{0, 20, 50, 100, 200, 500, 1000, 2000, max_tau}（:67）と終点（:136）。
- 出力：`results/tri_loop_n128_case2_exact_states.npz`（ある。U_tau0, 20, 50, 100, 200, 500, 1000, 1000_end）、`results/tri_loop_n128_case2_sweep_v0.txt`（ある。τ = 0・200・500・1000 のすべてで nz = 512、‖P‖ = 0.091251、d1 = 0.6614）。

### C.5 K13：N = 512 の切り取り

`tri_loop_n512_thaw_long_run_v0.py`：

- Tri の実装：`tri_prod_compressed`（:36-48）。活性添字 I×J×I（各 128）の部分配列だけで行列積 2 回。`step_tri_compressed`（:51-56）は `nrm < 1e-30` で零配列、そうでなければノルム割り。
- 部品 M8 の作り方：N = 64 の前段と同じ（`U[0, 1, 0] += 1e-4` :63、200 歩 :65-67、SVD :68-71）。内側の活性添字 (4,5)×(0,1)×(4,5) の 2×2×2 を取り出す（:73）。
- Stage 0（N = 64 対照）：Case 2 の初期値を 16³ に切り取り（:175-179）、`for tau in range(10001)`（:197）。出力 `results/init_n64_case2_layer3_layer4.npz`（ある）。
- Stage 1（N = 512 Case 1 型）：`O8_2_c1[0, 1, 0] += 1e-4`（:236）、`tensor_prod_ij(O8_2_c1, M8_sub)`（:237）、`--case1-steps` 既定 300（:144）、繰り返し :248。
- Stage 2（N = 512 Case 2 型）：`H512_exact = tensor_prod_ij(O8_2, M8_sub)`（:286）、SVD 再構成（:293-302）、`for tau in range(args.max_tau_512 + 1)`（:317）、`--max-tau-512` 既定 5000（:143）。早期終了は d1 < 1e-8 が 20 歩続いたとき（:358-361）。
- 出力：`results/tri_loop_n512_thaw_long_run_v0.log`（ある）、`results/init_n512_case1_local_seed.npz`、`results/init_n512_case2_thaw_tau{0,100,200}.npz`、`results/init_n512_case2_rank2_tau150.npz`（ある）。
- ログの値：N = 64 対照の τ = 1000 は ‖P‖ = 0.377535（13 行目）。N = 512 Case 2 型は τ = 190 で nz = 108（81 行目）、τ = 200 と τ = 400 で nz = 32（83・87 行目）。ログの見出しは τ = 0..5000（62 行目）で、確かめた最後の行は τ = 400。論文は τ = 400 と書く（K.md:103）。400 で止まった理由はファイルからは不明。

## D. 厳密な再現を妨げる点（K）

1. **Case 2 の初期値は式で書けない。** 作り方は「float64 で 200 歩走らせた状態を float64 の SVD にかけ、第 1 特異ベクトルの積を取る」であり（`tri_loop_n64_tau10000_sweep_save_v0.py:47-53, :62`）、乱れの中身は丸め誤差である（:61）。SVD の結果は線形代数ライブラリの実装に依存する。丸めのほとんど無い走行系で同じ手順を踏むと、種に当たる成分が生じない可能性がある。これは論文自身も「圧縮や切り取りは丸め順と微弱漏れを変えて軌道を別アトラクタへ逸脱させる」と書いている（K.md:152）。
2. **保存された初期値はある。** `results/tri_loop_n64_tau10000_case2_exact_states.npz` の `U_tau0`（float64、64×64×64）が、Case 2 の本走行の出発点そのものである。前段 200 歩を終えた状態は `results/tri_loop_n64_tau10000_pre200_exact_states.npz` という名前のファイルがあるが、どのプログラムが書いたかは今回開いた範囲では不明。
3. **同じ出発点でも、その後の発展が丸めで決まっている証拠がある。** 同じ手順で作った N = 64 の初期値を、数学的には同値と説明されている切り取り版（`tri_loop_n512_thaw_long_run_v0.py:18-25`）で走らせると、τ = 1000 で ‖P‖ = 0.3775 となり、元の 0.4310 と食い違う（K.md:103, 152、ログ 13 行目）。τ = 100 でも N_eff が 146.44 対 147.19 で違う（同ログ 11 行目と再現ログ 17 行目）。したがって K0 の τ ≥ 89 以降の値（急変の時刻、6541、約 6,400 歩など）は、別の走行系で同じ歩に同じ値が出ることを期待できない。
4. 正規化は毎歩フロベニウスノルム割り。`nrm < 1e-15` で零配列にする打ち切りがある（:22-23）。正規化なしの走行系とは扱いが違う。
5. K3〜K10 は U_tau100・U_tau1000・U_tau5000・U_tau6541・U_tau10000 から始める。これらは 3. の理由で別の走行系では作り直せない可能性が高いが、npz から読めば出発点は同じにできる。そこからの 20〜1,000 歩が一致するかは別の問題である（K4 の 1e-9 台の漏れ、K5 の E_ani ~ 1e-23 は丸めの大きさの量で、論文もそう書く。K.md:95-96）。
6. K12 は N = 128、K13 は 128³ への切り取りで、大きさ 8・64・512 の配列全体の走行ではない。フル 512³ は実行されていない（K.md:152）。
7. 読出しの定義は取り込み元の別モジュールにある（C.2 の末尾）。今回は読んでいない。

## E. 本文で主張の出どころになっていないプログラム

`tri_loop_case2_D1_condition_search_claude_v0.py`（論文自身が「本速報の主結果には含めていない」と書く。K.md:89）、`tri_loop_D{1..4}_*.py`（凍結層の予備検証、K.md:93 に総称で挙がるだけ。個々のファイル名は本文に無い）。`programs_summary.tsv` にある `_*.py` と `_save_v0.py` は、K.md:93 と K.md:102 の省略書きから機械的に切り出された断片で、実在のファイル名ではない。

---

# 6. 確かでない点のまとめ

1. H8（n = 25 の階層差）の出どころのプログラムは本文から特定できなかった。
2. H13 の検証 B は本文では表（H.md:201）と括弧書き（H.md:144）でしか出てこない。N = 64 の 200 歩走行を含むので条件を書いたが、論文はその走行の数値を主張していない。
3. H18 のプログラムは表でのみ名指しされている。
4. J6 の破れを入れる歩（論文 n = 15、プログラム n == 16）の対応は未確定。
5. I3 の配列が実数か複素数かは宣言行を確かめていない。
6. K0 の「0-diff」は、元ログと再現ログが 109 行目（所要時間）で初めて違う、というところまでしか確かめていない。
7. `tri_loop_n64_tau10000_pre200_exact_states.npz` を書いたプログラムは不明。
8. N = 512 の切り取り走行が τ = 400 で終わった理由は不明。
9. 縮約写像の繰り返しを「走行」と数えるかどうかで本数が変わる。この報告では分けて書いた。
10. K3〜K7・K10 の読出し関数（別モジュール）は読んでいない。
