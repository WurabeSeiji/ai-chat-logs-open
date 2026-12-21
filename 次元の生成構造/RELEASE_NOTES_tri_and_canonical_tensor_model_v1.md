# リリースノート：三角形ループ積 Tri の反復とテンソル模型（v1.0）

- **公開日**：2026-12-22（日本時間 2026-12-22 未明に公開）
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/25495030（v1.0）
- **Concept DOI（全版共通）**：`10.5281/zenodo.25495029`（https://doi.org/10.5281/zenodo.25495029）
- **Version DOI（v1.0）**：`10.5281/zenodo.25495030`（https://doi.org/10.5281/zenodo.25495030）
- **XSci**：DOI `10.66977/xsci.2612.001l`（https://xsci.com/manuscript/469d09c4-9d38-4e4d-8e3c-15db289a5096 ）。2026-12-22 公開（英語版の PDF、Zenodo のものと同じファイル）。「Also available on」に Concept DOI。AI 査読 3 種（AI Review by XSci、Reviewer3、xPeerd）を公開・$0 で依頼
- **Hexagon**：出さない（先行研究との関係を整理する論文で、仮説を含むため）
- **Zenn 記事**：`articles/tri-iteration-and-canonical-tensor-model.md`
- **副題**：正準テンソル模型の波動関数の分母の中の Tri、結晶 $U^*$ と 2005 年の解の形、先行研究の課題への Tri の側からの答え
- **英語題**：Iteration of the Triangle-Loop Product Tri and Tensor Models: Tri in the Denominator of the Wavefunction of the Canonical Tensor Model, the Crystal U* and the 2005 Ansatz, and Answers from the Tri Side to Open Problems of Earlier Work
- **関連する先行論文**（related_identifiers に Version DOI で記載）：[K1]『引き込みが要求する対称性』、[K2] 毎歩種を入れる実験、[K3] 基点として使える初期値、[K4] 種なしの状態の倍音構造とベース波。外部は arXiv の hep-th/0506192、hep-th/0511154、0710.0696、1005.3088、1305.6389、1410.2683
- **ハンドアウト**：`次元の生成構造/Tri写像と正準テンソル模型の接続_笹倉論文の精読_20261221/handout_tri_and_tensor_model_ja_20261222.pdf`（A4 1 枚、2026-12-22 の懇親会用、DOI 記載）。公開版はメールアドレスなし。メールアドレス入りの印刷版（`*_print.pdf`）は環境変数で作るローカルだけのもので、Git にも zip にも入れていない

## 概要

3 添字の実配列に $\mathrm{Tri}(T)_{ijk}=\sum T_{ipq}T_{qjr}T_{rpk}$ を繰り返し掛ける著者の系と、笹倉らのテンソル模型・正準テンソル模型の研究（論文 33 本を精読）との関係を、厳密計算で確かめて整理した。主張は 3 つ。

1. **波動関数の分母の中の Tri**：$N=2$ の分母 $B$ は「輪の不変量 − 四面体の不変量」$=\tfrac12\sum\lVert[M^{(a)},M^{(b)}]\rVert^2$、四面体の不変量の勾配は $4\,\mathrm{Tri}$（一般の $N$）。$N=2$ では $\lambda\neq0$ の固定点は全て $B=0$ 上。$N=3$ の $S_3$ 不変部分空間では、$B$（局所性の尺度）の実数の零点 3 個は全て Tri の固定点で、[NSS14] のピークの候補の面の上にある。
2. **結晶 $U^*$ と 2005 年の解の形**：形そのものは $\mathrm{Tri}=0$。全反対称化したブロックと構造定数のブロックの平面で、実数の固定点は純粋なリー代数と $U^*$（比 $-3:5$）の 2 つだけ。
3. **先行研究の課題への Tri の側からの答え**：対称性の選択、安定性、作用を選ぶ原理、反対称の側、振動、空間として読むこと。

## 公開前の自己精読で直した点（コミット 1a552bf4f）

- $N=3$ の $B$ を「$N=3$ の解の分母」と読める書き方をしていた。$N=2$ の分母と同じ縮約の式で定めた局所性の尺度であり、$N=3$ の解 (4.11)(4.15) の中の量ではない、と要旨・3.1 節・3.3 節・7.4 節に書いた。
- 「発散面」を「ピークの候補の面」に改めた（$c_i$ の符号による）。本文・図とも。
- [NSS14] の原文が L3・L4 について「$N=2$ の $B(P)=0$ と同じく、おそらく力学に根ざしている」と書いていることを引いた。
- 3 次の族の固定点に座標と $\lambda/|P|^2$（負、符号つきの周期 2）と $B$ を載せた（実験 2 が出力する）。実数の解 7 個のうち 1 個が核であることを書いた。
- 部分空間の中の倍率 1 の向きは中立で、$S_3$ の可換子は有限なので回転ではないことを書いた。命題 4 を平面の中に限った。

## 公開ファイル（7 点）

日本語の md・tex・PDF（14 ページ）、英語の md・tex・PDF（16 ページ）、`programs_data_figures_paper_tri_and_tensor_model_20261222.zip`（38 ファイル、2.5 MB）。zip の中身は、このフォルダの追跡ファイル（論文本体 6 点を除く）、前報 [K1] のフォルダから実験 3 が読み込む 3 本（`hexagon_exp6_54d_kappa_v0.py`、`hexagon_exp10_54d_symmetry_restricted_v0.py`、`hexagon_exp11_…_20261221.py`）、共通のビルド・公開モジュール 2 本。笹倉らの原論文と印刷版ハンドアウトは入れていない。zip にホームのパスとメールアドレスが入っていないことをスクリプトの中で確かめた。

**英訳の確認**：日英の md の行数（344 と 345）、数式の数（445 と 447、差は数式の中の日本語と句読点だけ）、表の行数（17 と 17）を照合した。英語の PDF は全ページを画像で見た。図は作図プログラムに引数 `en` を付けて、同じ計算から文字だけ英語にした版を作った（出力の数値は日本語版と一致）。

**公開の経過**：DOI を予約して日本語 md とハンドアウトに記載してから、ビルドと送信をした。最初の送信は日本語 md で 504、2 回目は空の応答で止まった。Zenodo 側の 7 ファイルが MD5 で手元と一致することを確かめ、3 回目に同じスクリプトを実行して（送信済みは飛ばす）公開した。

**公開スクリプト**：`zenodo_publish_paper_tri_and_tensor_model_20261222.py`（フォルダ B の共通モジュールを使う）。メタデータ・下書きの記録・応答は `zenodo_metadata_…`・`zenodo_deposit_…`・`zenodo_publish_response_paper_tri_and_tensor_model_20261222.json`。

**XSci の申告**：AI 利用は「AI was used」。本文の下書き、英訳、厳密計算と作図のプログラム、TeX/PDF のビルド、INSPIRE からの書誌の取得、Zenodo・XSci への公開を、著者の指示のもとで Claude Code（Anthropic、Claude Opus 5.5）が行ったこと、問いと構成（主張・学び・課題）は著者が決め、公開前に日本語の本文を確認したことを書いた。
