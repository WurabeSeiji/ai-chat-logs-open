# リリースノート：引き込みが要求する対称性：三角形ループのテンソル写像の鞍型特異点と、リー代数・黄金数体・八元数の必然的な接続（v1.0・v1.1・v1.2・v1.3・v1.4・v1.5）

- **公開日**：2026-12-02
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/25466554（v1.5、最新）／ https://zenodo.org/records/25455733（v1.4）／ https://zenodo.org/records/25443787（v1.3）／ https://zenodo.org/records/25329342（v1.2）／ https://zenodo.org/records/24735447（v1.1）／ https://zenodo.org/records/24734462（v1.0）
- **Concept DOI（全版共通）**：`10.5281/zenodo.24734461`（https://doi.org/10.5281/zenodo.24734461）
- **Version DOI（v1.5）**：`10.5281/zenodo.25466554`（https://doi.org/10.5281/zenodo.25466554）
- **Version DOI（v1.4）**：`10.5281/zenodo.25455733`（https://doi.org/10.5281/zenodo.25455733）
- **Version DOI（v1.3）**：`10.5281/zenodo.25443787`（https://doi.org/10.5281/zenodo.25443787）
- **Version DOI（v1.2）**：`10.5281/zenodo.25329342`（https://doi.org/10.5281/zenodo.25329342）
- **Version DOI（v1.1）**：`10.5281/zenodo.24735447`（https://doi.org/10.5281/zenodo.24735447）
- **Version DOI（v1.0）**：`10.5281/zenodo.24734462`（https://doi.org/10.5281/zenodo.24734462）
- **英語題**：Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions
- **Zenn 記事**：`articles/symmetry-required-by-attraction-hexagon.md`
- **note 記事**：新しい記事は書かず、前回の速報 A〜F 総括の note 記事の冒頭に追記（要点・同じ言語の PDF への直接リンク・訂正 3 点）を加えた。日本語版：https://note.com/kiharanoriaki/n/nfb9099bf9f48 、英語版：https://note.com/kiharanoriaki/n/ncd88139353ee
- **Hexagon 投稿用**：`hexagon_submission_en_20261202.zip`（英語版 tex と図 6 枚。pdflatex 単体でエラー 0・Overfull 0 を確認）
- **Hexagon**：`hexagon:2612.00191v1`（https://hexagonmath.org/2612.00191 、PDF：https://hexagonmath.org/pdf/2612.00191v1）。2026-12-02 公開（英語版、CC BY 4.0）
- **XSci**：DOI `10.66977/xsci.2612.001g`（https://xsci.com/manuscript/d7329e35-072e-4597-8147-be0a35801e42 ）。2026-12-17 公開（英語版）。AI 査読 3 種を公開で依頼
- **接続する先行論文**：速報 G `10.5281/zenodo.24714296`、速報 A〜F 総括 `10.5281/zenodo.24706118`、速報 A〜F、第 2 次総括論文

## v1.5（2026-12-21）：命題 11.1 の乗数を有理数の厳密計算にし、Sasakura の 2005 年・2008 年の論文との関係を直した版

Version DOI：`10.5281/zenodo.25466554`（Concept DOI は同じ `10.5281/zenodo.24734461`）。

XSci の v4 への AI 査読（AI Review by XSci、Reviewer3）が届いた。Reviewer3 の報告に指摘は無かった。XSci の査読の指摘を本文と照らして確かめ、あわせて、Sasakura の論文をさかのぼって読んで見つけた引用の誤りと漏れを直した。値と主張は変わらない。

直した内容。

- **実験 11（新しい）**。命題 11.1 が使う 2 つの乗数 $33/16$（8 本）と $-21/8$ を、倍精度の数値から有理数の厳密計算に置き換えた。10 次元の $\mathfrak{su}(5)$ 不変部分空間の上の $D\mathrm{Tri}(U^*)/\lambda$ を有理数の行列として求め、特性多項式が $(x-3)(x+21/8)(x-33/16)^8$ であることを確かめた。v1.4 までの値はどちらも厳密だった。11.5 節に方法と行列を書き、命題 11.1 の証明、その後の「述べた数値の精度で成り立つ」（実直交な $G$ について厳密に成り立つ、に改めた）、11.6 節、第 12 節の表、付録 A・C を直した。
- **概要の傾きの比較**。省いていた 2 つ（$\mathfrak{su}(3)$ の $3.286$ と $3.322$、純粋な写像の 54 次元の結晶の $2.464$ と $2.386$）を足し、「一致する」を「3.3% 以内で合う」に改めた。
- **2.5 節 (c) の訂正と追加**（原論文を読んで書いた）。
  - 三角形の縮約を 1 ステップとする繰り込みの手続きの提案は、[18] より前の Sasakura の 2008 年の論文 [22] の 5.1 節である。[18] はその反復についてガウス型の配位が引き込み先であることを証明した論文である。v1.4 の「[18] が導入し」「[18] が先である」を直した。
  - Sasakura–Sato [21]（PTEP 2015）の繰り込みの手続きは、$P$ について 2 次の縮約による連続な流れで、[18] の三角形の縮約とは別の手続きである。
  - 運動方程式としての三角形の縮約の固有方程式（[23] の式 (4.8)）と、その解がリー群の不変テンソルから作れることは、Sasakura の 2005 年の論文 [23] にある。v1.4 までは読んでおらず、引用していなかった。$g^{ab}=\delta^{ab}$ のとき、[23] の式 (4.6) の縮約は $\mathrm{Sym}^3$ と $\Lambda^3$ の上で $\mathrm{Tri}$ と一致する（新しい確認プログラム、整数で厳密）。本論文の結晶の方程式はこの式であり、リー群の不変テンソルがその解であることは [23] が先である。続く [24] とあわせて引用した。本論文の結果（結晶での乗数、鞍型の特異点、引き込みに要る対称性）は [23]・[24] には無い。
- 文献は [21]〜[24] の 4 件を足した。
- 採らなかった指摘（Georgi–Glashow の引用。本文を読めなかったので引用していない。対称性は制限として置いたものである、版の履歴と付録 D の長さ）と理由は、付録 B「v1.5 での訂正」に書いた。

ファイルと公開の作業。

- 日本語 md を先に直し、英語 md に同じ差分を反映した。`build_tex_hexagon_20261202.py` で tex と PDF を作り直した。英語 PDF は 96 ページ、日本語 PDF は 104 ページ。どちらも Overfull は 1、欠字は 0。英語 tex の `\bibitem` は 33 件。
- 新しいプログラムと出力：`hexagon_exp11_54d_crystal_su5_invariant_subspace_tangent_operator_in_exact_rational_arithmetic_multipliers_33over16_times_8_and_minus_21over8_20261221.py`、`check_sasakura_2005_equation_of_motion_triangle_contraction_D_equals_tri_on_sym3_and_on_lambda3_and_su2_structure_constants_solve_it_exact_integers_20261221.py`、それぞれ `results/` に同名の txt。
- 図とプログラムの zip（`figures_and_programs_hexagon_20261202.zip`）は 108 ファイル、投稿用 zip（`hexagon_submission_en_20261202.zip`）は 7 ファイルで作り直した。
- Zenodo：`zenodo_publish_hexagon_v1_5_20261221.py`（newversion → zip → upload → verify → publish）。公開後のレコードは 16 ファイル、版 v1.5、公開日 2026-12-21。公開後にレコードを読み直し、論文の 8 ファイルと A0 パネルの 6 ファイルが手元と MD5 で一致すること（残る 2 つはパネルのプレビュー画像で、前の版から引き継いだもの）、Concept DOI の転送が v1.5 のレコードに届くことを確かめた。
- `tools/gen_paper_index.py --add-id 25466554` で `PAPERS_ja.md`、`PAPERS_en.md`、`docs/` を作り直した。
- XSci：同じページ（DOI `10.66977/xsci.2612.001g`）に v5 を上げた（英語 PDF 96 ページ、Zenodo の v1.5 と同じファイル）。Changes Summary に Version DOI と変更の要約（476 字）、AI 利用の申告に v4 の文と v5 の一文を書いた。補足資料は付けていない。要旨は v1.5 の要旨（6 段落）に入れ替え、公開ページで新しい文（有理数の厳密計算、3.3% 以内）が出ていることを確かめた。v5 への AI 査読 3 種（AI Review by XSci、Reviewer3、xPeerd）は、木原さんの了解を得て 2026-12-21 朝に公開の条件で注文した（0 ドル。対象の版は「v5 · latest」、確認のチェックは「自分は著者」の 1 つだけ。「Order placed. … started.」の表示で 3 種とも始まったことを確かめた）。
- Hexagon：`hexagon_submit_v5_20261221.py prepare` で、公開済みの v4 から `revise` で訂正の下書きを開き、Zenodo の v1.5 と同じ投稿用 zip を上げた。静的な確認の警告は 0、プレビューは pdflatex で成功。プレビュー PDF（`hexagon_preview_v5_20261221.pdf`、96 ページ）は手元の英語 PDF と `pdftotext` で違い 0 行。著者コメントは 1,293 字。要旨の欄は 8,000 字の上限を超えたので、欄の中だけ、傾きの比較の括弧書きを短い書き方にし、第 5 段落の案内の文を短くして 7,988 字に収めた（PDF の要旨は全文）。木原さんの了解を得て、`hexagon_submit_v5_20261221.py commit` で確定した（受付は 2026-12-20 23:48:03 UTC＝12/21 08:48 JST、受付の版番号は 2612.00191v5、状態は processing で審査待ち）。
- スクリプトと記録：`zenodo_publish_hexagon_v1_5_20261221.py`、`zenodo_deposit_hexagon_v1_5_20261221.json`、`zenodo_metadata_hexagon_v1_5_20261221.json`、`zenodo_publish_response_hexagon_v1_5_20261221.json`、`hexagon_submit_v5_20261221.py`、`hexagon_submission_state_v5_20261221.json`、`hexagon_preview_v5_20261221.pdf`、`hexagon_preview_log_v5_20261221.txt`。

## v1.4（2026-12-21）：先行研究との関係を 2.5 節に書き、本文の誤り 2 件を直した版

Version DOI：`10.5281/zenodo.25455733`（Concept DOI は同じ `10.5281/zenodo.24734461`）。

Hexagon に出し直した v1.3 について、2026-12-20 23:12 JST にモデレーターから 2 回目の修正の依頼が届いた（メールの件名は「Changes requested for hexagon:2612.00191v2」）。指摘は 2 点である。

- 論文は木原 範昭を唯一の人間の著者としているのに、投稿フォームの申告が「人間の著者を挙げない」になっている。フォームの申告を、著者名と論文の中の記述にそろえること。
- 付録 B が、テンソルの固有対とずらしたべき乗法の原論文をまだ読んでも引用してもいないと書いている。Qi（2005）、Lim（2005）、Kolda–Mayo（2011）、Sasakura（2010。三次の縮約は全対称なテンソルの上で本論文の写像と一致する）を引用し、本論文の結果との関係を説明すること。

あわせて、XSci の v3 への AI 査読 3 本（AI Review by XSci、Reviewer3、xPeerd）を読んで確かめた。

直した内容。定理・命題・数値は変わらない。

- **新しい 2.5 節「先行研究との関係」**。原論文を読んで書いた。
  - (a) $\Lambda^3$ と $\mathrm{Sym}^3$ の中の結晶は、Qi [15]・Lim [16] の Z 固有対（$l^2$ 固有対）である。全空間の中の結晶（八元数の積表など）は対称テンソルの固有対ではない。
  - (b) $F$ は Kolda–Mayo [17] の S-HOPM、減衰写像 $G_\kappa$ は結晶で SS-HOPM（$\alpha=\lambda(1-\kappa)/\kappa$）と同じ線形化 $1-\kappa+\kappa\mu$ をもつ。2.4 節の線形安定性の条件と結果 10.2 の「どの $\kappa$ でも線形不安定」は、[17] の定理 4.8 とその後の注意の、特定の結晶での現れであり、新しい結果として主張しない。本論文が足すのは、特定の結晶での具体的な内容（命題 11.1、$-21/8$、$0<\kappa<16/29$ など）である。
  - (c) $\mathrm{Sym}^3$ の上で $\mathrm{Tri}$ は Sasakura [18] の繰り込みの手続き $R$ と同じ写像、$\Lambda^3$ の上では $R=-\mathrm{Tri}$。三角形の縮約を繰り返す写像として調べることは [18] が先である。
  - (d) 四次の不変量 $\langle T,S(T)\rangle$ は Klebanov–Tarnopolsky [19] の四面体型の相互作用で、勾配は $4S(T)$。
  - (e) Lauret [20] のリー代数の多様体の上の四次の汎関数との違い。
- **本文の誤り 2 件**（Reviewer3 の指摘、本文と照らして指摘のとおり）：4.3 節の主角の数え方（主角は 56 個で、$0$ が 33、$90^\circ$ が 19、間が 4。「残りの 158 個」は誤り）、2.4 節と定理 3.1(3) の「作用は大きさを変えない」（変わらないのは $\sum_j(\mathrm{Tr}\,M_j)^2$）。
- 11.5 節に、$\mathbb{R}^3$ に既約に作用する最小の有限群が $A_4$ であることの一文を足した。
- 由来の表明の「文章の生成状況」を「人と AI の混合」に改め、Hexagon のフォームの申告（`authorshipMode`）を `no-human-author-claimed` から `mixed` にした（木原さんの決定）。著者と責任の記述は変わらない。
- 参考文献に [15]〜[20] を足した。書誌は原論文と Crossref で確かめた。
- 採らなかった指摘（命題 11.1 は制限である、$\mathfrak{su}(5)$ は課したものである、題と主張を狭めよ）と理由は、付録 B「v1.4 での訂正」に書いた。
- 検算：`check_relation_to_prior_work_tri_equals_sasakura_cubic_map_on_sym3_and_damped_map_linearisation_equals_shifted_power_method_at_g2_3form_20261221.py` と `results/` の同名の txt。乱数なし。整数のテンソル（$N=3,4,5$）で $\mathrm{Tri}=R$（全対称）、$\mathrm{Tri}=-R$（全反対称）、$\nabla\langle T,S(T)\rangle=4S(T)$ が厳密に成り立つこと、$G_2$ の 3 形式（$\lambda=1/14$、接方向の乗数 $1$ が 7 個・$-5/3$ が 27 個）で $G_\kappa$ と SS-HOPM のヤコビ行列の固有値の差が $2\times10^{-15}$ 以下であることを確かめた。`figures_and_programs_hexagon_20261202.zip` に入れた（103 ファイル）。

作業の記録：

- 順番：日英の md を直す → Zenodo の新しい版の下書きで DOI を予約 → DOI を md に記入 → 日英の tex・PDF をビルド → 日本語 md と申告文の案を木原さんに提示し了解を得る → 申告文を直して再ビルド → zip → 上げる → 照合 → 公開。今回は DOI の予約が日本語 md の提示より先になった。
- ページ数：英語 92、日本語 100。欠字 0。英語版の参考文献は `\bibitem` 29 件。Overfull は日英とも 1 件で、付録 C の表の新しい行の $\kappa$ の値の並びが欄から約 20pt 出ている（隣の欄には重ならない。PDF を見て確かめた）。
- 投稿用 zip（`hexagon_submission_en_20261202.zip`、7 ファイル）は、別の場所に展開して pdflatex だけで 2 回組み、エラー 0・未定義参照 0・92 ページを確かめた。
- Zenodo：`zenodo_publish_hexagon_v1_4_20261221.py`（newversion → zip → upload → verify → publish）。公開の前に、論文の 8 ファイルが手元と MD5 で一致し、A0 パネルの 8 ファイルが残っていることを確かめた。公開後のレコードは 16 ファイル、版 v1.4、公開日 2026-12-21。公開ページを読み直し、ファイルの MD5、Concept DOI の転送（v1.4 のレコードに届く）、英語 PDF の直リンクを確かめた。説明文の冒頭に v1.4 の変更点を足した。
- A0 パネル（日英）は v1.1 のまま。
- XSci：同じページ（DOI `10.66977/xsci.2612.001g`）に v4 を上げた（2026-12-21 未明。英語 PDF 92 ページ、Zenodo の v1.4 と同じファイル）。Changes Summary に Version DOI と変更の要約（441 字）、AI 利用の申告に「人と AI の混合」の文と v2・v3・v4 で Claude Code を使った分を書いた。補足資料は付けていない。要旨は変わらないのでそのまま。v4 への AI 査読 3 種（AI Review by XSci、Reviewer3、xPeerd）は、木原さんの指示で 2026-12-21 未明に公開の条件で注文した（0 ドル。対象の版は「v4 · latest」、確認のチェックは「自分は著者」の 1 つだけ）。
- Hexagon：`hexagon_submit_v4_20261221.py prepare` で、差し戻された下書きから `revise` で訂正の下書きを開き、前の版の ZIP を外して、Zenodo の v1.4 と同じ投稿用 zip を上げ直した。申告は `mixed`。静的な確認の警告は 0、プレビューは pdflatex で成功。プレビュー PDF（`hexagon_preview_v4_20261221.pdf`、92 ページ）は手元の英語 PDF と `pdftotext` で違い 0 行。著者コメント（1,360 字）に 2 点への対応と Version DOI を書いた。要旨の欄は v3 と同じ扱い（第 5 段落だけ一文の案内、7,782 字）。最初の `revise` は Hexagon 側の混雑（500・503）で通らず、少し待ってやり直した。木原さんがプレビュー PDF を確かめた後、`hexagon_submit_v4_20261221.py commit` で確定した（受付は 2026-12-20 16:16:44 UTC＝12/21 01:16 JST、受付の版番号は 2612.00191v4、状態は processing で審査待ち）。
- スクリプトと記録：`zenodo_publish_hexagon_v1_4_20261221.py`、`zenodo_deposit_hexagon_v1_4_20261221.json`、`zenodo_metadata_hexagon_v1_4_20261221.json`、`zenodo_publish_response_hexagon_v1_4_20261221.json`、`hexagon_submit_v4_20261221.py`、`hexagon_submission_state_v4_20261221.json`、`hexagon_preview_v4_20261221.pdf`、`hexagon_preview_log_v4_20261221.txt`。

## v1.3（2026-12-20）：Hexagon のモデレーターの指摘を受けて言い方を結果の範囲に合わせた版

Hexagon に出した訂正版 `hexagon:2612.00191v2`（本文は v1.2）について、2026-12-20 にモデレーターから修正の依頼が届いた（Changes requested）。指摘は 1 点である。

- 概要が「豊かな対称性は極めて小さいシードからだけ現れる」と述べ、対称な配置への引き込みを一般的な現象として示している。同じ言い方が 1.1 節、第 11 節の導入、11.7 節にある。
- 論文が確立しているのは、命題 11.1 の、指定した不変部分空間の中での局所的な引き込みである。
- 結果 6.5 自身が、45 度の出発点が八元数の積表の軌道の近くに捕まることを報告している。

本文と照らして指摘のとおりだったので、次のように直した。定理・命題・数値は変わらない。

- 「極めて対称性の高い初期状態に極めて僅かな破れがある場合に起こる引き込みの条件が、特定の対称性を要求する」という一般の形を、54 次元の結晶についての、命題 11.1 の不変部分空間の中での局所的な引き込みの条件、という形に改めた（概要、1.1 節、第 11 節の導入、11.7 節）。
- 「豊かな対称性は極めて小さいシードからだけ現れる」を、シードの谷が示していること（構造の近くに $n$ ステップとどまる出発点は幅 $\rho^{-n}$ 程度の窓に限られる）に改め、これが構造へ到達できる出発点の範囲についての結果ではないことと、結果 6.5 を併記した（概要、第 11 節の導入、11.6 節）。
- 11.6 節の物理的な読み方が仮説であることを明記した。
- 全空間での引き込み、他の結晶での同じ形の判定条件は示していないことを、概要、1.1 節、11.7 節に書いた。
- 付録 B に「v1.3 での訂正」を足した。表題と第 11 節・11.5 節・11.7 節の見出しは変えていない（見出しは本文で述べた範囲の意味、と付録 B に書いた）。

作業の記録：

- 順番：日本語 md を直す → 木原さんに提示 → コミット（`266214bd3`）→ Zenodo の新しい版の下書きで DOI を予約 → 英語 md に同じ修正 → 日英の tex・PDF をビルド → zip を作り直す → 上げる → 照合 → 公開。
- ページ数：英語 86、日本語 95。Overfull 0、欠字 0。英語版の参考文献は `\bibitem` 23 件のまま。
- 投稿用 zip（`hexagon_submission_en_20261202.zip`、7 ファイル）は、別の場所に展開して pdflatex だけで 2 回組み、エラー 0・Overfull 0 を確かめた。
- Zenodo：`zenodo_publish_hexagon_v1_3_20261220.py`（newversion → zip → upload → verify → publish）。公開の前に、論文の 8 ファイルが手元と MD5 で一致し、A0 パネルの 8 ファイルが残っていることを確かめた。レコードは 16 ファイル、版 v1.3、Concept DOI は同じ。レコードの説明文も、主結果の一文を同じ範囲に直し、v1.3 の変更点を冒頭に足した。
- A0 パネル（日英）は v1.1 のままで、v1.0 の言い方（「極めて僅かな破れ」）が残っている。直していない。
- XSci：同じページ（DOI `10.66977/xsci.2612.001g`）に v3 を上げた（2026-12-20。英語 PDF 86 ページ、Zenodo の v1.3 と同じファイル）。Changes Summary に Zenodo の Version DOI（v1.3）と変更の要約、AI 利用の申告に v1 の文と、v2・v3 で Claude Code を使った分を書いた。補足資料は付けていない。ページの要旨も v1.3 の要旨（6 段落）に入れ替え、公開ページで新しい文が表示され、古い言い方が残っていないことを確かめた。v3 への AI 査読 3 種（AI Review by XSci、Reviewer3、xPeerd）は、木原さんの指示で 2026-12-20 に公開の条件で注文した（0 ドル。対象の版は「v3 · latest」、確認のチェックは「自分は著者」の 1 つだけで、Submission Agreement などは 12/17 の同意が有効と表示された）。注文後、ページに「Order placed. AI Review by XSci started. Reviewer3 started. xPeerd started.」と表示された。報告は公開から 48 時間は論文のページに出ない。
- **Hexagon への再投稿（2026-12-20 17:33 JST 受付）**：同じ識別子 hexagon:2612.00191 の改訂版として v1.3 の英語版を出した。受付の版番号は 2612.00191v3、状態は審査中（under_review）。
  - 手順：差し戻された v2 の下書きから `revise` で訂正の下書きを開き、前の版の ZIP を外して、Zenodo v1.3 と同じ `hexagon_submission_en_20261202.zip` を上げ直した。静的な確認の警告は 0、プレビューは pdflatex で成功。
  - 照合：プレビュー PDF（86 ページ）と手元の英語 PDF を `pdftotext` で比べ、違いは 0 行。
  - 著者コメントの欄に、モデレーターの依頼への対応（概要・1.1 節・第 11 節の導入・11.6 節・11.7 節を、命題 11.1 の不変部分空間の中での局所的な引き込みと、滞在時間についてのシードの谷に言い直した。定理・命題・数値は変わらない）と Version DOI 10.5281/zenodo.25443787 を書いた。
  - 要旨の欄は 8000 字までで、論文の要旨（6 段落、8634 字）が入らない。補助的な結果を並べた第 5 段落だけを一文の案内に置き換えて入れた（7782 字。ほかの 5 段落は論文のまま、PDF の要旨は全文）。
  - スクリプトと記録：`hexagon_submit_v3_20261220.py`、`hexagon_submission_state_v3_20261220.json`、`hexagon_preview_v3_20261220.pdf`、`hexagon_preview_log_v3_20261220.txt`。

## v1.2（2026-12-17）：AI 査読の指摘を確かめて直した版

XSci で受けた AI 査読 3 本（Reviewer3 の 13 件、AI Review by XSci、xPeerd）の指摘を、本文と厳密計算で 1 件ずつ確かめた。定理・数値・主張は変わらない。Zenodo の v1.1 は A0 パネルを足しただけの版で論文は v1.0 と同じだったので、論文の本文が変わるこの版を v1.2 とした。

- 本文の書き誤り 3 件：11.5 節（欠陥の類 000 は $G_2$ 不変で、不変でないのは類 100 だけ）、2.2・2.3 節（13・23、11・20 は行列の 3 つ組の次元。作用素の次元は 11・21 と 9・18 で、核は 2 次元）、定理 3.1(3) と 2.4 節（作用は大きさを変えないので、軌道の定数倍と書く）。
- 厳密計算で埋めた点 2 件：命題 8.5（実根が 1 個であることを全ての組について因数分解 $Q(r)=\frac N2(r+\frac kN)(r^2-(1+\frac kN)r+1)$ と判別式で証明）、7.2 節（$\mathfrak{so}(8)$ の種の射影は 3 つの 35 のどれでも 0 でなく、各成分で乗数 $5/3$）。
- 一文の補足 2 件：10.2 節（$\mathfrak{su}(2)$ 型と呼ぶ根拠はグラム階数 3）、8.4 節（(2,1) の結晶の交叉積恒等式は剰余の完全反対称性から全ての組で従う）。
- 直していない指摘（「対称性は課したもの」、命題 11.1 が実直交群だけ、$33/16$ と $U^*$ の谷が倍精度、テンソル固有対の文献への位置づけ、分量）とその理由は、付録 B「v1.2 での訂正」に書いた。$33/16$ の厳密な導出と $U^*$ の谷の多倍長での測り直しは行っていない。
- 検算：`check_points_raised_by_the_ai_reviews_of_the_hexagon_paper_single_real_root_for_all_fibonacci_pairs_so8_seed_in_each_of_the_three_35_operator_dimension_20261217.py` と `results/` の同名の txt（全ての確認が True）。`figures_and_programs_hexagon_20261202.zip` に入れた。
- 英語版の tex：参考文献を `\begin{thebibliography}` と `\bibitem`（23 件）の形にした（`build_tex_hexagon_20261202.py` に処理を足した）。Hexagon の References 欄が v1 で 0 件だったのを直すためで、文面と引用の表記は変えていない。
- ページ数：英語 85、日本語 94。Overfull 0、欠字 0。
- Zenodo：`zenodo_publish_hexagon_v1_2_20261217.py`（newversion → zip → upload → verify → publish）。公開の前に、論文の 8 ファイルが手元と MD5 で一致し、A0 パネルの 8 ファイルが残っていることを確かめた。公開後のレコードは 16 ファイル、版 v1.2、Concept DOI は同じ。
- XSci：同じページ（DOI `10.66977/xsci.2612.001g`）に v2 を上げた（2026-12-17。英語 PDF 85 ページ、Zenodo の v1.2 と同じファイル）。Changes Summary に Zenodo の Version DOI と変更の要約、AI 利用の申告に v1 の文と「v1 への AI 査読 3 本を読み、Claude Code で確かめて直した」ことを書いた。要旨は変えていない。補足資料は付けていない（v1 の zip 2 つは v1 に残る）。v2 への AI 査読 3 種（AI Review by XSci、Reviewer3、xPeerd）は、木原さんの指示で 2026-12-18 未明に公開の条件で注文した（0 ドル）。
- Hexagon：`hexagon_submit_v2_20261217.py prepare` で、公開済みの `hexagon:2612.00191v1` から訂正の下書きを作り（`POST /submissions/{draftId}/revise`）、Zenodo の v1.2 と同じ投稿用 zip を上げ、プレビューまで進めた。プレビュー PDF（`hexagon_preview_v2_20261217.pdf`、85 ページ）は手元の英語 PDF と本文テキストが一致した。静的な確認は警告 0。著者コメントに v2 で直した点と Version DOI（v1.2）を書いた。木原さんの確認の後、2026-12-17 23:02 JST に確定した（`hexagon_submit_v2_20261217.py commit`。受付の版は `2612.00191v2`、状態は processing で審査待ち）。
- 再現コードの zip に入っている `hexagon_scratch/` の 2 ファイルには、v1.0 のときから作業時の絶対パスが残っている。v1.0 と同じ内容のまま入れた。

## Hexagon で公開（2026-12-02）

英語版を Hexagon に投稿し（2026-12-02 14:47 JST 受付）、審査を経て同日 `hexagon:2612.00191v1` として公開された。`https://hexagonmath.org/abs/2612.00191` は `https://hexagonmath.org/2612.00191` に転送される。公開ページで次を確かめた。

- 題：投稿どおり（Symmetry Required by Attraction: …）。分野は math.DS（主）、math.RT、math.RA、math.NT、math-ph。MSC 15A69・17B20・17A35・37C25・65P20。ライセンス CC BY 4.0。DOI は Hexagon 側では未付与。
- 要旨：投稿どおり全文が表示され、数式も描画されている。著者コメントに Zenodo の Concept DOI と、投稿した版の Version DOI（v1.0）を記載。
- PDF：83 ページ。手元のプレビュー PDF（`hexagon_preview_20261202.pdf`）と本文テキストが一致し、違いは表紙に `hexagon:2612.00191v1` が印字されたことだけ。
- 申告：本文は主に AI が生成（著者の指示のもと）、著者の理解は一部（約 30%、本人の見積もり）。人間の著者は木原 範昭のみで、AI は著者に挙げていない。使用ツールは Claude（claude.ai と Claude Code、Claude Opus 5.5）、Antigravity（Gemini）、Python（NumPy、SciPy、mpmath、SymPy）。
- 参考文献：ページの References 欄は 0 件（「No bibliography entries」）。PDF の参考文献（[13] など）は載っている。

## XSci で公開し、AI 査読を依頼（2026-12-17）

査読を受けることを兼ねて、英語版を XSci（https://xsci.com 、プレプリントの公開と公開査読の場）に公開した。XSci の DOI は `10.66977/xsci.2612.001g`。正本は Zenodo のままで、XSci のページの「Also available on」に Zenodo の Concept DOI（`10.5281/zenodo.24734461`）を入れた。

- 原稿：`hexagon_tri_specific_initial_data_en_20261202.pdf`（83 ページ。Zenodo・Hexagon に出したものと同じ英語版で、表紙の Version DOI は v1.0 のまま）。
- 補足資料（論文と一緒に公開。公開後は削除できない）：`hexagon_submission_en_20261202.zip`（LaTeX ソース）、`figures_and_programs_hexagon_20261202.zip`（図とプログラム）。どちらも公開済みのものと同じファイル。
- 題・要旨（6 段落の全文）・キーワードは論文どおり。分野は Pure Mathematics と Mathematical Physics。Hexagon の番号を入れる欄は無かった（識別子の種類が arXiv・bioRxiv・medRxiv・SSRN・DOI だけ）。公開ページでは要旨の段落の切れ目が詰まって表示されている。数式は描画されている。
- AI 利用の申告：「AI was used」。論文の Provenance statement と同じ内容を記入した（本文は主に AI が生成、著者の指示のもと。道具は Claude（claude.ai と Claude Code）、Antigravity（Gemini）、Python。著者の理解は約 30%、本人の見積もり。人間の著者は木原 範昭のみ）。
- 査読：AI 査読 3 種（AI Review by XSci、Reviewer3、xPeerd）を、報告を公開する条件で依頼した。費用は 0 ドル。報告は公開から 48 時間は論文のページに出ず、そのあと論文と一緒に公開される。人間の査読は依頼していない。
- ライセンス：XSci は再利用ライセンスを付けない（著作権は著者に残る）。CC BY 4.0 での再利用は Zenodo と Hexagon の版による。XSci の規約では、公開した版と査読報告を XSci が第三者（AI を開発する組織を含む）に提供できる。木原さんが規約の要点を確認したうえで公開した。
- アカウントは木原さんが ORCID で作成した。入力と送信は Claude Code がブラウザで行い、同意と公開のボタンは木原さんの了解を得てから押した。

## v1.1（2026-12-02）：A0 パネル（日英）を追加

論文の内容を 1 枚にまとめた A0 縦パネルを、日本語版と英語版で追加した。論文のファイルと再現コードの ZIP は v1.0 と同じで、論文に印字した Version DOI は v1.0（`10.5281/zenodo.24734462`）のままである（木原さんの判断）。v1.1 の 16 ファイルはすべて手元とチェックサムで一致することを確かめた。

- 構成：主張（全幅）、1. 鞍型の特異点と底のないシードの谷、2. 主結果（命題 11.1、既約な三重項、$A_4$）、3. $m/n$ 型の谷と $\kappa$ の窓、4. 三つの体系の接続（定理 8.1、系 8.2、定理 8.3、命題 8.4 と降下法、命題 8.5、$\mathbb Z[\phi]$ のノルムと単数、$\mathbb Q(\sqrt5)$ への収束、八元数の交叉積を数式つきで）、5. 支える結果、6. 限界と公開情報。
- 新しい図 3 枚（シードの谷、複製の対称性ごとに残る不安定な向き、$\kappa$ の窓）は、`build_poster_hexagon_assets_20261202.py` が results/ の出力ファイルを読んで描く（数値を手で写さない）。
- 追加ファイル：`ポスター_引き込みが要求する対称性_A0縦_20261202_ja.{pdf,tex}`、`poster_symmetry_required_by_attraction_A0_20261202_en.{pdf,tex}`、プレビュー PNG 2 枚、`build_poster_hexagon_20261202.py`、`build_poster_hexagon_assets_20261202.py`。

## 概要

英語版を基準とし、日本語版はその翻訳。主張は表題・概要・1.1 節の冒頭で言い切り、根拠の種類（証明・厳密計算・全数・2 精度の区間・数値・観察・条件付き）と限界をそれぞれ一度ずつ明記した。

1. **主結果（第 11 節）**：極めて対称性の高い初期状態に極めて僅かな破れがあるとき、引き込みの条件が結果として特定の対称性を要求する。54 次元の結晶では、$\mathfrak{su}(5)$ のもとで残る乗数 $33/16$ の 8 本の向きは複製の上の $\mathfrak{su}(3)$ の随伴をなし、複製の対称性が既約なとき、かつそのときに限り、それらが除かれて $0<\kappa<16/29$ で局所的に引き込む（命題 11.1、Schur の補題）。$A_4$・$SO(3)$・$U(3)$ は足り、$S_3$ は足りない。標準理論が要請する対称性は、引き込みの条件を満たす対称性の一つに含まれる。
2. **仕組み**：鞍型の特異点のシードの谷は試した範囲で底がなく（$\varepsilon=10^{-40}$ まで、傾き＝$1/\log_{10}\rho$）、谷はフィボナッチ比ごとに無数で、減衰の窓 $3/4$、$16/29$、$210/401$、… $\to(3\sqrt5-1)/11$ が谷を選ぶ。
3. **三つの体系の接続**：平坦な 2 ブロック結晶＝$\mathbb Z[\phi]$ のノルム 1 の単数（証明）、その最初が八元数の $G_2$ 3 形式。
4. **支える結果**：Clifford 選別（証明）、$\mathfrak{su}(2)$ の唯一性（核心は証明、力学は 6 代数で厳密）、八元数の積表の窓（2 精度）、$c=512/21$（厳密）。

## 作業の経緯

Antigravity の Hexagon 投稿計画と草稿を Claude Code が引き継ぎ、速報 A〜G を確かめ直しながら書いた。木原さんの指示で主結果を鞍型の特異点と対称性の要求に置き直し、独立した監査を繰り返した。監査で見つかった事実の誤り（「$\mathfrak{su}(5)\oplus\mathfrak{su}(3)\oplus\mathfrak u(1)$ が必要」→ 実際は既約な複製の対称性なら $A_4$ でも足りる、大円の端の 2 つの区間は包含でなく重なり、10.3 節の固有ベクトルは部分的な計算、など）はすべて直した。

## 公開ファイル（全 8 点、Zenodo 登録済み・チェックサム一致を確認）

作業ディレクトリ：`次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`

- `hexagon_tri_specific_initial_data_en_20261202.{md,tex,pdf}`（英語版、基準）
- `hexagon_tri_specific_initial_data_ja_20261202.{md,tex,pdf}`（日本語訳）
- `figures_and_programs_hexagon_20261202.zip`（96 ファイル：プログラム 40 本（依存モジュールを含む）、出力、日英の図 12 枚、探索記録。ZIP だけで exp3・exp7・exp10b の出力がバイト一致することを確認）
- `hexagon_submission_en_20261202.zip`（Hexagon 投稿用）
- リポジトリ付随：`build_tex_hexagon_20261202.py`、`make_hexagon_appendix_v0.py`、`zenodo_publish_hexagon_20261202.py`、`zenodo_metadata_hexagon_20261202.json`、`SHA256SUMS_hexagon_20261202`
