# リリースノート：三次元正方配列の三角形ループ積の数値実験（正規化・粒・回転の段・厳密な複素数の状態・八元数のセル・種の閉じ込め）（v1.0・v1.1）

- **公開日**：2026-12-28（v1.0、v1.1 とも）
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/25714206（v1.1、最新）、https://zenodo.org/records/25706848（v1.0）
- **Concept DOI（全版共通）**：`10.5281/zenodo.25706847`（https://doi.org/10.5281/zenodo.25706847）
- **Version DOI（v1.1）**：`10.5281/zenodo.25714206`（https://doi.org/10.5281/zenodo.25714206）
- **Version DOI（v1.0）**：`10.5281/zenodo.25706848`（https://doi.org/10.5281/zenodo.25706848）
- **XSci**：DOI `10.66977/xsci.2612.001t`（https://xsci.com/manuscript/d831367b-7a69-46a9-96bb-a3df65f7446b ）。2026-12-28 公開（英語版）。AI 査読 3 種を公開で依頼（下の「XSci で公開し、AI 査読を依頼」）。同日に v2（Zenodo の v1.1 の英語 PDF）を上げ、v2 にも AI 査読 3 種を公開で依頼（下の「v1.1」の節）
- **Hexagon**：出さない（数値実験の報告と仮説の論文のため。Hexagon に投稿する性質の論文ではないという木原さんの判断、2026-12-28）
- **Zenn 記事**：`articles/triangle-loop-numerical-experiments-exactness-and-development.md`（v1.0 のリンクのまま。v1.1 では変えていない）
- **note**（2026-12-28 公開）：日本語版 https://note.com/kiharanoriaki/n/n72ac14293fac 、英語版 https://note.com/kiharanoriaki/n/n1510a780636d
- **Facebook**（2026-12-28 公開）：日本語版 https://www.facebook.com/kihara.noriaki/posts/pfbid03L7b1nBtKdGVLaCvCeJgzxz5E41LyPZN26g2uZ9PHTi7Sm6MiSMsREzEZyBTEB5dl 、英語版 https://www.facebook.com/kihara.noriaki/posts/pfbid0ioAA2w5AnYbZ6CPfiTxXUcxVtZuWEtQZCbDcJXKop9vtMybx7sVWeHrVRoeDCSrCl
- **X**（2026-12-28 公開）：日本語版 https://x.com/NoriakiKihara/status/2137467638435725442 、英語版 https://x.com/NoriakiKihara/status/2137467872914104763
- **副題**：厳密さと発展は、この演算の形の中で両立しなかった
- **英語題**：Numerical Experiments on the Triangle-Loop Product of a 3D Cubic Array: Normalization, Grains, Rotating Levels, Exact Complex States, Octonion Cells, Seed Confinement — Exactness and Development Did Not Go Together Within the Form of This Operation
- **関連する先行論文**：
  - 倍音構造とベース波の論文 [倍音]（本稿はその続き）：`10.5281/zenodo.25454507`（v1.2 は `10.5281/zenodo.25467179`）
  - 基点として使える初期値の論文 [B]：`10.5281/zenodo.25323242`（v1.3 は `10.5281/zenodo.25467177`）
  - 全ての状態に毎歩種を入れ続けた実験の論文 [S]：`10.5281/zenodo.25260553`（v1.3 は `10.5281/zenodo.25467178`）
  - 『引き込みが要求する対称性』[Hex]：`10.5281/zenodo.24734461`（v1.5 は `10.5281/zenodo.25466554`）
  - 三角形ループ積の反復とテンソル模型 [正準]：`10.5281/zenodo.25495029`（v1.3 は `10.5281/zenodo.25508874`）
  - 33 論文の訂正総括 [Err]：`10.5281/zenodo.24886184`

## 概要

三角形ループ積 $\mathrm{Tri}(T)_{ijk} = \sum_{pqr} (T_{ipq}\, T_{qjr})\, T_{rpk}$ を繰り返す系について、前回の論文 [倍音]（2026-12-21）の後、12 月 22 日から 28 日までに行った実験を、うまくいかなかったものも含めて全部並べ、結果を固定する数値実験論文。「局在し、形が壊れず、位相が回り続ける状態」を初期値として置けるかを、5 通りの正規化、四元数の単位を付けた粒、回転の段、厳密な複素数の状態、八元数のセルの順に調べた。状態から $x, y, z, t$ を読むという仮説は、本稿の実験からは導出できなかった。これは仮説の反証ではない。

主張は 8 つで、二段に分けている。

**上の段：作り直した走行系と厳密計算で確かめたこと**

1. **走行系の誤りと、その影響の範囲**：これまでの走行系は、仮数部の扱いに不備があり、三つの因子を掛ける順番が式と違っていた。実数と複素数では値の違いは丸めだけである。作り直した走行系は、同じ切り捨ての規則を整数でなぞった計算と、30 走行 × 1,000 歩の全歩・全桁で一致した。公開済みの Tri の論文 38 本のうち、式と違う順で掛けたもの、または順番をプログラムが決めていないものは 18 本で、論文の 2.5 節に一覧にした。
5. **指数だけで書ける複素数の状態は、与えた形のまま動かない**：2×2×2 の数え上げ（16,777,216 通りと 64,000,000 通り）と、$N = 8$ の走行 7 本。
6. **八元数のセルでも、同じ向きへ回り続ける動きは出なかった**：$N = 8$ の走行 12 本。
7. **和が 1 項にまとまらなくなると、状態を書くのに要る長さが毎歩約 3 倍になる**：576 ビットの走行で 1、17、39、125、367 ビット、整数の計算で 14、43、130、393 ビット、11 歩で 258 万ビット。
8. **種の閉じ込め**：八元数の積表に入れた種の成分は、添字の XOR の値 $d = i \oplus j \oplus k$ が作る部分群から出ない。整数の厳密計算（$N = 8$ は 11 歩、$N = 64$ は 8 歩、$N = 512$ は 1 歩）。

**下の段：古い走行系での結果（取り直し前）**

2. **正規化は、探している状態を作らない**。
3. **三つの条件を乱れの中で保ったのは、粒 1 つだけである**。
4. **回転を増やすと、乱れで 1 つに減る**。

**著者の読み（仮説。検証が必要）**：三角形ループ積の演算の形の中で、決まった長さで書き続けられる状態は、形が繰り返すか、全部 0 になるか、大きさの比が開くだけで、それ以外の変わり方をする状態は、書くのに要る長さが毎歩約 3 倍になる。短く「厳密さと発展は両立しない」と呼ぶ。下の段の主張 2〜4 は、この読みの根拠には数えていない。

論文には、全計算の一覧と採否（付録 A）、再現手順（付録 B）、反証条件（12.2 節）、外れた予想と途中の誤りの一覧（付録 D）を載せている。

## 掛ける順番の誤りがあった公開論文（18 本）

論文の 2.5 節の一覧と同じ。18 本はどれも実数か複素数の計算で、影響は丸めの違いにとどまり、各論文の主旨は変わらない。数字を論文ごとに取り直してはいない。

- 走行系（C++）が第 1 × 第 3 因子を先に掛けていた 5 本：[Err]、[P1]、[S]、[B]、[倍音]
- 第 2 × 第 3 因子を先に掛けていた 4 本：速報 H・I・J、[Hex]（実験 6 の行。厳密計算の実験と定理・命題は式の順で、影響を受けない）
- 順番を numpy に任せていた 9 本：速報 A〜G、速報 1、統合完成論文

## 公開ファイル（9 点。以下は v1.0 の数字。v1.1 の数字は「v1.1」の節）

- 日本語の md・tex・PDF（1,004 行、40 ページ）
- 英語の md・tex・PDF（1,004 行、48 ページ）
- zip 3 つ（合わせて 11,112 ファイル）
  - `…_part1_old_engine_v0_7_and_its_runs.zip`（5,214 ファイル、98.2 MB）：古い走行系 v0_7 と、その走行の記録・読出し
  - `…_part2_existing_figures_made_again_as_svg_and_png.zip`（451 ファイル、81.5 MB）：既存の図を元のプログラムで作り直した SVG と PNG
  - `…_part3_rebuilt_engines_runs_exact_computations_readouts_figures_and_paper_md.zip`（5,447 ファイル、139.0 MB）：作り直した走行系、走行の記録、厳密計算、読出し、図、論文の md

zip には、付録 A が挙げるフォルダが全部入っている。付録 A が `../<名前>` と書く 3 つのフォルダ（38 本の照合、判定のし直し、初期の Python の論文の一覧）は、zip の中では `folders_of_the_parent_folder/` に置いた。走行の毎歩の状態ファイルと実行ファイルは入れていない（状態ファイルの SHA-256 の一覧は入っている）。リポジトリに入っている小さい状態ファイル 15 個（八元数の積の表の検証の 0・1 歩目と、読み込みの確認の 0 歩目）は、zip にも入っている。ホームのパスを含むファイルは無い。

## 公開前の確認

- **日英の照合**：英訳は 4 つの部分に分けて行ごとに訳し、つないだ後、全文を日本語版と読み比べた。行数は日英とも 1,004 行。数・数式・コードスパン・引用の記号を行ごとに機械で照合した。直した点は、用語の統一（2×2×2 の数え上げの stage A・B、作り方 A・B の construction、keeps rotating）、「追うのをやめた」の訳、[YM] 17 節の引用を [YM] の英語版の文に合わせたこと、節の見出しを主張の題に合わせたこと。
- **英語の図**：英語版の PDF を見て、英語の図 4 枚に表示の不具合があった（図 2 の題が左右で切れる、図 15 の右の枠の縦軸の文字が題に重なる、図 7・8 の題が右で切れる）。同じ表から英語版だけ描き直した（`figures_v4/`、`figures_v5/`。プログラムは `redraw_english_figures_…_v4_20261228.py`、`…_v5_20261228.py`）。数値は変えていない。日本語の図には同じ不具合は無い。付録 A.5 に書いた。
- **zip**：3 つの zip を開いて、名前の重なり、ホームのパス、付録 A のフォルダ名、日英の md の図 16 枚ずつが入っていることを機械で確かめた。part3 を空のフォルダに展開し、45 度の道筋の数え上げのプログラムを走らせて、出力の表が zip の中の表と同じになることを確かめた（実行の記録だけが違う）。

## 公開の経過と公開後の確認

- 送信には約 55 分かかった（zip 3 つで約 319 MB）。最初の実行では、英語の tex の送信に 504 が返って止まった。Zenodo 側のファイルは 9 つとも MD5 が手元と一致していた（504 が返った tex も届いていた）。2 回目の実行ではメタデータまで入り、公開の要求の応答が空で返って止まった（レコードは未公開のままだった）。3 回目の実行で公開された。同じスクリプトを実行し直しただけで、ファイルは変えていない。
- 公開後に、レコードの 9 ファイルの MD5 が手元と一致すること、Concept DOI の転送先が 25706848 であること、Zenn 記事に書いた日英の PDF の URL が開けること（3,484,305 バイトと 3,043,151 バイト）を確かめた。

## 公開スクリプト

- `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/zenodo_publish_paper_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_20261228.py`（`reserve`・`list`・`zip`・`publish`）
- 同じフォルダの `build_tex_and_pdf_of_paper_numerical_experiments_…_20261228.py`（tex と PDF の作成）、`zenodo_metadata_…_20261228.json`、`zenodo_deposit_…_20261228.json`、`zenodo_publish_response_…_20261228.json`

## 手順の記録

日本語 md を木原さんが確認し、後任のチャットによる査読（6 回）の指摘を反映した後、木原さんの指示で、DOI の予約、日本語 md への DOI の埋め込み、英訳、tex・PDF の作成、zip の作成、送信と公開、Zenn 記事、リリースノート、論文目録と docs の更新の順に行った。

## XSci で公開し、AI 査読を依頼（2026-12-28）

Zenodo の公開とコミット・プッシュの後、木原さんの指示により XSci に公開し、AI 査読を注文した。正本は Zenodo で、XSci には英語版の PDF だけを出した（zip は付けていない）。

- **XSci の DOI**：`10.66977/xsci.2612.001t`
- **ページ**：https://xsci.com/manuscript/d831367b-7a69-46a9-96bb-a3df65f7446b
- **出したファイル**：英語版の PDF（48 ページ、Zenodo のものと同じファイル）
- **題**：英語版の題と副題（Zenodo と同じ）
- **要旨**：英語版の要旨の 3 段落（`**` は外した。数式は画面の数式表示に変換され、`$` は残っていない）
- **Also available on**：Other (DOI) で Zenodo の Concept DOI `10.5281/zenodo.25706847`（「Sync」は押していない）
- **分野**：Mathematical Physics、Pure Mathematics。Target journals は空欄
- **キーワード**：triangle-loop product、cubic tensor map、octonion、quaternion、normalization、arbitrary-precision arithmetic、exact computation、order of multiplication、erratum、seed confinement、numerical experiment
- **GitHub**：https://github.com/WurabeSeiji/ai-chat-logs-open
- **著者**：Noriaki Kihara（「This is me」）
- **AI 利用の申告**：「AI was used」。プログラム（作り直した C++/GMP の走行系を含む）・数値実験・厳密な計算・図・日本語と英語の本文は著者の指示のもとで Claude Code が作ったこと、問題・公理・試す初期値の種類・結果の読み・何を計算し何を主張するかは著者が決め、日本語の本文は公開前に著者が読んで確かめたこと、英語版は日本語版の AI 翻訳であること、別の Claude Code のセッションがプログラムと原稿を査読し、その指摘は保存した結果と照合してから採ったこと、を書いた
- **同意**：Submission Agreement、AI and Data Usage Disclosure、Copyright & Licensing Policy は 2026-12-17 に同意済みと表示され、チェックは「自分は著者である」の 1 つだけだった。注文の確定のときの利用規約と返金規定の確認も出なかった
- **査読**：AI Review by XSci、Reviewer3、xPeerd の 3 種を、報告を公開する条件で注文した（合計 0 ドル。「Order placed. AI Review by XSci started. … Reviewer3 started. … xPeerd started.」の表示を確認）

**公開後の確認**：原稿のページで、DOI、題、著者、公開日（December 28, 2026）、Also available on の Zenodo の DOI、分野 2 つ、キーワード 11 個、GitHub、v1 の申告を読んで確かめた。

**入力のときに起きたこと**：ブラウザの操作でキーを 1 字ずつ打つ入力は、字が落ちた（題が「Product f a 3D」になった。申告と要旨でも落ちた）。題・キーワード・申告・GitHub・著者名・Zenodo の DOI は、ページの中のスクリプトで欄の値を設定して入力の通知を送る方法に替え、要旨はエディタを空にしてから段落を空行で区切った文を貼り付ける方法に替えた。公開のボタンを押す前に、全ての欄が意図した文と 1 字ずつ等しいこと、要旨が 3 段落（585・1173・1105 字）であることをスクリプトで確かめた。

## note・Facebook・X（2026-12-28）

論文の公開の後、木原さんの指示で一般向けの記事を作り、木原さんが投稿した。原稿は論文と同じフォルダ（`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/`）にある。

- **note**：`note_numerical_experiments_exactness_and_development_ja_v1.md`、`note_numerical_experiments_exactness_and_development_en_v1.md`。題は「きちんと書ける状態は、なぜ変わってくれないのか？」。前回の記事（12/21）の続きとして、今回の論文と、12/22 のテンソル模型の論文を紹介した。三角形ループ積の形のままの実験をいったん止めて形を考え直すことを、11 節に書いた。図は論文の図 4 枚（日本語版は日本語の図、英語版は英語の図）。PDF の直リンクは、日本語版に日本語 PDF、英語版に英語 PDF だけを置いた。
- **Facebook**：`fb_message_numerical_experiments_exactness_and_development_ja.md`、`fb_message_numerical_experiments_exactness_and_development_en.md`。
- **X**：`x_message_numerical_experiments_exactness_and_development_ja.md`、`x_message_numerical_experiments_exactness_and_development_en.md`。日本語版の最初の原稿は X の数え方（全角 2、半角 1、URL 23、上限 280）で 283 あり、3 超えていた。265 に縮めた版を投稿した。英語版は 270。

## v1.1（2026-12-28）：XSci の AI 査読 3 本の指摘を確かめて直した版

XSci の v1 に届いた AI 査読 3 本（xPeerd、AI Review by XSci、Reviewer3）の指摘を、本文、名指しされたプログラム、保存済みのデータに照らして 1 点ずつ確かめ、当たっている点を直した。木原さんの指示（2026-12-28）で、確認を挟まずに公開まで行った。8 つの主張と数字は変えていない。走行は足していない。

- **Zenodo**：https://zenodo.org/records/25714206 、Version DOI `10.5281/zenodo.25714206`。Concept DOI `10.5281/zenodo.25706847` の転送先は v1.1 になった。
- **確認の記録とプログラム**：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/check_points_raised_by_the_xsci_ai_reviews_of_the_numerical_experiment_paper_first_step_over_each_threshold_for_each_of_the_30_runs_from_the_saved_table_of_figure_a1_v1_20261228/`。図 2 の保存済みの表から、30 走行のそれぞれが各しきい値を初めて超える歩を数え直した。表 1 の 6 行は全部正しかった（21 走行が超え、9 走行は超えない）。
- **論文に書いた対応**：付録 E「v1.1 での訂正：AI 査読 3 本の指摘と、確かめた結果」（E.1 直した点、E.2 著者の読みに関する点、E.3 当たっていなかった点、E.4 採らなかった点）。

### 直した点

- **言い過ぎ・言葉の誤り**：主張 5 の言い方、主張 6（「傾斜を付けた 6 本」「種を入れた 4 本のうち 1 本」、12 個の初期値に限ること）、3 節の「三角形ごと」の正規化の定義（v1.0 は「三つの因子の大きさで割る」と書いていたが、走行系は三角形の 3 辺の長さで割っている）、付録 A.2 の前書き。
- **定義を足した**：κ = 2³²（5.5 節）、720 方向 = 板 5 枚 × 12 × 12（4.1 節）、2×2×2 の数え上げの stage B の理由（6.2 節）、行列 C と 3 つの条件（6.3 節）、R_j の作り方と「1 項にまとまる」の意味（7.4 節）、R_k の式（7.5 節）、回転の段の J と四元数の角（5.1・5.3 節）。
- **限界を書いた**：照合 1 は同じ順で掛ける走行系どうしの比較で、掛ける順番の影響の大きさは測っていない（2.3・2.4 節）。反証条件 2 は有限環を含まない（12.2 節）。
- **書いていなかった事実**：図 2 で 2 走行（whole/c1pi と block8/c1pi）は 165 歩と 324 歩でしきい値を超えた後、364 歩から下がり、368 歩から 2^−350.4 にとどまる（2.3 節）。Reviewer3 の指摘 2 は曲線の読み違いだったが、確かめる中で分かった。
- **文献**：[S11b]、[S13a]、[Gur11]、[KT17] を足した（13.4 節）。
- **図 1**：主張 6 の文だけを直して描き直した（`figures_v12/`、プログラムは `make_figure_a7_…_v12_20261228.py`）。

### 確かめていないこと（論文に書いた）

[E9] の符号の取り決め、公開時点の numpy の版、古い Zenodo の zip とリポジトリの照合、空の板 1 枚が 720 方向の結果を変えるか、2 走行が 2^−350 に落ちる理由、有限環での Tri、打ち切った 10,268 個の状態の追跡、精度を変えた走行。

### 公開ファイル（9 点）

- 日本語の md・tex・PDF（1,077 行、42 ページ、PDF 3,523,038 バイト）
- 英語の md・tex・PDF（1,077 行、53 ページ、PDF 3,065,847 バイト）
- zip 3 つ：part1（5,214 ファイル、98,188,959 バイト）、part2（451 ファイル、81,536,152 バイト）、part3（5,468 ファイルと md 2 つ、140,755,864 バイト）

日英の md は、33 か所の置き換えと付録 E を、置き換える文がそれぞれ 1 回だけ現れることを確かめるプログラムで入れた。tex と PDF は v1.0 と同じ作成プログラムで作り直した。

### 公開の経過（Zenodo の 504）

- `newversion` の最初の呼び出しは空の応答で止まった。下書きができていないことを一覧で確かめてから実行し直し、下書き 25714206 ができた。
- 送信の 1 回目は 1 時間以上かかり、英語の md と zip の part1・part2 に 504 が返った（他は 201）。スクリプトは公開せずに止まった。やり直しで英語の md は入り、zip 2 つはまた 504 だった。その後の試行 2 回は一覧の取得が 504 で止まり、3 回目で zip 2 つが入り、メタデータ、公開まで進んだ。
- **教訓（木原さんの指摘）**：504 が返っても、ファイルが後から一覧に出ることがあり、公開の要求なら公開されていることもある。同じ日に別の論文で、504 の後にファイルが遅れて一覧に出た例が確認されている。504 の後はすぐ送り直さず、待って一覧を取り直し、MD5 を手元と比べ、本当に無いものだけを送る。今回の自動のやり直しは 3 回目で止めた。
- **公開後の確認**：公開レコードは版 v1.1、ファイル 9 つで、9 つとも MD5 が手元と一致。Concept DOI と Version DOI はどちらも records/25714206 に転送される。説明に「Changes in v1.1」の段落がある。

### 公開スクリプト

- `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/zenodo_publish_paper_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_v1_1_20261228.py`（`newversion`・`metadata`・`list`・`zip`・`publish`・`verify`）
- 同じフォルダの `zenodo_deposit_…_v1_1_20261228.json`、`zenodo_metadata_…_v1_1_20261228.json`、`zenodo_publish_response_…_v1_1_20261228.json`

### XSci の v2 と AI 査読の再依頼

- 原稿のページの「Upload New Version」から、Zenodo v1.1 の英語版の PDF（53 ページ）を v2 として上げた。「Reuse supplementary files」は外したまま（zip は付けない）。題と要旨は変えていない。
- Changes Summary（469 字）：Zenodo v1.1 の DOI、8 つの主張と数字は変えず走行も足していないこと、直した言葉、足した定義、書いた限界、表 1 は数え直して正しかったこと、付録 E が全部の指摘に答えていること。
- AI 利用の申告：v1 の文に、この版では Claude Code が v1 の AI 査読 3 本を読み、各点を本文・プログラム・保存済みのデータに照らして確かめ、著者の指示のもとで訂正と付録 E を書いたこと、訂正版の公開は著者が決めたこと、を足した。
- 2 つの欄は、ページの中のスクリプトで値を設定し、意図した文と等しいことを確かめてから「Upload Version」を押した。ページに v2（no review、Dec 28, 2026）が出たことを確かめた。
- v2 に AI Review by XSci、Reviewer3、xPeerd の 3 種を、報告を公開する条件で注文した（合計 0 ドル。「Order placed. AI Review by XSci started. … Reviewer3 started. … xPeerd started.」の表示を確認）。同意は 2026-12-17 に同意済みと表示され、チェックは「自分は著者である」の 1 つだけだった。
- v1 の報告 3 本は、2026-12-30 の 16 時台に自動で公開される。v1 の査読への評点（星）は付けていない。著者の返答も XSci には書いていない（答えは論文の付録 E にある）。

### 変えていないもの

Zenn 記事、note、Facebook、X は v1.0 のリンクのまま（Concept DOI は v1.1 に転送される）。
