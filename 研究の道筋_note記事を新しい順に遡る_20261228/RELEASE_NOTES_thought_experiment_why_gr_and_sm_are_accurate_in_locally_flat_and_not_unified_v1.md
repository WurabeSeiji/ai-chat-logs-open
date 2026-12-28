# リリースノート：思考実験：一般相対性理論と標準理論は、なぜ近傍平坦では極めて高精度で、なぜ統合できないのか（v1.0）

- **公開日**：2026-12-28
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/25710208（v1.0）
- **Concept DOI（全版共通）**：`10.5281/zenodo.25710207`（https://doi.org/10.5281/zenodo.25710207）
- **Version DOI（v1.0）**：`10.5281/zenodo.25710208`（https://doi.org/10.5281/zenodo.25710208）
- **XSci**：DOI `10.66977/xsci.2612.001u`（https://xsci.com/manuscript/e3b7b765-b2e6-4857-acb7-ed4e7bef0418 ）。2026-12-28 公開（英語版）。AI 査読 3 種を公開で依頼（下の「XSci で公開し、AI 査読を依頼」）
- **Hexagon**：出さない（仮説・検討論文で、数学的に厳密な証明の論文ではないため）
- **Zenn 記事**：`articles/thought-experiment-gr-sm-locally-flat-cross-terms.md`
- **note・Facebook・X**：出していない（今回の公開の指示に含まれていない）
- **副題**：和は、交差項が打ち消し合っている自己無撞着な状態では正しい、という仮説と、三角形ループ積の中断後の方針
- **英語題**：Thought Experiment: Why Are General Relativity and the Standard Theory Extremely Accurate in the Locally Flat Regime, and Why Can They Not Be Unified? — The Hypothesis That a Sum Is Right on Self-Consistent States Where the Cross Terms Cancel, and the Direction After the Suspension of the Triangle-Loop Product
- **関連する先行論文**：三角形ループ積の数値実験の論文 [数値実験]（本稿はその続き）：`10.5281/zenodo.25706848`

## 概要

仮説・検討論文である。証明の論文でも、数値実験の論文でもない。新しい走行は行っていない。2026 年 4 月からの研究（背景の時空を置かず、状態どうしの関係だけから時空・粒子・相互作用を読む。研究目標 17 項目）の総括を兼ね、12 月 28 日に三角形ループ積の系列を中断した後の方針を決め直す。

出発点は一つの気づきである。和（$\Sigma$）が悪いのではない。$\sum z_n^2 = 0$ を開くと、交差項の和がゼロであることを要求している。交差項が打ち消し合っている自己無撞着な状態では、和は正しい。

仮説は三つで、どれも著者の仮説であり、検証が必要である。

1. 二つの理論が近傍平坦で高精度なのは、交差項が打ち消し合っている状態の上で読んでいるからである。和・共役・正規化が捨てるものは 2 次（面積）から始まる。
2. 統合できないのは、交差項が打ち消し合っていない所での更新の形が、まだ書けていないからである。正しく読める所は、同時に、何も起きない所である。
3. 三角形ループ積がうまくいかなかったのは、核心（作用は状態自身から決まる）ではなく、演算の形のためである。その中心は、状態の成分を足す和が更新に残ることである。

今後の方針は、核心と原則（規則を外から与えない、無名性、和と割り算を持ち込まない、積和を例外にしない）を残し、打ち消しを読出しの側の出来事にして、更新を指数と位相だけで書く演算系と、順番で結果が変わる積を成分の和に開かずに済む演算を、小さいゲートから探すことである。主張ごとに、何が起きたら改めるかを 8.6 節の表に書いた。

## 公開ファイル（7 点）

- 日本語の md・tex・PDF（621 行、23 ページ）
- 英語の md・tex・PDF（621 行、29 ページ）
- zip 1 つ（170 ファイル、4.1 MB）：`records_programs_data_figures_of_the_thought_experiment_paper_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified_20261228.zip`。note の記事 96 本を新しい順に読んだ一覧、元の論文と照らした確認記録、図 5 枚の表・プログラム・図（日英）・実行記録、参考文献の照合、英訳の行ごとの照合、組版と公開のスクリプト、論文の md（日英）。ホームのパスを含むファイルは無い。

## 査読と版

日本語 md を木原さんが確認した後、Claude Code の別の会話（4 回）、Gemini（3 回）、ChatGPT（2 回）の査読を受けた。採った指摘は論文の版管理（下書き 2〜5）に書いた。主張を弱める方向の指摘（題の変更、「厳密に正しい」の限定、仮説の組み直し）は採っていない。Gemini の 3 回目が挙げた誤記 2 か所は、原稿に無かったので直していない。公開版 v1.0 の本文は下書き 5 と同じである。

## 公開前の確認

- **参考文献**：外部の文献で DOI のある 23 件を全部 Crossref で照会し、題・年・第一著者が一致した（`results/all_external_reference_dois_crossref_lookup_title_year_first_author_v1_20261228.tsv`）。自著の DOI は論文目録と照合した。
- **英訳**：5 つの部分に分けて行ごとに訳し、つないだ後、機械で行ごとに照合した（数式・DOI・コードスパン・引用の札・図のパス。`tools/check_english_translation_…_v1_20261228.py`、結果は `results/` の tsv）。そのうえで、訳に関わっていない 3 つの読み手が全文を日本語版と読み比べた。意味の誤り・抜け・数の違いは報告されなかった。直したのは訳語の統一と読みにくい箇所である（「統合できない」を cannot be unified に、「極めて高精度」を extremely に、「捨てる」を drop に、「開く」を expand に、「置く」を assume に、ほか）。[数値実験] の引用文は、その論文の英語版の文を使った。
- **英語の図**：日本語の図と同じ式・同じ確かめ・同じ表の行から、文面だけを英語にして描いた（`write_the_english_data_tables_…_v1_20261228.py`、`make_the_5_english_figures_…_en_v1_20261228.py`）。5 枚を目で見て、文字の重なりと切れが無いことを確かめた。
- **PDF**：日英とも全ページの縮小一覧を目で見た。英語版で、読み方の節の箇条 3 つが消える不具合があった（行頭の `[Known]:` がリンクの定義として読まれた）。角括弧を `\[ \]` と書いて直した。
- **zip**：ファイル数（168 ＋ 論文の md 2）、英語の図 5 枚が入っていること、ホームのパスが無いことを確かめた。

## 公開後の確認

- Zenodo のレコードの 7 ファイルの MD5 が、手元と全部一致した。
- Concept DOI が Zenodo に転送されることを確かめた。
- 版、題が意図どおりであることを、レコードの API の応答で確かめた。

## 確かめていないこと・判断が残ること

- 英語版 8.3 節の「交換と非交換」は exchange and non-exchange と訳した。交換しない（non-commuting）の意味であれば直す。
- 英語版 4.2 節の「等間隔のゲージ」は an equally spaced gauge と訳した。目盛りの意味であれば scale に直す。
- 英語版 1.2 節の「一定の曲率があっても」は a certain amount of curvature と訳した。定曲率の意味であれば constant curvature に直す。
- 「3 次で止まる場合、曲率は位置に比例して変わる」の一文そのものを載せた文献には当たっていない（[Hall] の級数の公式から言えることとして書いた）。
- [ESS]・[BS]・[LN]・[Hall] の原文は読んでいない。既知の定理の出典としてだけ引いた（論文の付録 A に書いた）。

## 公開スクリプト

- `研究の道筋_note記事を新しい順に遡る_20261228/zenodo_publish_the_thought_experiment_paper_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified_20261228.py`（`reserve`・`list`・`zip`・`publish`）
- 同じフォルダの `build_tex_and_pdf_of_the_thought_experiment_paper_…_ja_20261228.py`（日英の tex と PDF）、`zenodo_metadata_…_20261228.json`、`zenodo_deposit_…_20261228.json`、`zenodo_publish_response_…_20261228.json`

## 手順の記録

木原さんの指示により、DOI の予約、日本語 md への DOI の埋め込み、英訳、英語の図、tex・PDF の作成、zip の作成、送信と公開、Zenn 記事、リリースノート、論文目録と docs の更新の順に行った。送信は 1 回で通った。

## XSci で公開し、AI 査読を依頼（2026-12-28）

Zenodo の公開とコミット・プッシュの後、木原さんの指示により XSci に公開し、AI 査読を注文した。正本は Zenodo で、XSci には英語版の PDF だけを出した（zip は付けていない）。

- **XSci の DOI**：`10.66977/xsci.2612.001u`
- **ページ**：https://xsci.com/manuscript/e3b7b765-b2e6-4857-acb7-ed4e7bef0418
- **出したファイル**：英語版の PDF（29 ページ、Zenodo のものと同じファイル）
- **題**：英語版の題と副題（Zenodo と同じ）
- **要旨**：英語版の要旨の 8 段落（`**` は外した。数式 1 つは画面の数式表示に変換され、`$` は残っていない）。公開ページでは段落の切れ目が詰まって表示される
- **Also available on**：Other (DOI) で Zenodo の Concept DOI `10.5281/zenodo.25710207`（「Sync」は押していない）
- **分野**：Mathematical Physics、Theoretical Physics。Target journals は空欄
- **キーワード**：Zenodo と同じ 15 個
- **GitHub**：https://github.com/WurabeSeiji/ai-chat-logs-open
- **著者**：Noriaki Kihara（「This is me」。メール欄は空欄、「Corresponding author」のチェックは入れていない）
- **AI 利用の申告**：「AI was used」。日本語の下書きは著者との対話と著者の過去の論文・記事の読み直しにもとづいて Claude Code（Claude Fable 5.2）が書いたこと、仮説と方針の内容は著者のものであること、12/28 の著者と ChatGPT の思考実験の記録を 8 節の材料に使ったこと、図と付録 A の確かめの計算は Claude Code が作ったこと、下書き 1 を Claude Code の別の会話・Gemini・ChatGPT が査読し著者が採った指摘を後の下書きに入れたこと、外部文献は Claude Code が書いたプログラムで Crossref と照合したこと、英語版は日本語版の AI 翻訳で、プログラムと別の AI の読み手が行ごとに確かめたこと、日本語の本文は公開前に著者が読んで了承したこと、を書いた
- **同意**：Submission Agreement、AI and Data Usage Disclosure、Copyright & Licensing Policy は 2026-12-17 に同意済みと表示され、チェックは「自分は著者である」の 1 つだけだった。注文の確定のときの利用規約と返金規定の確認も出なかった
- **査読**：AI Review by XSci、Reviewer3、xPeerd の 3 種を、報告を公開する条件で注文した（合計 0 ドル。「Order placed. AI Review by XSci started. … Reviewer3 started. … xPeerd started.」の表示を確認）

**公開前の確認**：公開のボタンを押す前に、Zenodo の DOI・題・キーワード・GitHub・著者名・申告の各欄が意図した文と 1 字ずつ等しいこと、要旨の 8 段落がそれぞれ意図した文と等しいこと（数式の要素は `$…$` に戻して比べた）を、ページの中のスクリプトで確かめた。

**公開後の確認**：原稿のページで、DOI、題、著者、公開日（December 28, 2026）、Also available on の Zenodo の DOI、分野 2 つ、キーワード 15 個、GitHub、v1 の申告を読んで確かめた。査読報告は届いていない（確認した時点で 3 種とも進行中）。
