# リリースノート：思考実験：一般相対性理論と標準理論は、なぜ近傍平坦では極めて高精度で、なぜ統合できないのか（v1.0）

- **公開日**：2026-12-28
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/25710208（v1.0）
- **Concept DOI（全版共通）**：`10.5281/zenodo.25710207`（https://doi.org/10.5281/zenodo.25710207）
- **Version DOI（v1.0）**：`10.5281/zenodo.25710208`（https://doi.org/10.5281/zenodo.25710208）
- **XSci**：DOI `10.66977/xsci.2612.001u`（https://xsci.com/manuscript/e3b7b765-b2e6-4857-acb7-ed4e7bef0418 ）。2026-12-28 公開（英語版）。AI 査読 3 種を公開で依頼（下の「XSci で公開し、AI 査読を依頼」）
- **Hexagon**：出さない（仮説・検討論文で、数学的に厳密な証明の論文ではないため）
- **Zenn 記事**：`articles/thought-experiment-gr-sm-locally-flat-cross-terms.md`
- **note**（2026-12-28 公開）：日本語版 https://note.com/kiharanoriaki/n/na7e3fda99f67 、英語版 https://note.com/kiharanoriaki/n/n5096d6f62dff
- **Facebook**（2026-12-28 公開）：日本語版 https://www.facebook.com/kihara.noriaki/posts/pfbid02wtw4AuWBrvKkLvppkJU15pgyYVtGTvNRuL134xTmxD8td9UeT4x1gcP3iqvCq8DEl 、英語版 https://www.facebook.com/kihara.noriaki/posts/pfbid0MHekFrjc25wGwM628M51bsZQxHHnyE5SKzJieo1UphbDhCCjNmTXBNvgTbekhd6Cl
- **X**（2026-12-28 公開）：日本語版 https://x.com/NoriakiKihara/status/2137493950336471079 、英語版 https://x.com/NoriakiKihara/status/2137494239718375808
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

## note（2026-12-28）

XSci の公開の後、木原さんの指示により note の記事の原稿を作った。投稿は木原さんの手作業である。

- **日本語版**：`note_thought_experiment_why_gr_and_sm_are_accurate_and_not_unified_ja_v1.md`。https://note.com/kiharanoriaki/n/na7e3fda99f67
- **英語版**：`note_thought_experiment_why_gr_and_sm_are_accurate_and_not_unified_en_v1.md`。https://note.com/kiharanoriaki/n/n5096d6f62dff
- **題**：「二つの理論は、なぜこれほど正確で、なぜ一つにならないのか？」（英語版は "Why are the two theories so accurate, and why do they not become one?"）
- **位置づけ**：数値実験の論文の記事（12/28、https://note.com/kiharanoriaki/n/n72ac14293fac ）の結び「形のほうを考え直す。次の記事で書く」の続きとして書いた。
- **構成**：導入、PDF の直リンク、Zenodo の Concept DOI、前回の記事、図 1 の後に、1 問い、2 17 の目標のどこまで来たか、3 1 年間同じ壁に近づいていた、4 気づき、5〜7 仮説 1〜3、8 これからの方針、9 まだ分かっていないこと、10 何が起きたら改めるか、11 この論文の作り方、末尾に論文情報・XSci・前回の論文と記事・ハッシュタグ。
- **図**：論文の図 5 枚（日本語版は日本語の図、英語版は英語の図）。記事の中の図番号は出てくる順に振り直した（論文の図 5 が記事の図 2、図 2 が図 3、図 3 が図 4、図 4 が図 5）。
- **PDF の直リンク**：日本語版に日本語 PDF、英語版に英語 PDF だけを置いた。
- **載せなかったもの**：論文の表 4 つは箇条書きにするか図に任せた（6.2 節の 200・408・416 の数は載せていない）。自著の札と外部文献の一覧は省き、数論の定理 [ESS] だけ著者名と年を本文に書いた。
- **確かめたこと**：表 0、`$` 0、「」入りの太字 0、約物で終わる太字 0。図のパスは全部実在し、PDF のファイル名は手元の pdf と一致。英語版は日本語版と見出し 19 対 19、箇条は「This article in Japanese」の 1 行を除いて一致、日本語の残りは 0。英語版の独立の読み比べはしていない。

## Facebook（2026-12-28）

note の公開の後、木原さんの指示により Facebook の文面を作った。投稿は木原さんの手作業である。

- **日本語版**：`fb_message_thought_experiment_why_gr_and_sm_are_accurate_and_not_unified_ja.md`。https://www.facebook.com/kihara.noriaki/posts/pfbid02wtw4AuWBrvKkLvppkJU15pgyYVtGTvNRuL134xTmxD8td9UeT4x1gcP3iqvCq8DEl
- **英語版**：`fb_message_thought_experiment_why_gr_and_sm_are_accurate_and_not_unified_en.md`。https://www.facebook.com/kihara.noriaki/posts/pfbid0MHekFrjc25wGwM628M51bsZQxHHnyE5SKzJieo1UphbDhCCjNmTXBNvgTbekhd6Cl
- **形**：数値実験の論文の文面にならった。1 行目が題、2 行目が「詳細はコメント参照」、本文は番号なし・空行なしの 10 行、ハッシュタグ、`---` の後に【コメント欄用】。本文にリンクは入れていない。
- **本文の中身**：論文の種別、立場、気づき、仮説 1〜3、積和を例外にしていたという振り返り、方針、既知の候補と一様な曲率の限界、検証が必要であることと XSci。
- **コメント欄用**：note の日英、Zenodo の Concept DOI（今回と、前回の数値実験の論文）、XSci、GitHub のフォルダ。

## X（2026-12-28）

Facebook の公開の後、木原さんの指示により X の文面を作った。投稿は木原さんの手作業である。

- **日本語版**：`x_message_thought_experiment_why_gr_and_sm_are_accurate_and_not_unified_ja.md`。https://x.com/NoriakiKihara/status/2137493950336471079
- **英語版**：`x_message_thought_experiment_why_gr_and_sm_are_accurate_and_not_unified_en.md`。https://x.com/NoriakiKihara/status/2137494239718375808
- **形**：数値実験の論文の文面にならった。題（note の題）、主張、note の記事の URL（日本語版は日本語の記事、英語版は英語の記事）、ハッシュタグ。
- **字数**：X の数え方（全角 2、半角 1、URL 23、上限 280）で、日本語版は 272、英語版は 272（最初の案は 290 で超えていたので、最後の文を縮めた）。日本語版の最初の案は 293 で超えていたので、「1 年の研究を振り返った仮説の論文」を「仮説の論文」に縮めた。

## リポジトリの日本語版のファイル名を短くした（2026-12-28）

日本語版の md・tex・pdf のファイル名が 282〜283 バイトあり、GitHub（Linux）のファイル名の上限 255 バイトを超えていた。そのため、GitHub Pages の公開処理（pages-build-deployment）が、下書き 2 をコミットした 15:51 から、Checkout の段階で「File name too long」で失敗し続けていた（6 回）。公開サイトは、その間、14:48 の内容で止まっていた。Mac では通る長さなので、手元では気づかなかった。別の Claude Code の会話（メールの確認）からの指摘で分かった。原因はこの論文のファイル名で、一つ前の数値実験の論文のファイルではない。

- **古い名前**：`論文_思考実験_一般相対性理論と標準理論はなぜ近傍平坦では極めて高精度でなぜ統合できないのか_和は交差項が打ち消し合う自己無撞着な状態では正しいという仮説と三角形ループ積の中断後の方針_20261228`（.md・.tex・.pdf）
- **新しい名前**：`論文_思考実験_一般相対性理論と標準理論はなぜ近傍平坦で高精度でなぜ統合できないのか_20261228`（.md・.tex・.pdf。拡張子込みで 135 バイト）
- **直した参照**：組版のスクリプト（`B.SOURCES` の "ja"）と、公開のスクリプト（`Z.JA_STEM`）の 2 か所。
- **この時点で直さなかったもの**：Zenodo の v1.0 のファイル、PAPERS・docs・Zenn の記事・note の記事にある pdf の直リンク。リポジトリだけを直して Zenodo に上げ直さなかったのは私の読み違いで、木原さんの指摘を受けて、下の節のとおり Zenodo に v1.1 を上げ直した。実行の記録（`logs/`）と Zenodo の応答（json）は、当時の記録なので書き換えていない。
- **中身**：ファイルの中身は変えていない。pdf の MD5 は Zenodo の v1.0 と同じ（e5239a1d3aab14c01d092e63d0231540）。
- **確かめたこと**：リポジトリ全体で、ファイル名（フォルダ名を含む）が 255 バイトを超えるものは、この 3 つだけだった。

## Zenodo に v1.1 を上げ直した（2026-12-28）

- **Version DOI（v1.1）**：10.5281/zenodo.25714735　https://zenodo.org/records/25714735
- **Concept DOI**：10.5281/zenodo.25710207（変わらない。最新の版として v1.1 に転送されることを確かめた）
- **v1.0**：10.5281/zenodo.25710208。公開されたまま残っていて、古い名前のファイルへの直リンクも有効である。
- **変えたこと**：日本語版の md・tex・pdf のファイル名を短くした（283 バイト → 135 バイト）。日英の本文は、日付・版・Version DOI の行と、版管理に足した v1.1 の項のほかは v1.0 と同じである。tex と pdf は新しい DOI を入れて組み直した（日本語 23 ページ、英語 29 ページ）。zip は組み直して、中の日本語版も新しい名前にした（182 ファイル、最長のファイル名 215 バイト）。
- **公開スクリプト**：`zenodo_publish_the_thought_experiment_paper_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified_v1_1_20261228.py`（新しい版の下書きを作る、v1.0 から写されたファイルを外す、送る、メタデータ、公開、照合）。下書き・メタデータ・公開の応答は `zenodo_deposit_…_v1_1_20261228.json`・`zenodo_metadata_…_v1_1_20261228.json`・`zenodo_publish_response_…_v1_1_20261228.json`。
- **公開後の確認**：公開 API で 7 ファイルの MD5 が手元と全部一致、版は v1.1。日本語と英語の pdf の直リンクはどちらも 200。応答の json に鍵は入っていない。
- **目録と Zenn**：`tools/gen_paper_index.py --add-id 25714735` で PAPERS と docs を v1.1 に切り替えた（`docs/p/25714735.html` が新しいページ。`docs/p/25710208.html` は消していない）。Zenn の記事の Version DOI と pdf の直リンクを v1.1 に直した。
- **直していないもの**：note（日本語・英語）と Facebook のコメントにある pdf の直リンクは Zenodo v1.0 を指したままである。v1.0 は残っているのでリンクは有効で、本文も同じ。DOI のリンクは Concept DOI なので v1.1 に届く。XSci は v1 の pdf のままである（本文が同じなので、新しい版は上げていない）。

### 公開の途中で起きたこと

実行の記録は `logs/zenodo_publish_v1_1_run_log_20261228.txt` に、失敗した回も消さずに残してある。

1. 1 回目と 2 回目の実行で、日本語版の md の送信だけが 504（Gateway Time-out）になり、スクリプトはそこで止まった（メタデータと公開には進んでいない）。ほかの 6 ファイルは 201 で届いていた。
2. 1 ファイルだけ送り直しても、62 秒ほどで 504 になった。切り分けのために、同じ中身を別の名前で下書きに送った。`.md` の名前では 504、`.txt` の名前では 56 秒かかって 201 だった。Zenodo 側の処理が 60 秒の制限すれすれまで遅くなっていて、504 は制限を超えた回に出ていた、と読める。なぜこのファイルだけ遅いのかは分からない。
3. 504 が返った送信も、裏では届いていた。下書きの一覧に日本語版の md があり、MD5 は手元と一致した。
4. 切り分けに使った試験用のファイル（`probe_…`）は下書きから消した。1 つは削除も 504 になり、消えるまで確かめ直した。下書きが 7 ファイルだけで、全部の MD5 が手元と一致することを確かめてから、3 回目の実行でメタデータと公開に進んだ。公開された記録に試験用のファイルは入っていない。

## Zenodo に v1.2 を公開した（2026-12-28）

- **Version DOI（v1.2）**：10.5281/zenodo.25716193　https://zenodo.org/records/25716193
- **Concept DOI**：10.5281/zenodo.25710207（変わらない）
- **前の版**：v1.1 は 10.5281/zenodo.25714735、v1.0 は 10.5281/zenodo.25710208。どちらも公開されたまま残っている。
- **変えたこと**：XSci の AI 査読 3 本（xPeerd、AI Review by XSci、Reviewer3）の指摘を本文と [数値実験] に照らして確かめ、誤りと説明の足りない所を直した。直した所は論文の版管理の v1.2 の項に、指摘ごとの判断は `確認記録_XSciのAI査読3本の指摘を本文に照らして確かめた_思考実験論文v1.1_20261228.md` にある。主張は弱めていない。
- **ページ数と zip**：{"論文_思考": 23, "論文_思考_unresolved_marks": 0, "paper": 31, "paper_unresolved_marks": 0}、zip は 189 ファイル・4.2 MB（最長のファイル名 215 バイト）。
- **公開の手順**：`run_release_pipeline_of_the_thought_experiment_paper_v1_2_commit_zenodo_index_commit_20261228.py` を、チャットから切り離したプロセスで実行した。最初のコミット、新しい版の下書き、DOI の記入、tex と pdf、メタデータ、zip、公開、公開後の照合、目録と Zenn の更新、2 回目のコミットまでを 1 本で行う。Zenodo が不調だったので、失敗した段は間をおいてやり直す作りにした。実行の記録は `logs/release_v1_2_pipeline_run_log_20261228.txt`、段ごとの完了の記録は `logs/release_v1_2_pipeline_state_20261228.json` にある。
- **公開後の確認**：公開 API で、版が v1.2 であること、7 ファイルの MD5 が手元と全部一致することを確かめた（スクリプトの verify の段）。
- **目録と Zenn**：`tools/gen_paper_index.py --add-id 25716193` で PAPERS と docs を v1.2 に切り替えた。Zenn の記事の Version DOI と pdf の直リンクを v1.2 に直した。
- **直していないもの**：note（日本語・英語）と Facebook のコメントにある pdf の直リンクは Zenodo v1.0 を指したままである。DOI のリンクは Concept DOI なので v1.2 に届く。

## XSci に v2 を上げ、AI 査読を依頼し直した（2026-12-28）

- **XSci の v1 の査読**：3 本（xPeerd 17:33、AI Review by XSci 17:41、Reviewer3 17:45 着）を原稿のページで全文読んだ。公開条件で注文したので、2026-12-30 の 17:32〜17:45（日本時間）に自動で公開される。指摘ごとの判断は `確認記録_XSciのAI査読3本の指摘を本文に照らして確かめた_思考実験論文v1.1_20261228.md` にある。
- **XSci の v2**：Zenodo v1.2 の英語版の pdf（31 ページ）を「Upload New Version」で上げた。XSci の DOI は同じ（10.66977/xsci.2612.001u）。Changes Summary に Zenodo v1.2 の DOI と直した節を書き（493 字）、AI の使用の申告は v1 の文に、この版で査読を読んで直した分を足した。zip は付けていない。題と要旨は変えていない（要旨は v1.2 でも同じ）。
- **v2 の AI 査読**：3 種（AI Review by XSci、Reviewer3、xPeerd）を公開条件、合計 0 ドルで注文した。同意は 12 月 17 日の分が有効で、チェックは「自分は著者」の 1 つだけだった。「Order placed. AI Review by XSci started. Reviewer3 started. xPeerd started.」の表示を確かめた。報告は 48 時間後に自動で公開される。
- **順番**：Zenodo v1.2 の公開と 2 回目のコミットまでを切り離したプロセスで行い（上の節）、そのあとに XSci をブラウザで操作した。XSci は画面の操作でしか行えない。

## Zenodo に v1.3 を公開した（2026-12-28）

- **Version DOI（v1.3）**：10.5281/zenodo.25717433　https://zenodo.org/records/25717433
- **Concept DOI**：10.5281/zenodo.25710207（変わらない）
- **前の版**：v1.2 は 10.5281/zenodo.25716193、v1.1 は 10.5281/zenodo.25714735、v1.0 は 10.5281/zenodo.25710208。どれも公開されたまま残っている。
- **変えたこと**：XSci の v2（Zenodo v1.2）への AI 査読 3 本（xPeerd、AI Review by XSci、Reviewer3）の指摘を本文と [数値実験] に照らして確かめ、食い違いと説明の足りない所を直した。直した所は論文の版管理の v1.3 の項に、指摘ごとの判断は `確認記録_XSciのv2へのAI査読3本の指摘を本文に照らして確かめた_思考実験論文v1.2_20261228.md` にある。主張は弱めていない。
- **ページ数と zip**：{"論文_思考": 24, "論文_思考_unresolved_marks": 0, "paper": 32, "paper_unresolved_marks": 0}、zip は 198 ファイル・4.2 MB（最長のファイル名 215 バイト）。
- **公開の手順**：`run_release_pipeline_of_the_thought_experiment_paper_v1_3_commit_zenodo_index_commit_20261228.py` を、チャットから切り離したプロセスで実行した。最初のコミット、新しい版の下書き、DOI の記入、tex と pdf、メタデータ、zip、公開、公開後の照合、目録と Zenn の更新、2 回目のコミットまでを 1 本で行う。Zenodo が不調だったので、失敗した段は間をおいてやり直す作りにした。実行の記録は `logs/release_v1_3_pipeline_run_log_20261228.txt`、段ごとの完了の記録は `logs/release_v1_3_pipeline_state_20261228.json` にある。
- **公開後の確認**：公開 API で、版が v1.3 であること、7 ファイルの MD5 が手元と全部一致することを確かめた（スクリプトの verify の段）。
- **目録と Zenn**：`tools/gen_paper_index.py --add-id 25717433` で PAPERS と docs を v1.3 に切り替えた。Zenn の記事の Version DOI と pdf の直リンクを v1.3 に直した。
- **直していないもの**：note（日本語・英語）と Facebook のコメントにある pdf の直リンクは Zenodo v1.0 を指したままである。DOI のリンクは Concept DOI なので v1.3 に届く。

### v1.3 の公開の途中で起きたことと、手順の変更（2026-12-28 22:04〜22:29）

- 1 回目の送信で、7 ファイルのうち日本語の md と pdf が 504 になった。180 秒後に一覧を取り直すと、pdf は届いていた（MD5 一致）。md は無かったので送り直し、また 504 になった。
- 木原さんの指摘（504 になっても、一覧を取り直すと遅れて届いている場合がある。待って送り直すのではなく、一巡して、まだ無ければ制御を戻して考えるほうがよい）を受けて、プログラムを止め、公開の段を書き換えた。一巡だけ送り、504 になったファイルは送り直さず、下書きの一覧を 60 秒おきに 10 回まで取り直す。7 ファイルがそろえば公開の要求だけを送る。そろわなければ終了コード 3 で止まり、判断を人に返す。
- 止めたあと、何も送らずに一覧を 5 回取り直した（約 8 分）。md は現れなかったので、届いていないと判断して、書き換えた手順で起動し直した。その一巡で md はまた 504 になったが、今度は取り直した一覧に現れた。7 ファイルの一致を確かめてから公開の要求を送り、公開された。同じ日のうちに、「504 で本当に届いていない場合」と「504 でも遅れて届く場合」の両方が起きた。
- zip に入っている一連のスクリプトは、書き換える前のものである（zip は公開の段の前に作った）。書き換えたあとのスクリプトは GitHub に在る。

## XSci に v3 を上げた。再査読は依頼していない（2026-12-28）

- **XSci の v2 の査読**：3 本（xPeerd 21:33、AI Review by XSci 21:40、Reviewer3 21:45 着）を原稿のページで全文読んだ。2026-12-30 の同じ時刻に自動で公開される。指摘ごとの判断は `確認記録_XSciのv2へのAI査読3本の指摘を本文に照らして確かめた_思考実験論文v1.2_20261228.md` にある。
- **XSci の v3**：Zenodo v1.3 の英語版の pdf（32 ページ）を「Upload New Version」で上げた。XSci の DOI は同じ（10.66977/xsci.2612.001u）。Changes Summary に Zenodo v1.3 の DOI と直した節を書き（485 字）、AI の使用の申告は v2 の文を、v2 と v3 の両方で査読を読んで直した、という形に書き直した。zip は付けていない。題と要旨は変えていない。原稿のページに「Download v3 (PDF)」と「No review on v3 yet.」が出ていることを確かめた。
- **v3 の AI 査読は注文していない**。木原さんの決定である（「修正して上げ直して、再査読は依頼しないことにしましょう、これ以上は無駄です」）。v1 と v2 の 2 回の査読で、誤り 2 件（8.2 節の周期の説明、6.2 節の [ESS] の取り違え）と、私が直しで足した文が生んだ食い違いが見つかり、直した。

## 論文公開後の思考実験を note（日本語版だけ）に書いた（2026-12-28）

- **記事**：宇宙を一度に更新しているのは、誰なのか？　https://note.com/kiharanoriaki/n/nf709c696e4ec
- **原稿**：`note_thought_experiments_after_the_paper_gods_eye_synchronous_resolution_moving_horizon_and_what_the_literature_says_ja_v1.md`。投稿は木原さんの手作業。
- **位置づけ**：論文ではない。思考実験論文の公開のあとに続けた思考実験（Gemini との記録 `思考実験/tri_gals.md`）と、その論点を既存の文献に照らして調べた結果を、途中のまま書き留めたもの。論文にするほどには固まっていないが、正月休みのあいだも検討を続けるために置く（木原さんの意図）。英語版は作っていない。
- **書き方**：木原さんの指示（note なので、厳密性は横に置いて、わかりやすさと明瞭さに重きを置く）で、式を全部外し、たとえを置き、文献の著者名と断り書きを減らした。最初の案（式と文献名を入れた約 8,000 字）は、同じファイルを上書きしたので残っていない。
- **中身**：系の全体を一度に更新するモデルは神の目であること。外すと排他の問題になること（ビュリダンの原理）。そろって動く範囲という分解能。ブラックホールの無毛と、見る側の近さで変わる境目。釣り合うまでのあいだが軌道であること。時間の向きの分解能。いちばん小さい部品には空間も時間も無いこと。文献で分かったこと 3 点（大きさ 8 の二つの読み方、偶数の大きさで 2 で割れないこと、ビュリダンの原理の前提は連続性であること）。正月休みに考える問い 7 つ。
- **文献の記録**：`思考実験/確認記録_思考実験ログtri_galsの論点と既存文献の本文の照合_Litvinov_Gross_Susskindほか_20261228.md`（9〜11 節が 12 月 28 日夜の追加分）。読み手の AI の報告をまとめたもので、原論文と一字ずつ照らしてはいない。引用する前に原文で確かめること。
- **この節のコミットで初めてリポジトリに入れたもの**：note の原稿、`思考実験/tri_gals.md`、上の文献の記録。note の末尾で、思考実験の記録と文献を調べた記録が GitHub に在ると書いているためである。3 つとも、論文の zip（Zenodo v1.3）には入っていない。
