# XSci への投稿手順

XSci（https://xsci.com 、プレプリントの公開と公開査読の場）に論文を出すときの手順と注意をまとめる。最初の投稿（2026-12-17、DOI `10.66977/xsci.2612.001g`、『引き込みが要求する対称性』の英語版）で分かったことに基づく。

## 位置づけ

- 正本は Zenodo。XSci は、AI 査読を受けることと読者を広げることのために、Zenodo に公開済みの論文を重ねて出す場所として使う。
- Zenodo で DOI を取る前の論文を、先に XSci に出さない。版の系列の起点が Zenodo でなくなる。
- XSci は独自の DOI（接頭辞 `10.66977`）を付ける。同じ論文に DOI が複数付くので、XSci のページに Zenodo の Concept DOI を入れて正本を示す。

## 方針（2026-12-17、木原さんの決定）

- 今後発表する論文は、Zenodo と XSci の両方に出す。数学的に厳密な論文は Hexagon にも出す。
- XSci には zip（プログラム・出力）を付けない。Zenodo へのリンク（「Also available on」の Concept DOI と GitHub の URL）で済ませる。最初の投稿（『引き込みが要求する対称性』）だけは、この方針の前だったので zip を 2 つ付けてある。
- 原稿の PDF が 10 MB を超える場合は、ブラウザの拡張から添付できないので、木原さんに投稿画面へドラッグしてもらう。

## 投稿の API は無い

- 開発者向けの文書も API の仕様も公開されていない（`/developers`、`/docs`、`/api/docs`、`/openapi.json` は 404。2026-12-17 に確認）。
- `robots.txt` に `/api/` があるが、画面が内部で使う通信で、利用者向けではない。これをまねて自動投稿しない。
- 投稿はブラウザ操作で行う（Claude in Chrome）。

## 条件（2026-12-17 時点）

| 項目 | 内容 |
|---|---|
| 費用 | 投稿は無料。AI 査読は報告を公開するなら 3 種とも無料、非公開にすると有料（15・19・5 ドル）。人間の査読は有料（公開で 249 ドル） |
| 原稿 | PDF だけ、50 MB まで |
| 補足資料 | LaTeX ソース（.tex か .zip、1 ファイルだけ）と、データ・コード・図（.zip ほか）。合計 200 MB まで。論文と一緒に公開され、公開後は削除できない |
| 審査 | 公開前の審査は無い。押すとすぐ DOI つきで公開される |
| ライセンス | 選べない。XSci は再利用ライセンスを付けない（著作権は著者に残る）。CC BY 4.0 での再利用は Zenodo の版による |
| 第三者への提供 | 公開した版と査読報告を、XSci が第三者（AI を開発する組織を含む）に提供できる。木原さんは了解済み（2026-12-17） |
| 取り消し | できない。取り下げを頼んでも、取り下げの表示が付くだけで題・著者・DOI の記録は残る |
| AI の利用 | 可。全ての利用を申告する。AI を著者に載せることは不可 |
| 他所での公開 | 他のプレプリントサーバに出したものも可。雑誌・会議で出版済みのものは不可 |
| 版 | 改訂版を同じ DOI の下に追加できる |

規約は改訂される。投稿のたびに、同意を求められる文書の版と日付を画面で確かめる（今回は Submission Agreement v19、利用規約 2026/11/27、返金規定 v15）。

## 役割の分担

- **木原さん**：Chrome で XSci にログインする（「Continue with ORCID」）。パスワードや認可の操作は木原さんが行う。
- **Claude Code**：ファイルの添付、各欄の入力、査読の選択。
- **木原さんの了解が要る箇所**：同意のチェックと公開のボタン。入力した内容と同意の文面を見せてから押す。
  1. 自分は著者で、全著者を代表して公開できる
  2. Submission Agreement への同意
  3. AI and Data Usage Disclosure と Copyright & Licensing Policy への同意
  4. 注文の確定のときの、Terms of Service と Refund Policy への同意（0 ドルでもこの確認が出る）

## 手順

1. **ログインの確認**。`https://xsci.com/submit` を開き、上のメニューに「Dashboard」が出ていればログイン済み。「Log in」が出ていれば、木原さんにログインを頼む。
   - ORCID の認可画面で「Invalid authorization code」のエラーが出たら、XSci のログイン画面からやり直し、「Authorize access」を 1 回だけ押して待つ。
   - 初回はメールアドレスの登録と確認を求められる（登録済み）。
2. **原稿の添付**。隠れているファイル入力（1 つ目）に英語版の PDF を入れる。ブラウザの拡張からの添付は 1 回 10 MB まで。超えるファイルは木原さんに画面へドラッグしてもらう。
3. **補足資料の添付**（方針により、今は付けない。以下は付ける場合の手順）。「Add supplementary materials」を開くと、ファイル入力が 2 つ増える（LaTeX ソース用、データ・コード・図用）。Zenodo に公開済みの zip と同じものを入れる。
4. **種類と査読の選択**。「Publish as Preprint」のまま、「Select all AI reviews」にチェックを入れる。3 種とも「Public / Free」になり、合計が 0 ドルであることを確かめる。人間の査読は付けない。
5. **「Publish as Preprint」を押す**。この時点では公開されず、入力の画面が出る。
6. **入力**。
   - Also available on：種類を「Other (DOI)」にして、Zenodo の Concept DOI を入れる。「Sync」は押さない（題や要旨を外から上書きする）。種類は arXiv・bioRxiv・medRxiv・SSRN・DOI だけで、Hexagon の番号を入れる欄は無い。
   - Title：論文の題。
   - Research Field(s)：3 つまで。検索して選ぶ（今回は Pure Mathematics と Mathematical Physics）。
   - Target journals / conferences：空欄。
   - Abstract：論文の要旨の全文。`$…$` の数式はそのまま描画される。長文は、欄にフォーカスを置いてから貼り付けのイベントで入れると速い。公開ページでは段落の切れ目が詰まって表示される。
   - Keywords：`;` 区切り。
   - GitHub / Official Website：公開リポジトリの URL。
   - Authors：氏名を入れ、「This is me」を選ぶ。メール欄は空欄でよい。
   - Declaration of AI use：「AI was used」を選び、論文の Provenance statement と同じ内容を書く（何を使い、どの部分に使ったか）。
7. **入力した内容と同意 3 項目の文面を木原さんに見せ、了解を得る**。
8. 同意 3 項目にチェックを入れ、「Publish as Preprint」を押す。注文の確認画面（Checkout）に移る。
9. 「Pay $0 with Balance」を押すと、利用規約と返金規定への同意の確認が出る。**ここでもう一度木原さんの了解を得る**。チェックを入れて「Agree and Continue」を押すと公開される。
10. **公開の確認**。論文のページ（`https://xsci.com/manuscript/<id>`）で、DOI、題、著者、「Also available on」の Zenodo の DOI、分野を確かめる。「Order placed. … started.」の表示で AI 査読 3 種が始まったことを確かめる。
11. **記録**。その論文のリリースノートに、XSci の DOI、ページの URL、公開日、出したファイル、申告の内容、査読の条件を追記する。

## 査読報告

- 報告は数分〜数時間で届く。公開から 48 時間は論文のページに出ず、そのあと論文と一緒に公開される。
- あとから非公開にするには、割引分（3 種で計 39 ドル）を払う必要がある。
- 著者は、どの査読にも無料で公開の返答を書ける。
- 「AI-reviewed」の表示は、査読のあとに改訂版を出したときにだけ付く。AI 査読は何も認証しない、と規約に明記されている。

## 2 回目以降で分かったこと（2026-12-17）

- 同じ版の Submission Agreement・AI and Data Usage Disclosure・Copyright & Licensing Policy に同意済みの場合、入力の画面には「You accepted … on <日付>」と表示され、チェックは「自分は著者である」の 1 つだけになる。注文確定のときの利用規約と返金規定の確認も出ない。規約の版が変わると、また同意を求められる。
- 要旨に md の太字記号（`**`）を残すと、そのまま表示される。貼る前に外す。
- 2 本目：『基点として使える初期値』、DOI `10.66977/xsci.2612.001h`、https://xsci.com/manuscript/ce51aa47-4095-4c26-b56b-55e7ae660d88
- 3 本目：『全ての状態に毎歩シードを入れ続ける数値実験』、DOI `10.66977/xsci.2612.001i`、https://xsci.com/manuscript/5ba991f4-442a-4beb-9ed7-93f398c9a3b9
- 4 本目：『種なしの状態にある局在した倍音構造とベース波』、DOI `10.66977/xsci.2612.001j`、https://xsci.com/manuscript/abd0cfb6-b0c2-4ff9-9890-0f4ae5ae5085 （2026-12-21）
- 新しい版を上げた直後は「Add to v<n>」（査読の注文）が押せない。ページを読み込み直すと押せるようになる（2026-12-21）。
- 入力の画面に「Preprint license」の欄が増えたが、表示は「Authors retain copyright」だけで選ぶものは無い（2026-12-21）。
- 10 MB を超える PDF はブラウザ拡張から添付できない（3 本目は 11.3 MB）。木原さんに投稿画面へドラッグしてもらい、添付の表示を確かめてから残りを進める。
- 識別子の種類を選んだ直後など、入力欄にフォーカスが無い状態で文字を送ると、空白キーで画面が送られるだけで入力されない。欄をクリックしてから打つ。

## 新しい版の上げ方（2026-12-17、『基点として使える初期値』の v2）

先に Zenodo で新しい版を公開してから行う。

1. 原稿のページ（`https://xsci.com/manuscript/<id>`）の右の「Upload New Version」を押す。ダイアログが開く。
2. PDF を入れる（10 MB 以下なら file_upload で入る）。「Changes Summary」は 500 字まで。Zenodo の Version DOI と変更の要約を書く。
3. 「Declaration of AI use」は版ごとに書き直す（必須）。「AI was used」を選ぶと欄が出る。v1 の文に、その版で AI を使った分を足す。
4. 「Upload Version」を押すと、その場で v2 が公開される。規約への同意や費用の表示は出ない。DOI は同じ。v1 と v1 の査読報告は「On version 1」のタブに残る。
5. 題と要旨は自動では変わらない。「Abstract」の右の鉛筆から直す。エディタは `$...$` を打つとその場で数式に変わる。段落は Return で分ける。全選択（cmd+a）して消してから、段落ごとに打つ。保存は下の「Save」。
6. 査読は版ごと。「Review Reports」の「Add to v2」→「AI review of v2」で注文の画面（`/submit?manuscriptId=…`）に移る。「Select all AI reviews」で 3 種を公開にすると 0 ドル。「Add review services」を押すと確認のダイアログが出る。Submission Agreement などは最初の投稿のときの同意が有効で、チェックは「自分は著者」の 1 つだけ。「Continue to payment」→「Pay $0 with Balance」で注文が入り、原稿のページに戻る（カードの入力は出ない）。注文は木原さんの了解を得てから行う。

補足（2026-12-21、『基点として使える初期値』と『毎歩シード』の v3）：

- 査読の注文のボタンは、画面の表示は「Add to v3」だが、要素の名前は「Order a review of v3」である。要素を探すときは後者で探す。
- 「Upload New Version」のダイアログは、Changes Summary と申告を先に入力したまま開いておける。10 MB を超える PDF は、その状態で木原さんにドラッグしてもらえば、入力した文は残る。
- 要旨のエディタには箇条書きの自動変換が無い。「1. 」で始まる段落を打っても番号つきの段落のまま入る。
- 版を上げた後は、原稿のページを読み込み直してから要旨の編集と査読の注文を行う。

補足（2026-12-17、『引き込みが要求する対称性』の v2）：ダイアログの下に「Reuse supplementary files from previous version」のチェックがある（初めは外れている）。外したまま上げると、v2 には補足資料が付かない（v1 の補足資料は v1 に残る）。zip を付けない方針なので外したままにする。Changes Summary の字数は欄の右下に出る。

## 最初の投稿の記録

- 論文：Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions
- XSci の DOI：`10.66977/xsci.2612.001g`
- ページ：https://xsci.com/manuscript/d7329e35-072e-4597-8147-be0a35801e42
- 出したファイル：`hexagon_tri_specific_initial_data_en_20261202.pdf`、`hexagon_submission_en_20261202.zip`、`figures_and_programs_hexagon_20261202.zip`
- 詳細：`次元の生成構造/RELEASE_NOTES_triangle_loop_hexagon_symmetry_required_by_attraction_v1.md` の「XSci で公開し、AI 査読を依頼」の節

補足（2026-12-21、3 論文の版上げ）：

- 要旨の一部だけを足すときは、全文を打ち直さなくてよい。エディタを開き、足す位置のテキストノードにカーソルを置いてから（ページの中でスクリプトから選択範囲を設定する）、足す文だけを打つ。数式の直後に足すときは、数式の次のテキストノードの先頭にカーソルを置く。保存の後は読み込み直して、足した文が出ていることを確かめる。
- 各版の AI 利用の申告は、原稿のページの「Versions」の各版の下に全文が出ている。次の版の申告は、そこから前の版の文を読んで書く。
- 「Upload Version」を押した直後の画面には新しい版が出ないことがある。読み込み直して「Download v<n> (PDF)」のボタンで確かめる。

補足（2026-12-22、『Tri の反復とテンソル模型』の v2）：題は「Edit details」（Paper Info）には無く、要旨の鉛筆で開く編集画面の上の「Title」欄で直せる。題と要旨は同じ「Save」で保存される。要旨の段落を `$...$` 入りで打つと、全ての数式がその場で変換された（保存前に、エディタの中に `$` が残っていないことをスクリプトで確かめた）。

補足（2026-12-28、『三角形ループ積の数値実験』の最初の投稿）：

- キーを 1 字ずつ打つ入力は字が落ちることがある（題・申告・要旨で起きた）。React の入力欄は、ページの中のスクリプトで欄の値を設定して `input` と `change` の通知を送る。要旨のエディタは、クリック → 全選択 → 削除で空にしてから、段落を空行（`\n\n`）で区切った文を貼り付けの通知で入れる（`\n` 1 つだと 1 段落になる）。どちらも、入れた後に欄の値が意図した文と等しいことをスクリプトで確かめる。
- 要旨の照合は、数式の要素（`data-latex`）を `$…$` に戻してから比べる。数式の表示の文字をそのまま数えると長さが合わない。
- 分野の欄は、名前を打って出た候補を押す。打った字が落ちても候補で選ぶので害は無い。
- 記録：DOI `10.66977/xsci.2612.001t`、https://xsci.com/manuscript/d831367b-7a69-46a9-96bb-a3df65f7446b 。詳細は `次元の生成構造/RELEASE_NOTES_triangle_loop_numerical_experiments_exactness_and_development_v1.md` の「XSci で公開し、AI 査読を依頼」の節。

補足（2026-12-28、『思考実験：一般相対性理論と標準理論はなぜ近傍平坦では極めて高精度で、なぜ統合できないのか』の最初の投稿）：

- 入力の画面の欄は、プレースホルダの文字で探せる（題「Manuscript title」、キーワード「e.g. "machine…」、GitHub「https://github.com/you/project」、著者「Author name」、Zenodo の DOI は `#preprint-meta-external-id-0`）。申告の欄は、「AI was used」を選んだ後に出る textarea。
- 番号つきの段落（「1. 」で始まる）を含む 8 段落の要旨も、空行区切りの貼り付けで 8 段落のまま入った。
- ページの中のスクリプトの戻り値にラジオボタンの状態と欄の名前を並べて返したところ、拡張が戻り値を伏せた（「BLOCKED: Cookie/query string data」）。スクリプト自体は実行されている。戻り値を短い文字列にして取り直す。
- 記録：DOI `10.66977/xsci.2612.001u`、https://xsci.com/manuscript/e3b7b765-b2e6-4857-acb7-ed4e7bef0418 。詳細は `研究の道筋_note記事を新しい順に遡る_20261228/RELEASE_NOTES_thought_experiment_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified_v1.md` の「XSci で公開し、AI 査読を依頼」の節。

補足（2026-12-28、『三角形ループ積の数値実験』の v2）：AI 査読の報告は、原稿のページの各報告のタブを押してからページの本文を読む（ページの中のスクリプトで本文を返すと、拡張が戻り値を伏せることがある）。v2 の Changes Summary は上限 500 字。版を上げて読み込み直した後、「Order a review of v2」→「AI review of v2」→「Select all AI reviews」→「Add review services」→ 著者のチェック →「Continue to payment」→「Pay $0 with Balance」で、3 種とも 0 ドルで注文できた。記録は `次元の生成構造/RELEASE_NOTES_triangle_loop_numerical_experiments_exactness_and_development_v1.md` の「v1.1」の節。
