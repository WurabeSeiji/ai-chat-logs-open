# Hexagon 投稿手順（Claude Code 用）

Hexagon（https://hexagonmath.org 、数理科学のプレプリントサーバー）に論文を投稿するときの手順と注意をまとめる。最初の投稿 hexagon:2612.00191（2026-12-02）で分かったことに基づく。

- 実例のスクリプト：`次元の生成構造/三次元正方配列の積と自己無撞着_20261127/hexagon_submit_20261202.py`（下書き作成からプレビューまで。状態は同じフォルダの `hexagon_submission_state_20261202.json` に保存する）
- API の仕様書：https://hexagonmath.org/api/v1/openapi.json （2026-12-02 時点で 1.13.0-beta）

## 1. 鍵（HEXAGON_TOKEN）

- 鍵は `~/.zshrc` の `export HEXAGON_TOKEN=...` に置いてある。**取り消さない。行も消さない。** 次の投稿にもそのまま使う。作り直すのは有効期限が切れたときだけ。
- 鍵の中身は絶対に表示しない。読み込むときは次のようにする。

  ```
  HEXAGON_TOKEN="$(zsh -ic 'printf %s "$HEXAGON_TOKEN"' 2>/dev/null)" python3 <投稿スクリプト> status
  ```

- 鍵を `curl` のコマンド行に書かない（実例のスクリプトはヘッダをファイルに書いて `-H @file` で渡している）。
- 鍵が会話に平文で貼られたときは、そのセッションを閉じた後に `python3 ~/scrub_chat_secrets.py`（確認）→ `python3 ~/scrub_chat_secrets.py --apply`（伏せ字に置き換え）→ もう一度確認して「0 ファイル、0 件」を確かめる。

## 2. 原稿の準備

- **英語版を投稿する**（英語版が基準、日本語版は翻訳で Zenodo にだけ置く）。
- 投稿するのは LaTeX のソース一式を入れた ZIP（tex と図）。手元で `pdflatex` 単体でエラー 0 になることを確かめてから ZIP にする。
- **参考文献は `\begin{thebibliography}` と `\bibitem{key}` の形にするか、`.bib` を ZIP に入れる。** Hexagon は tex から参考文献を自動で読み取り（読み取り方は `tex-bibitem` か `bibtex-entry`）、公開ページの References 欄を作る。pandoc で md から変換すると参考文献が `\begin{itemize}` の箇条書きになり、**References 欄が 0 件になる**（hexagon:2612.00191v1 はこれで 0 件になり、そのままにした）。本文の引用番号（[13]、[S] など）は変えずに、参考文献の節だけを書き換える。プレビューの段階では読み取り結果を確かめる窓口が無いので、tex の形で確認する。
- 文字数の上限：題 240 字、要旨 8000 字、著者コメント 2000 字。
- 要旨が 8000 字を超えたとき（v5、2026-12-21）：PDF の要旨は全文のままにし、欄に入れる文だけを投稿スクリプトの中で短くする（長い括弧書きを短い書き方に置き換える、案内の文を短くする）。超過は `prepare` の段階で API がエラーで返すので、字数を数えてから送る。

## 3. メタデータ（SubmissionMetadata）

hexagon:2612.00191 で使った値を例として挙げる（`hexagon_submit_20261202.py` の `metadata()`）。

| 項目 | 例・注意 |
| :--- | :--- |
| title / abstract | 英語版 md の題と Abstract の節から取る |
| comments | Zenodo の Concept DOI と、投稿した版の Version DOI、ページ数 |
| subject / crossListSubjects | 主分野は 1 つ（例 math.DS）、ほかはクロスリスト。一覧は `GET /api/v1/subjects` |
| mscCodes | `GET /api/v1/msc` で確かめる |
| tags | 公開後も `POST /api/v1/works/{id}/tags` で直せる |
| authorshipMode | `no-human-author-claimed`（AI を著者に挙げない） |
| authors | 木原 範昭、ORCID `0009-0004-6753-4020`、所属 WF System Co., Ltd. |
| aiSystems | `{"provider","model","version"}` の形。Claude、Antigravity（Gemini）、Python |
| humanUnderstanding | 本人に確かめる（2612.00191 は `some`、約 30%） |
| provenance | 英語版 md の Provenance statement の節から取る |
| correctnessConfirmed / communityInterestConfirmed / citationsConfirmed | すべて true が必須 |
| license | `CC BY 4.0` |
| rightsConfirmed | 下書きの間は false、確定の前に true にする |

## 4. API の手順

基点は `https://hexagonmath.org/api/v1`。**Python の urllib は Cloudflare に拒否される（Error 1010）ので curl で呼ぶ。**

1. 下書きを作る：`POST /submissions`（ヘッダ `Idempotency-Key` を付け、同じ値を状態ファイルに保存して再実行に備える）
2. ZIP のアップロードを作る：`POST /submissions/{draftId}/uploads`（`kind: "source-archive"`）
3. 分割して送る：`PUT /submissions/{draftId}/uploads/{uploadId}/parts/{n}`（大きさは返ってきた `partSizeBytes`）
4. 完了：`POST .../uploads/{uploadId}/complete`
5. 展開：`POST .../uploads/{uploadId}/expand`
6. 主の tex を指定：`POST .../uploads/{uploadId}/entry-point`
7. 静的な確認：`GET /submissions/{draftId}/preview/check`
8. プレビュー：`POST /submissions/{draftId}/preview` → `GET .../preview` で `succeeded` を待つ → `GET .../preview/log`（ログ）と `GET .../preview/pdf`（識別子の入らない PDF）を保存する
9. **木原さんにプレビュー PDF を確かめてもらう。**
10. `PATCH /submissions/{draftId}`（`rightsConfirmed: true` にしたメタデータ全体）
11. 確定：`POST /submissions/{draftId}/commit`（識別子が決まり、審査に回る）

- **新しいアカウントは 1 日 1 件まで。**
- 2612.00191 は 14:47 JST に受付、15:16 JST に公開された（約 30 分）。状態は `GET /submissions/{draftId}` の `status` で分かる（`published` になれば公開済み）。

## 5. 公開後の確認と記録

- 公開ページ：`https://hexagonmath.org/<識別子>`（`/abs/<識別子>` はここへ転送される）。PDF は `https://hexagonmath.org/pdf/<識別子>v1`。
- 確かめること：題、要旨（数式の描画）、分野、ライセンス、Provenance の申告、Tools、References の件数（API なら `GET /api/v1/works/<識別子>` の `bibliography`）。
- 公開 PDF とプレビュー PDF を `pdftotext` で比べる。2612.00191 では違いは表紙に識別子が印字されたことだけだった。
- リリースノートに識別子・URL・確かめた内容を追記する。
- 公開後に API で変えられるのは、タグ、arXiv の番号（`PUT .../arxiv-id`）、形式化へのリンク（`PUT .../formalizations`）だけ。題・要旨・参考文献・PDF を直すには新しい版を出す（`POST /submissions/{draftId}/revise` → 上げ直し → commit。新しい版も審査に回る）。
- Hexagon 側では DOI は付かない（Not assigned）。DOI は Zenodo 側のものを使う。

## 6. 新しい版の出し方（2026-12-17、hexagon:2612.00191 の v2）

スクリプトの例：`次元の生成構造/三次元正方配列の積と自己無撞着_20261127/hexagon_submit_v2_20261217.py`（prepare / status / commit）。

1. `POST /submissions/{公開済みの版の draftId}/revise` で訂正の下書きができる（応答は新しい `draftId`）。公開済みの版はそのまま残り、識別子は同じで、公開されたときに次の版番号が付く。
2. 訂正の下書きには前の版の ZIP とその中身が残っている。同じ名前で上げると 409（`A different file is already staged`、応答に `existingUploadId`）、別の名前で上げても 409（`Remove the individually staged source tree`）になる。`DELETE /submissions/{draftId}/uploads/{existingUploadId}` で下書きから外す（ZIP と展開された中身がまとめて外れる。仕様書には「ブラウザのセッションだけ」とあるが、API の鍵で通った）。
3. あとは最初の投稿と同じ（アップロード → complete → expand → entry-point → `PATCH` でメタデータ → preview）。`complete` が 500 を返すことがあり、もう一度送ると通った。
4. プレビューの状態は応答の `preview.status`（`queued` → `succeeded`）で見る。応答には `ready` という別の鍵があるので、文字列の探索で待つと早く抜けてしまう。
5. 著者コメント（`comments`）に、その版で直した点と Zenodo の Version DOI を書く（版ごとの変更の説明を入れる専用の欄は無い）。
6. 参考文献は `\bibitem` の形で入れる（`build_tex_hexagon_20261202.py` の `references_as_bibitems`）。
7. commit は木原さんの確認の後。新しい版も審査に回る。

