# Claude Code 引き継ぎメモ（2026-12-02 午後時点）

新しいセッションの Claude Code は、まずこのファイルと記憶（MEMORY.md）を読むこと。作業フォルダはこのファイルと同じ `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`。応答は日本語で。

## 1. 今日やったこと（Hexagon 論文）

Antigravity の Hexagon 投稿計画と草稿を引き継ぎ、英語版を基準（日本語版は翻訳）とする論文を完成させ、公開した。

- **題**：Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions（日本語版：引き込みが要求する対称性：三角形ループのテンソル写像の鞍型特異点と、リー代数・黄金数体・八元数の必然的な接続）
- **原稿**：`hexagon_tri_specific_initial_data_{en,ja}_20261202.{md,tex,pdf}`（ビルドは `build_tex_hexagon_20261202.py en|ja`、付録 D は `make_hexagon_appendix_v0.py`、図は `plot_hexagon_figures_v0.py`）
- **主張（木原さんの指示で冒頭に言い切る）**：極めて対称性の高い初期状態に極めて僅かな破れがある場合の引き込みの条件が、結果として特定の対称性を要求する。標準理論が要請する対称性は、引き込みの条件を満たす対称性の一つに含まれる（su(5) ⊃ su(3)⊕su(2)⊕u(1)）。それだけが選ばれるのか、その結果の世界が我々の時空なのかは今後の課題。さらに、リー代数の表現論・黄金数体 Q(√5) の算術・八元数と G2 が特異点で必然的に接続される。
- **中心の結果**：命題 11.1（Schur）。54 次元の結晶は、su(5) のもとで残る乗数 33/16 の 8 本（su(3) の随伴）が、複製の対称性が R³ に既約なとき、かつそのときに限りすべて消え、0<κ<16/29 で局所的に引き込む。A4・SO(3)・U(3) は足り、S3 は足りない（実験 10b(e)）。
- **独立監査を繰り返した**。事実の誤り（例：「su(5)+su(3)+u(1) が必要」は誤りで A4 でも足りる、θ* の 2 区間は包含でなく重なり、10.3 節は部分的な固有値計算）はすべて直した。

## 2. 公開したもの

| 場所 | 識別子 | 中身 |
| :--- | :--- | :--- |
| Zenodo v1.0 | Version DOI 10.5281/zenodo.24734462 | 日英 md/tex/pdf、図とプログラムの ZIP（96 ファイル）、Hexagon 投稿用 ZIP |
| Zenodo v1.1（最新） | Version DOI 10.5281/zenodo.24735447 | v1.0 ＋ A0 パネル日英（`build_poster_hexagon_20261202.py`、`build_poster_hexagon_assets_20261202.py`） |
| Zenodo（全版共通） | Concept DOI 10.5281/zenodo.24734461 | — |
| Hexagon | hexagon:2612.00191（v1） | 英語版。**審査中**（2026-12-02 14:47 JST 受付）。公開後 https://hexagonmath.org/abs/2612.00191 |
| Zenn | `articles/symmetry-required-by-attraction-hexagon.md` | PDF リンクは /preview/ 形式 |
| note | 新記事なし。A〜F 総括の note（日 nfb9099bf9f48、英 ncd88139353ee）の冒頭に追記と訂正 3 点 | 日英とも公開ページ確認済み |

- 論文に印字した Version DOI は v1.0 のまま（木原さんの判断、案 A）。
- リリースノート：`../RELEASE_NOTES_triangle_loop_hexagon_symmetry_required_by_attraction_v1.md`（v1.1 の節あり）。A〜F 総括のリリースノートにも note 追記を記録。
- PAPERS は 80 番。`tools/gen_paper_index.py` を 2 か所直した（build_* フォルダを除外、poster／ポスターを論文 PDF の候補から除外）。

## 3. 未完了・待ちの作業

1. **Hexagon の審査結果待ち**。公開の通知が来たら：
   - https://hexagonmath.org/abs/2612.00191 を開いて表示（題・要旨・PDF・申告）を確かめる。
   - リリースノートに Hexagon の識別子とリンクを追記する。
   - `hexagon_submit_20261202.py` と `hexagon_submission_state_20261202.json`（鍵は入っていない）、`hexagon_preview_20261202.pdf`、`hexagon_preview_log_20261202.txt` の扱いを決めてコミットする（まだ未コミット）。
   - 論文一覧に Hexagon の識別子を載せるか木原さんに相談する。
2. **Hexagon の鍵（HEXAGON_TOKEN）**：会話の記録からは `~/scrub_chat_secrets.py --apply` で伏せ字にし、「0 ファイル、0 件」を確認済み（2026-12-02）。リポジトリと作業フォルダにも無い。
   - **鍵は取り消さない。~/.zshrc の `export HEXAGON_TOKEN=...` の行も消さない。** ~/.zshrc は木原さんの Mac の中だけにあり、Zenodo の鍵と同じ置き方で、次の Hexagon 投稿にもそのまま使う。作り直すのは有効期限が切れたときだけ。
   - 鍵が会話に貼られたら、そのセッションを閉じた後に `python3 ~/scrub_chat_secrets.py`（確認）→ `--apply`（置き換え）で伏せ字にする。
   - 鍵の中身は絶対に表示しない。使うときは `HEXAGON_TOKEN="$(zsh -ic 'printf %s "$HEXAGON_TOKEN"' 2>/dev/null)"` で読み込む。
3. **未コミット・未追跡**：`build_hexagon/`（ビルド中間、コミットしない）、`hexagon_triangle_loop_contraction_{en,ja}_20261201.md`（Antigravity の草稿、入れない指示）、Hexagon 投稿の記録類（上の 1）。

## 4. 手順のメモ（今回わかったこと）

- **Hexagon API**：`https://hexagonmath.org/api/v1`（OpenAPI 1.13.0-beta）。Python の urllib は Cloudflare に拒否される（Error 1010）ので curl で呼ぶ（`hexagon_submit_20261202.py` の `call()`）。手順は 下書き POST（Idempotency-Key）→ uploads（kind=source-archive）→ parts → complete → expand → entry-point → preview（GET で status=succeeded を待つ）→ PATCH（rightsConfirmed=true）→ commit。使用ツールは `{"provider","model","version"}`。新アカウントは 1 日 1 件。
- **Zenodo の版追加**：`POST /api/deposit/depositions/<id>/actions/newversion` → latest_draft にファイル追加 → メタデータ → publish（`zenodo_publish_hexagon_v1.1_20261202.py`）。公開後は全ファイルの md5 を API で照合する。
- **論文一覧の生成**（`tools/gen_paper_index.py`）は数分かかる。裏で 1 回だけ走らせ、PDF リンクの行き先まで確かめる。
- **note の PDF リンク**：基本は直接ダウンロード（/files/）。アプリ内ブラウザでは開けないことがあり、今回の Zenn と note 追記は /preview/ 形式のまま（戻すとキャッシュが表示されるため）。
- **A0 パネル**：日英で文章量が違うので、フォント・図の大きさ・枠の配置を言語ごとに調整した。4 節（三つの体系の接続）は数学者向けに数式を大きく、右段の主役にしている。

## 5. 今後の研究の論点（論文 11.6・11.7・第 13 節）

- su(5) そのものが必要か（複製の対称性だけを課した部分空間は未計算）。
- 計算した以外の複製の対称性、見つけた対称性だけが選ばれるか、その結果が我々の時空か。
- 54 次元の結晶の鞍の指数（両側とも 120 本以上、数えきれていない）、他の結合、系の中で決まる κ、(5,3) より先のフィボナッチの谷の力学。
- 乗数の公式 μ_R = 3 − C₂/h∨ の一般証明。
