# Claude Code 引き継ぎメモ（2026-12-01 夕方時点）

新しいセッションの Claude Code は、まずこのファイルと記憶（MEMORY.md）を読むこと。作業フォルダはこのファイルと同じ `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`。

## 1. 役割分担

- **Antigravity（Gemini）**：Tri(T) シリーズの主任（11/27 から）。速報 F・A〜F 総括論文・ポスター・note/Facebook/X の原稿を作る。
- **Claude Code**：検算・精読・公開作業（Zenodo、英訳、TeX/PDF、zip、Zenn、リリースノート、PAPERS、docs、コミット）。木原さんは「公開は Claude Code の方が確実」と判断している。
- **claude.ai**：分析・新発見。Google ドライブに保存する（§6）。
- 木原さんは各 AI の文面を貼り付けて中継する。伝言は「Antigravity に渡す文面」をコードブロックで出す。

## 2. 今日公開したもの（すべて Zenodo、CC BY 4.0）

| 論文 | Concept DOI | Version DOI | PAPERS |
| :--- | :--- | :--- | :-: |
| 速報 D（E8 Λ³ 最大 7/5、単位元方向、κ 規約、G2 3 形式） | 24688105 | 24688106 | 75 |
| 速報 E（φ→八元数の τ^(-1/2) 収束、GL(N)×O(N)、鞍点性） | 24704977 | 24704978 | 76 |
| 速報 F（反ヤコビ 2 ブロック普遍定理、フィボナッチ平坦族） | 24704979 | 24704980 | 77 |
| A〜F 総括論文（純粋数学）＋ A0 ポスター日英 | 24706118 | 24706119 | 78 |

DOI はすべて `10.5281/zenodo.<番号>`。

- note（総括）：日本語 https://note.com/kiharanoriaki/n/nfb9099bf9f48 （13:45 公開、修正版に貼り直し済み・確認済み）、英語 https://note.com/kiharanoriaki/n/ncd88139353ee （14:01 公開）
- Facebook・X の日英投稿も公開済み（URL は `../RELEASE_NOTES_triangle_loop_synthesis_AF_20261201_v1.md`）。

## 3. 未完了・待ちの作業

1. **英語版 note の貼り直しの確認**：原稿 `note_triangle_loop_math_AF_synthesis_en_20261201.md` は修正済み（09838218）。木原さんが貼り直したら、ページを読み直して確認する（日本語版と同じ点検：英語 PDF だけ、Concept DOI、前回の note、作業メモなし）。
2. **Antigravity の方針の返事待ち**：claude.ai の発見（§5）について、次の候補 4 つのどれを優先するか主任に判断を依頼済み（17:02 送付）。①読み替えの記録・速報化、②216 変種をサンドイッチ型で分類、③c = 512/21 の Clifford 記号証明、④54 次元平坦結晶の安定性を su(8) 表現論で予言。
3. **note §5 の表現**（任意）：claude.ai の指摘「『解析的な証明で確かめられており』は数値で確定した項目も含む書き方」。直すかは木原さんの判断。
4. **claude.ai メモの外部文献**（Vogel、Deligne、Landsberg–Manivel、Harvey–Lawson）は書誌未確認。引用する前に原典を確認する。
5. **保留中**：笠–高柳（RT）実験は「公開しない記録」としてコミット済み（33b397b6）。Part XII 準備稿の扱いは木原さん未決定。

## 4. 技術的な結果の要点（速報 E・F・総括）

- **E**：八元数の周期 2 軌道の D(F²) 乗数は 25/9（×28、G2 で 2·7+14）、1（×210、うち 70 が GL(8)×O(8) 軌道）、1/9（×273）、0（×1）。V5 の中心多様体の 3 次係数 c = 512/21（80 桁）→ d ≈ (√42/32)τ^(-1/2)。G2 を破る揺らぎで ln(1/η)/ln(5/3) 滞在後、階数 1（実数 e000）へ落ちる。不安定 28 方向は非ゼロ 64 マスに重み 0（第 1 速報の自己修復と整合）。
- **Tri の対称性**：T → (X⊗Y⊗X^{-T})T（X∈GL、Y∈O）。Λ³ を保つのは X = cY のときだけ。
- **F**：T(x,y) = x f + y T_hVV が Tri で閉じ、比 r の 3 次方程式。λ>0 の条件は h∨r₀³ + I_V > 0（r₀ = 1−2C₂/h∨）、su(2) スピン 3/2・5/2 は反例。平坦条件 r = −I_V/h∨、λ_flat = (h∨+I_V)(h∨−I_V)/(2d_h I_V(I_V+3h∨))。SU(N)+k(N+N̄) で k²+Nk−(N²−1)=0 → フィボナッチ対（Gessel 1972）。
- **総括の点検で直した誤り**：カスケード表 4 段目は 210・3/2・3/2（54 ではない）、リッチ流の閾値 C₂<h∨ は速報 A の直接線形化の結果（Lauret の論文の結果ではない）、216 変種で 𝕆 を残すのは 10 変種（6 類、うち 3 は周期 1）。

## 5. claude.ai の発見（コミット 469f8823）

`Tri行列サンドイッチ表示とVogel普遍分解による速報A-F分析_Claude検討_20261201.md`、検算 `cmp_ops_sandwich_clifford_vogel_check_v0.py`（約 13 秒、再現確認済み）、図 `plot_sandwich_vogel_figures_v0.py`。

- **Tri(T)_j = Σ_p M_p M_j M_p**（M_j = T[:, j, :]）。三角形の辺 q, r はただの行列積、p は左右から挟む役。「三角形のループ」ではなく「自分で自分を挟む」演算。
- Hurwitz 選別は Clifford 関係だけから出る（cos = (n−2)/n）。リー代数結晶は QCD 色因子の恒等式。
- 速報 A・C のカスケード表は Vogel の普遍分解 μ = 1−2/h∨, 1+β/h∨, 1+γ/h∨ の系（Sp 系を除く全単純リー代数）。カスケードに特有ではない。
- 反ヤコビ平坦族は su(N+k) の切り詰め。フィボナッチ条件は黄金数のノルム 1 の方程式 N²−Nk−k² = 1。
- Claude Code の見立て【未確認】：M_p M_j M_p はジョルダン代数の 2 次表現 U_a(b) = aba（Part X の J₃(𝕆) との関係）、Σ_p M_p X M_p はクラウス表示に近い。物理の読み（自己相互作用だけの系か、内部で互いが読出しの相手か）は木原さんの判断事項。

## 6. 手順と場所

- **公開の手順**（D・E・F・総括で使った形）：DOI 予約（`zenodo_deposit_*.json`）→ 日本語 md に埋め込み → 英訳 md → `build_tex_<tag>_20261201.py`（pandoc + LuaLaTeX、図の数の assert あり）→ LaTeX ログの Overfull を 0 に、ページを画像にして目視 → zip・SHA256SUMS → `zenodo_publish_<tag>_20261201.py`（トークンは `~/.zshrc` の `ZENODO_TOKEN`）→ Zenn 記事 → リリースノート → `python3 tools/gen_paper_index.py`（PAPERS と docs を Zenodo から再生成。通信切れで落ちたら再実行）→ コミット・プッシュ。
- **バックアップ**：`/Users/kiharahanakira/GitHub/backup_googledrive.sh`（追加・更新のみ）。
- **Drive の作業フォルダの写し**：`/Users/kiharahanakira/Library/CloudStorage/GoogleDrive-kihara.noriaki@gmail.com/マイドライブ/OneDrive/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127`（`(日付)` 付きの同名フォルダは古いマウント。使わない）。claude.ai はここに保存する。Drive は GitHub と同期していない（バックアップの写し先）。新しいファイルはローカルに同期されるまで時間がかかるので、Drive コネクタ（search_files・download_file_content）で取り込む。
- **Antigravity の状態確認**：ログ `~/.gemini/antigravity/log/cli-*.log`、会話 `~/.gemini/antigravity/brain/532731e5-ed9e-40fb-9e66-9f6c1f3aba8e/.system_generated/logs/transcript.jsonl`（各行 JSON、step_index・status・error・input_tokens）。今日の停止は (a) Gemini 4 Hydrogen への切り替え（出力約 3,500 トークンで provider stop）、(b) 16:58〜17:00 のネットワーク不安定。会話は入力約 19 万トークンで遅いので、区切りで新しい会話を勧めている。
- **作図の環境**：Antigravity の図は `/usr/bin/python3`（Python 3.9、Matplotlib 3.9.4、qrcode あり）で作られている。図をバイト単位で再現するにはこれを使う。既定の python3（pyenv 3.11、Matplotlib 3.10）では数式の空白が少し違う。

## 7. 今日の失敗と対策（繰り返さないこと）

- **シェルの置き換えで記事が壊れた**：`cat > file <<EOF`（引用なし）で `$G_2$` などが変数として消えた（E の Zenn 記事をプッシュ後に修正）。数式を含む文面は Python（`r'''...'''`）か Write で書く。
- **PAPERS/docs は手で書いても生成スクリプトに上書きされる**。リリースノートの結び付けは `tools/gen_paper_index.py` で「Zenodo URL / Version DOI の行にその ID があるノート」を優先するよう修正済み（60b7e7db）。
- **Antigravity が再読み込み後に古い内容を書き戻すことがある**（note 日本語原稿が DOI 前の版に戻った）。コミット前に diff を見て、履歴の版と比べてから判断する。公開済みページも読み直して確かめる。
- **点検で見つかった種類**：本文の数値が保存していない一時計算由来、文献を本文で引用していない、図の点が実測でなく理論値、元の速報と表の値の食い違い、引用先が示していない結果の帰属。公開前の点検ではこれらを必ず見る。
- **note の決まり**：PDF 直リンクは同じ言語だけ、外へは Concept DOI、前回の記事は note のリンク、表・LaTeX 不可、太字の中に「」不可、全角約物の直後で太字を閉じない、作業用メモを残さない。
