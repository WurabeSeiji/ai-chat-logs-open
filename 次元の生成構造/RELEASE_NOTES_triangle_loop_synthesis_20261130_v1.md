# リリースノート：三次元正方配列の三角形ループ積による統一構造の総括と既存 18 論文の自己再査読（第 2 次総括論文 v1）

- **公開日**：2026-11-30
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/24667654
- **Concept DOI（全版共通）**：`10.5281/zenodo.24667653`（https://doi.org/10.5281/zenodo.24667653）
- **Version DOI（v1）**：`10.5281/zenodo.24667654`（https://doi.org/10.5281/zenodo.24667654）
- **note 記事（日本語・A0 パネル解説付き）**：https://note.com/kiharanoriaki/n/nb81f2f2963eb
- **note 記事（英語・A0 パネル解説付き）**：https://note.com/kiharanoriaki/n/n1bd14df58df2
- **Facebook 投稿（日本語）**：https://www.facebook.com/kihara.noriaki/posts/pfbid02katf8YWBExLCdxQJs8Yi8mW9wu3w792iYcTLy5Nn8DbVnsS2VyqMQ64m6SpwMkJJl
- **Facebook 投稿（英語）**：https://www.facebook.com/kihara.noriaki/posts/pfbid0JmBgpNy71mAXjLyJAAocBPazZoC33nvwWVHeWMBQRM6Vo1QFAk3QiraRboR2mLn8l
- **X 投稿（日本語）**：https://x.com/NoriakiKihara/status/2127252950276067442
- **X 投稿（英語）**：https://x.com/NoriakiKihara/status/2127253841876033945
- **接続する先行論文**：
  - 第 1〜第 7 速報 [S1–S7]：`10.5281/zenodo.24614040`〜`24621787`
  - Part I〜Part XI [P1–P11]：`10.5281/zenodo.24622200`〜`24640678`

## 概要

三角形ループ積シリーズ（第 1〜第 7 速報および Part I〜Part XI、全 18 論文）の全体像を現時点で分かった範囲で再構成し、既存の 18 論文は思考の履歴として改変せず残したまま、新基準点として公開する**第 2 次総括論文＋補遺 18 論文自己再査読**である。

1. **4 段階の資格表示による厳密な仕分け**：すべての主張を【既知】【確立】【仮説・検証待ち】【取り下げ・本質的困難】の 4 段階に明示的に分類した。
2. **第 I 部（確立骨格）**：実数 3 階テンソルの三角形ループ積 $\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}$ による「状態＝作用」の実現、10 リー代数（全 5 例外リー群 $G_2, F_4, E_6, E_7, 248\text{D } E_8$ を含む）の $\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$ 厳密結晶定理、$E_8$ 選択的自発対称性破れ（普遍スペクトル $[7/5, 14/15, 0, 0, 0]$）、完全真空 $H = O_8 \otimes M_8$ の固定曲率半径 $R_0 = 1.592072$ 内蔵、無パラメータ三重拘束交差窓 $\kappa_q \in [0.6400, 0.6415]$、および純ゲージ部分の $11/3 \cdot C_2(\mathrm{adj})$ 比 $3:2:0$ との一致を整理した。
3. **第 II 部（新視点・仮説・検証待ち）**：標準模型・重力・宇宙論・観測問題自己解決・$\mathrm{AdS}_5 / \mathrm{dS}_4$ 的読出し・シンプレックス 2 部構造の仮説構図を、未検証の境界（例：4 クラス歪みにおける $HP^2$ 単独寄与の切り分け未実施等）を明記して整理した。
4. **第 III 部（明示的な取り下げと本質的困難）**：Part III 等の「$(x,y,z,t)$ 読出しが閉じた」という主張および外側 $O_8$ の空間サイト読みを正式に取り下げ、発展問題と自己無撞着光円錐逆問題の断絶・先行研究（Stoica 2016, Bombelli et al. 1987, Boundary Light Observation Sets 2019）での定説不在・部分投射と外部観測者基準の喪失・局所位相空間の多様性の 4 つの本質的困難を明記した。
5. **補遺 A・B**：既存 18 論文すべての逐次自己再査読（確立項目／仮説項目／取り下げ・訂正項目）と対照台帳、および今後の最優先 3 課題（$\beta$ 係数のフェルミオン・ヒッグス寄与比較、$\mu$ 定義の宣言、ヤコビアン全スペクトルの分類）を収録した。

## 公開ファイル（全 7 点、Zenodo 登録済み）

作業ディレクトリ：`次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`

- `三次元正方配列の三角形ループ積による統一構造の総括と18論文自己再査読_20261130.pdf`（日本語版、17 ページ、2 図付き）
- `triangle_loop_synthesis_and_18paper_self_review_20261130_en.pdf`（英語版、15 ページ、2 図付き）
- `三次元正方配列の三角形ループ積による統一構造の総括と18論文自己再査読_20261130.tex` / `.md`
- `triangle_loop_synthesis_and_18paper_self_review_20261130_en.tex` / `.md`
- `figures_and_programs_summary_20261130.zip`（作図・TeX 生成・検証スクリプト、結果テキスト、日英図 4 枚、自己再査読メモ）
- リポジトリ付随：`plot_summary_review_figures_v0.py`、`build_tex_summary_20261130.py`、`SHA256SUMS_summary_20261130`、`自己再査読メモ_ゲージ誤読と時空読出し再点検_20261129.md`、`ポスター_三角形ループ積の過冷却相転移とE8厳密結晶_A0縦_20261130_ja.pdf` / `poster_triangle_loop_supercooling_e8_crystal_A0_20261130_en.pdf`、`note_triangle_loop_poster_synthesis_ja_20261130.md` / `note_triangle_loop_poster_synthesis_en_20261130.md`
