# リリースノート：三次元正方配列の三角形ループ積（$N = 64$）の安定背景に外から状態を 1 つ追加する観察実験（v1.0、観察論文 3 部作 第 1 報）

- **公開日**：2026-12-07
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/24932091（v1.0）
- **Concept DOI（全版共通）**：`10.5281/zenodo.24932090`（https://doi.org/10.5281/zenodo.24932090）
- **Version DOI（v1.0）**：`10.5281/zenodo.24932091`（https://doi.org/10.5281/zenodo.24932091）
- **note 記事（日本語版）**：https://note.com/kiharanoriaki/n/n93e793e9bc2b （原稿：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/note_paper1_single_state_addition_ja_v1.md`）
- **note 記事（英語版）**：https://note.com/kiharanoriaki/n/na5e567034fc4 （原稿：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/note_paper1_single_state_addition_en_v1.md`）
- **Facebook 投稿（日本語版）**：https://www.facebook.com/kihara.noriaki/posts/pfbid02DwW2LUb8RZVPgQzSQVPuGxomMsNPhvVr4GVULZUNridSwjynHiX6W3UHRmkWaXVel （原稿：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/fb_message_paper1_single_state_addition_ja.md`）
- **Facebook 投稿（英語版）**：https://www.facebook.com/kihara.noriaki/posts/pfbid0tv9jrvW571wZ7mXL3LARMxCoarjWS79pCJXVuvkjKWxtq5wh6NeweAeqphwn32MUl （原稿：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/fb_message_paper1_single_state_addition_en.md`）
- **X 投稿（日本語版）**：https://x.com/NoriakiKihara/status/2129938554872910107 （原稿：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/x_message_paper1_single_state_addition_ja.md`）
- **X 投稿（英語版）**：https://x.com/NoriakiKihara/status/2129939046696997196 （原稿：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/x_message_paper1_single_state_addition_en.md`）
- **英語題**：Observation Experiment of Adding One State from Outside to a Stable Background of the 3D Cubic Triangle-Loop Product ($N = 64$)
- **関連する先行論文**：
  - 訂正総括論文 [Err]（本稿はその直接の続編）：`10.5281/zenodo.24886184`
  - 『観測者の分解能はゲージである』[Res]（整合する考え方として参照）：`10.5281/zenodo.24097612`

## 概要

訂正総括 [Err] と同じ、毎歩ノルム正規化を廃止した無制限指数多倍長エンジン（`bigexp_v0_1`）で、$N = 64$ の安定した背景状態 $H$ に外から状態を 1 つ追加し、その応答と動きを追跡した観察実験。追加の仕方は 4 系列 65 通りで、各条件を 256 ビットと 512 ビットで走らせた（130 本）。ほかに系列 1C の 5 条件を $\tau = 4{,}000$ まで 2 精度で走らせた（10 本）。追加した状態の位相は、同じ歩の背景に対して読んだ（中心位相、式 (14)）。

1. **壊れない**：追加の振幅 $\varepsilon \le 0.72$ で背景は壊れず、$\|\mathrm{Tri}(\hat T)\| = 0.046874984236$（$3/64$ に 6 桁まで近い値）を保った。$0.72$ と $0.73$ の間で、背景は不連続に別の状態へ移った（`dom` $768 \to 256$、$\|\mathrm{Tri}(\hat T)\|$ は $1/16$ に 6 桁まで近い値、$R/t = \sqrt 3$ に 15 桁一致）。非零成分数 `nz` は 768 のまま。
2. **外側の位置の半分に広がる**：追加した $H_4$ は 1 歩で外側の位置 64 か所のうち 32 か所に広がった。「半球」と読むかは【解釈】。
3. **中心位相の次元**：$s_m$ の軌道は主に 1 枚の平面にあり、ほかに小さな 2 方向がある（実 4 次元を超えない）。$S^1$ か $S^3$ かは $N = 64$ では決まらない【未確定】。
4. **中心位相は虚部の向きによって、等速でなく動く**（緩和）。
5. **折り返しに見える動きと巻数**：背景に対して読むと 1 歩の変化は全 13 条件で最大 $16.6^\circ$（基準条件で $4.32^\circ$）で、巻数は一意に読める。[N2] の「$\tau = 280$ の折り返し」は背景の 2 辺の比の極小、「$\tau = 340$ の $45^\circ$ ロック」は精度で決まる出来事だった。

結果はすべて $N = 64$ のもので、広い範囲で平らと見なせる分解能には届いていない。$N = 512$ 程度の実験は課題とした。

## 公開ファイル（全 7 点、Zenodo 登録）

論文フォルダ：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/`

- `論文1_三角形ループ積N64の安定背景に外から状態を1つ追加する観察_20261207.pdf` / `.md` / `.tex`（日本語版、図 23 枚）
- `paper1_triangle_loop_n64_adding_one_state_to_stable_background_20261207_en.pdf` / `.md` / `.tex`（英語版、図 23 枚）
- `unified_engine_v2/bigexp_v0_1/programs_data_figures_paper1_20261207.zip`（C++/GMP エンジンのソース、測定・再現テスト・読出し・作図・組版のプログラム、走行データ、図 23 枚の日英版と図ごとの数値）

## 公開前の確認

- 日本語版と英語版を全文で 1 行ずつ対照した（節・数式・数値・札・注意書き・引用）。
- 英語版の図は、作図スクリプト本体（論文の表 15-1 の sha256 `673886cfc6ca2fbc`、変更なし）を呼び、図中の文字だけを対訳表で置き換えて作った（`plot_paper1_figures_en_20261207.py`）。データと配置は日本語版と同じ。
- 公開する zip だけを空のフォルダに展開し、論文 15.2 節の手順（エンジンのビルド、走行と測定、再現テスト、追加の読出し、作図）を通しで走らせ、結果を元の出力と照合した。
