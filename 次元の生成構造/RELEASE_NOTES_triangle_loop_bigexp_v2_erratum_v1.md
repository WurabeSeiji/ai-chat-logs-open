# リリースノート：三次元正方配列の三角形ループ積における毎歩ノルム正規化廃止・無制限指数多倍長エンジンによる再検証と既存 33 論文の訂正総括（v1.0）

- **公開日**：2026-12-06
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/24886184（v1.0）
- **Concept DOI（全版共通）**：`10.5281/zenodo.24886183`（https://doi.org/10.5281/zenodo.24886183）
- **Version DOI（v1.0）**：`10.5281/zenodo.24886184`（https://doi.org/10.5281/zenodo.24886184）
- **Zenn 記事**：`articles/triangle-loop-bigexp-v2-reverification-and-33paper-erratum.md`
- **note 追記記事**：
  - 日本語版：https://note.com/kiharanoriaki/n/nfb9099bf9f48
  - 英語版：https://note.com/kiharanoriaki/n/ncd88139353ee
- **関連する先行論文**：
  - Hexagon 第 2 論文（v1.0/v1.1、本監査で【有効】確認）：`10.5281/zenodo.24734462`
  - 第 2 次総括論文（18 論文自己再査読）：`10.5281/zenodo.24667653`
  - 速報 K（本監査で【キャンセル】判定）：`10.5281/zenodo.24784349`

## 概要

2026-11-28〜12-03 に作成・公開した三角形ループ積シリーズ 33 論文を対象に、毎歩のフロベニウスノルム除算と IEEE 754 倍精度を廃止し、無制限整数指数（GMP `mpf_t` 仮数＋`mpz_t` 指数）・2 の冪スケーリング・256 bit / 512 bit の 2 精度照合を備えた単一エンジン（`bigexp_v0_1`）で主要実験を再検証した。

1. **計算エイリアス 8 類型の特定**：Part 6 [SC-5b] の $\mathrm{purity}=0.25, S=0$（真は $S=2\sqrt{2}, \mathrm{purity}=1$ 維持）、速報 K Case 2 の未解凍（20,000 歩）、$O_8$ 実数 448 欠陥の 336:112 分岐、Part 8 $\kappa=0.763$ 丸め床、Part 9 フル 64D カオス飽和、54D/114D 分岐近傍 2 精度吸引域分岐を実証。
2. **既存 33 論文の仕分け**：【有効】9 本（第 3・6・7 速報、Part 7、速報 B・C・F・G、Hexagon 第 2 論文）、【要修正】19 本、【キャンセル（一旦撤回）】5 本（Part 2, Part 3, Part 5, Part 6, 速報 K）。
3. **今後の課題**：毎歩のノルム正規化によって捨てられていた項（累積指数 $E(\tau)$ および抑制セクター内部構造）の精査は本稿の範囲外とし、別途今後の論文で扱う。

## 公開ファイル（全 7 点、Zenodo 登録済み）

作業ディレクトリ：`次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/`

- `reports/三次元正方配列の三角形ループ積における毎歩ノルム正規化廃止・無制限指数多倍長エンジンによる再検証と既存33論文の訂正総括_20261206.pdf` / `.md` / `.tex`（日本語版、6 図付き）
- `reports/triangle_loop_bigexp_v2_reverification_and_33paper_erratum_20261206_en.pdf` / `.md` / `.tex`（英語版、6 図付き）
- `figures_and_engine_v2_erratum_20261206.zip`（JA/EN × SVG/PNG 全 24 図・C++/GMP エンジン・図化/ビルドスクリプト・33 論文監査台帳）
