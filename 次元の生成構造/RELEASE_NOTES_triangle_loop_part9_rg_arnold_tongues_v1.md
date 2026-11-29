# リリースノート：三次元正方配列の三角形ループ積におけるゲージ構造定数の厳密結晶定理、アーノルドの舌（$m/n$ ロック窓）、および RG 走行の中間検証（Part IX v1）

- **公開日**：2026-11-29
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/24639627
- **Concept DOI（全版共通）**：`10.5281/zenodo.24639626`（https://doi.org/10.5281/zenodo.24639626）
- **Version DOI（v1）**：`10.5281/zenodo.24639627`（https://doi.org/10.5281/zenodo.24639627）
- **Zenn 記事**：`articles/triangle-loop-gauge-arnold-tongues-rg-part9.md`
- **接続する先行論文**：
  - Part I〜VII：`10.5281/zenodo.24622200`〜`24628776`
  - Part VIII（純粋 $SU(3)_C$ 多殻閉じ込め・$\kappa$ 相図・局所ファイバーロック）：`10.5281/zenodo.24638935`（v1: `24638936`）

## 概要

三角形ループ積シリーズ Part IX（中間発見論文）として、標準模型 3 ゲージ群の RG 走行と $m/n$ 有理ロック窓（アーノルドの舌）を乱数なしで検証した。

1. **$\mathrm{Tri}(f)$ 厳密結晶定理（RG-4）**：$\mathrm{Tri}(f_{SU(3)_C})=-\frac{3}{2}f_{SU(3)_C}$（誤差 `3.77e-16`）、$\mathrm{Tri}(f_{SU(2)_L})=-1 f_{SU(2)_L}$（誤差 `0.00e+00`）、$\mathrm{Tri}(f_{U(1)_Y})=0$（反遮蔽比 $3:2:0$）。
2. **$\kappa$ による可換／非可換の動的分離（RG-1）**：$U(1)$ は $\kappa < 5/6$ で厳密マージナル $\mu_1 = 1.00000$、非可換 $SU(3)_C, SU(2)_L$ は臨界窓で $\mu = 1.320 > 1$。
3. **純粋 $\mathrm{Tri}(T)+\kappa$ 内部でのアーノルドの舌初発見（SWEEP-2, 3）**：10D 厳密閉包（$\Delta\kappa=0.0005$, 601 点 × $\tau=2{,}000$）で Farey 列 $p = 23 \to 24\;(\kappa=5/8) \to 49 \to 25 \to 51 \to 26\;(52) \to 27 \to 28 \to 29 \to 31$ および $\kappa \in [0.760, 0.770]$ の周期 2 カラー転移窓を特定。
4. **フル 64D 鋭い共鳴窓と離散整数ラダー量子化（64D-1〜3, SWEEP-1）**：`SITE` ロック・$\tau=800$ で `p=25` 窓内（$\kappa=0.6395$）のみ $\|\mathrm{Tri}\|$ が 2.08 倍跳躍し、離散整数ラダー $n \in \{2,3,6\}$ と有理カシミール $\langle C_2\rangle \in \{2/3, 1, 8/3\}$ へ量子化ロック。非線形 $\mathrm{Tri}(f)$ 自己帰還 RG は $M_Z$ 値へ到達する一方、1 世代 64D 単体の上向き境界から「3 世代 $J_3(\mathbb{O})$／$E_8$ との二重拘束」の必要性を明示。

## 公開ファイル（全 7 点、Zenodo 登録済み）

作業ディレクトリ：`次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`

- `三次元正方配列の三角形ループ積におけるゲージ構造定数結晶とアーノルドの舌RG走行_Part9.pdf`（日本語版、2 図付き）
- `triangle_loop_gauge_arnold_tongues_rg_part9_en.pdf`（英語版、2 図付き）
- `三次元正方配列の三角形ループ積におけるゲージ構造定数結晶とアーノルドの舌RG走行_Part9.tex` / `.md`
- `triangle_loop_gauge_arnold_tongues_rg_part9_en.tex` / `.md`
- `figures_and_programs_part9.zip`（検証スクリプト 3 本・作図スクリプト・TeX 生成スクリプト・ログ・日英図 4 枚）
- リポジトリ付随：`build_tex_part9.py`、`SHA256SUMS_part9`
