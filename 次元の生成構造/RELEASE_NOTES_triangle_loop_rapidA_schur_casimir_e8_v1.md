# リリースノート：三次元正方配列の三角形ループ積におけるシュア・カシミール安定性定理と $E_8$ の直積分裂（速報 A v1）

- **公開日**：2026-11-30
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/24672928
- **Concept DOI（全版共通）**：`10.5281/zenodo.24672927`（https://doi.org/10.5281/zenodo.24672927）
- **Version DOI（v1）**：`10.5281/zenodo.24672928`（https://doi.org/10.5281/zenodo.24672928）
- **Zenn 記事**：`articles/triangle-loop-schur-casimir-e8-product-split.md`
- **同時公開**：速報 B（別の 3 次自己縮約との比較）`10.5281/zenodo.24672929`（v1: `24672930`）
- **接続する先行論文**：
  - 第 2 次総括論文：`10.5281/zenodo.24667653`（v1: `24667654`）
  - Part XI（248D $E_8$ 結晶・普遍固有値 $7/5$）：`10.5281/zenodo.24640678`（v1: `24640679`）

## 概要

第 2 次総括論文 §4 の 2（$E_8$ の選択的 SSB）と §8.2 課題 3（ヤコビアン全スペクトルの分類）に対する速報。

1. **シュア・カシミール安定性定理**：$\mathrm{Sym}^2(\mathfrak{g})$ の既約表現 $R$ に属する計量変形について、$D\mathrm{Tri}_f(\delta_S f)/\lambda_0 = (3 - C_2(R)/h^\vee)\,\delta_S f$。不安定条件は $C_2(R) < 2h^\vee$。$SU(2), SU(3), SO(8), E_8$ で誤差 $10^{-15}$ で検算。
2. **$E_8$ の直積分裂**：$\mathrm{Sym}^2(\mathbf{248}) = \mathbf{1} \oplus \mathbf{3875} \oplus \mathbf{27000}$ から乗数は $3, 7/5, 14/15$ のみ。全ての正則極大部分群で、単純な $SO(16), SU(9)$ は安定、積の $E_7 \times SU(2), E_6 \times SU(3), SU(5) \times SU(5)$（と $G_2 \times F_4$）だけが $7/5$ で不安定。Part XI の「3 世代選択的 SSB」を「積への分裂」に訂正。
3. **リッチ流との閾値の 2 倍差**：$E_8$ の左不変計量のリッチ流を 248 次元で直接線形化し、不安定条件 $C_2(R) < h^\vee$ を確認。$\mathbf{3875}$ はリッチ流では安定、Tri では不安定。

## 公開ファイル（全 7 点、Zenodo 登録済み）

作業ディレクトリ：`次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`

- `三次元正方配列の三角形ループ積におけるシュア・カシミール安定性定理とE8の直積分裂_速報A_20261130.pdf`（日本語版、2 図付き）
- `triangle_loop_schur_casimir_theorem_e8_product_splitting_rapidA_en.pdf`（英語版、2 図付き）
- 上記 2 本の `.tex` / `.md`
- `figures_and_programs_rapidA_20261130.zip`（検証スクリプト・作図・TeX 生成・ログ・日英図 4 枚・実験記録）
- リポジトリ付随：`build_tex_rapidAB.py`、`plot_rapidAB_figures_v0.py`、`zenodo_publish_rapidAB_20261130.py`、`SHA256SUMS_rapidA_20261130`
