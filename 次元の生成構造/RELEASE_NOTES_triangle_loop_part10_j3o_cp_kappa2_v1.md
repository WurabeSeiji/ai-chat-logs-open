# リリースノート：三次元正方配列の三角形ループ積における $J_3(\mathbb{O})$ 3 世代連成からの自発的 CP 破れ、PMNS/CKM 2 相分離、第 2 結合定数 $\kappa_2$ の概略値、および第 3 ロック機構の必要性（Part X v1）

- **公開日**：2026-11-29
- **著者**：木原 範昭（株式会社WFシステム、ORCID: `0009-0004-6753-4020`）
- **Zenodo URL**：https://zenodo.org/records/24640132
- **Concept DOI（全版共通）**：`10.5281/zenodo.24640131`（https://doi.org/10.5281/zenodo.24640131）
- **Version DOI（v1）**：`10.5281/zenodo.24640132`（https://doi.org/10.5281/zenodo.24640132）
- **Zenn 記事**：`articles/triangle-loop-j3o-cp-kappa2-part10.md`
- **接続する先行論文**：
  - Part I〜VII：`10.5281/zenodo.24622200`〜`24628776`
  - Part VIII（純粋 $SU(3)_C$ 多殻閉じ込め・$\kappa$ 相図・局所ファイバーロック）：`10.5281/zenodo.24638935`（v1: `24638936`）
  - Part IX（ゲージ構造定数厳密結晶・アーノルドの舌・RG 走行中間検証）：`10.5281/zenodo.24639626`（v1: `24639627`）

## 概要

三角形ループ積シリーズ Part X（第 3 手・中間発見論文）として、Part VII の 3 世代結晶 $J_{\mathrm{off}} \subset J_3(\mathbb{O})$（24D）へ電弱二重項摂動（アップ型 $\{e_4,e_5\}$ vs ダウン型 $\{e_6,e_7\}$）と 2 作用結合 $\kappa$ を連成させ、乱数なしで以下を検証した。

1. **純粋実 3 階テンソルからの自発的複素 CP 破れ（GEN-1）**：$\tau=0$ で $|J_{\mathrm{CP}}|=0.0000$ の実テンソルから、$SU(3)_C$ 不変八元数複素構造 $J_7=L_{e_7}$（$\|J_7^2+I_8\|=0.00$）と $\mathrm{Tri}(T)+\kappa$ 発展（$\tau=60$）のみで非ゼロ Jarlskog CP 不変量（CKM 域で $|J_{\mathrm{CP}}|\approx 3.7\text{–}6.8\times 10^{-5}$、PMNS 域で $\approx 4.0\text{–}5.9\times 10^{-2}$）が自発創発。
2. **$\kappa = 5/8 = 0.625$ を境にした PMNS 大混合相 vs CKM 小混合・大階層相の鋭い 2 相分離（COEX）**：$\kappa \le 0.600$ 全域が PMNS 型大混合・小階層相（$m_3/m_1 \approx 1.7\text{–}18$）、$\kappa \in [0.625, 0.950]$ 全 14 点が CKM 型小混合（$\theta_{23}\approx 1.2^\circ\text{–}2.1^\circ$）・大階層（$m_3/m_1 \approx 2{,}000\text{–}42{,}000$）相へ不連続転移。
3. **Part IX ゲージ共鳴窓との二重拘束一致（GEN-3）**：3 世代転移端 $\kappa_c^{(J_3)} \in (0.640, 0.645)$ が Part IX のフル 64D `p=25` 共鳴窓 $\kappa \in [0.6370, 0.6415]$ と直接重なる。
4. **第 2 結合定数 $\kappa_2$ の必要性・概略値と第 3 ロック機構**：ニュートリノ（$C_2=0$）とクォーク（$C_2=4/3$）の同時共存条件 $\kappa_{\mathrm{eff}}=\kappa_1+\kappa_2 C_2$ から **$\kappa_2 \approx 0.11\text{–}0.30$**（共鳴窓端で $\kappa_2 \approx 0.105\text{–}0.120$、参考：$\alpha_s(M_Z)\approx 0.1179$）を導出し、同時共存帯から一点を一意選択するための**第 3 ロック機構（$E_8$ 248D × 蔵本型位相引き込み）**の必要性を明示。

## 公開ファイル（全 7 点、Zenodo 登録済み）

作業ディレクトリ：`次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`

- `三次元正方配列の三角形ループ積におけるJ3O三世代CP破れと第2結合定数_Part10.pdf`（日本語版、2 図付き）
- `triangle_loop_j3o_cp_kappa2_part10_en.pdf`（英語版、2 図付き）
- `三次元正方配列の三角形ループ積におけるJ3O三世代CP破れと第2結合定数_Part10.tex` / `.md`
- `triangle_loop_j3o_cp_kappa2_part10_en.tex` / `.md`
- `figures_and_programs_part10.zip`（検証スクリプト 2 本・作図スクリプト・TeX 生成スクリプト・ログ・npz・日英図 4 枚）
- リポジトリ付随：`build_tex_part10.py`、`SHA256SUMS_part10`
