---
title: "三角形ループ積の行列サンドイッチ表示と Vogel 分解：SU(2) 唯一性、c = 512/21、対称サンドイッチ型（速報 G）"
emoji: "🔺"
type: "idea"
topics: ["mathematics", "liealgebra", "octonion", "e8", "physics"]
published: true
---

三角形ループ積シリーズの **速報 G** を Zenodo に公開しました。三角形ループ積 $\mathrm{Tri}(T)_{ijk} = \sum T_{ipq}T_{qjr}T_{rpk}$ は、第 2 添字をラベルとする行列の組 $(M_j)_{ik} = T_{ijk}$ を使うと、添字を並べ替えるだけで

$$\mathrm{Tri}(T)_j = \sum_p M_p\, M_j\, M_p$$

と書けます（行列サンドイッチ表示）。本速報では、この形から速報 A〜F の結果を一つの骨格にまとめ、総括論文に残っていた課題のうち 2 つを閉じました。

## 論文（Zenodo・日英 PDF・再現コード一式）

- **Concept DOI（常に最新版を指します）**: https://doi.org/10.5281/zenodo.24714296
- **Version DOI（v1.1）**: https://doi.org/10.5281/zenodo.24714533
- **日本語 PDF**: https://zenodo.org/records/24714533/files/%E8%A1%8C%E5%88%97%E3%82%B5%E3%83%B3%E3%83%89%E3%82%A4%E3%83%83%E3%83%81%E8%A1%A8%E7%A4%BA%E3%81%A8Vogel%E6%99%AE%E9%81%8D%E5%88%86%E8%A7%A3%E3%81%AB%E3%82%88%E3%82%8B%E9%80%9F%E5%A0%B1A-F%E7%B5%B1%E4%B8%80%E3%83%BBSU2%E5%94%AF%E4%B8%80%E6%80%A7%E3%83%BBc512_21%E5%8E%B3%E5%AF%86%E5%B0%8E%E5%87%BA%E3%83%BB%E5%AF%BE%E7%A7%B0%E3%82%B5%E3%83%B3%E3%83%89%E3%82%A4%E3%83%83%E3%83%81%E5%9E%8B%E3%81%AE%E7%99%BA%E8%A6%8B_%E9%80%9F%E5%A0%B1G_20261201.pdf
- **English PDF**: https://zenodo.org/records/24714533/files/triangle_loop_matrix_sandwich_vogel_su2_c512_sym_sandwich_rapidG_en.pdf
- **関連リポジトリ**: https://github.com/WurabeSeiji/ai-chat-logs-open/tree/main/%E6%AC%A1%E5%85%83%E3%81%AE%E7%94%9F%E6%88%90%E6%A7%8B%E9%80%A0/%E4%B8%89%E6%AC%A1%E5%85%83%E6%AD%A3%E6%96%B9%E9%85%8D%E5%88%97%E3%81%AE%E7%A9%8D%E3%81%A8%E8%87%AA%E5%B7%B1%E7%84%A1%E6%92%9E%E7%9D%80_20261127

本文では、結果ごとに「証明」「厳密計算（浮動小数なし）」「全数照合」「数値で確認」を書き分けています。

## 主な結果（乱数なし）

1. **Clifford 関係だけで決まる選別**
   $M_0 = 1$ と、反可換な $M_a$（$M_aM_b + M_bM_a = -2\delta_{ab}$）を入れると、$\mathrm{Tri}$ は実単位の符号だけを反転し、$\cos(T, \mathrm{Tri}\,T) = (n-2)/n$ になります。$\mathbb{C}$ は 1 回で消え、$\mathbb{H}$ と $\mathbb{O}$ は周期 2 の結晶になり、16 次元では関係式が破れます。八元数の非結合性は使っていません。リー代数の結晶は、色因子の恒等式 $T^aT^bT^a = (C_F - C_A/2)T^b$ と同じものです。
2. **不安定な計量変形を持たない単純リー代数は $SU(2)$ だけ**
   35 の単純リー代数（$A_1$〜$A_{10}$、$B_2$〜$B_8$、$C_2$〜$C_8$、$D_3$〜$D_8$、例外型 5 つ）について、$\mathrm{Sym}^2(\mathfrak g)$ を整数と分数だけで既約分解し、古典系列は具体的な成分で全階数を押さえました。速報 A の乗数 $\mu = 3 - C_2/h^\vee$ が 1 以下に収まるのは $SU(2)$ だけです。Vogel の普遍分解を使うと、速報 C の 6 段が Tri 独自の帯に入るのは、$Sp(n)$ 系を除く全単純リー代数で成り立つ性質の一例だと分かります。
3. **$c = 512/21$ の厳密な導出**
   速報 E で 80 桁の数値として出していた中心多様体の 3 次係数を、浮動小数を使わずに導きました。$c = 4/3 + 484/21 = 512/21$ で、収束の振幅は $\sqrt{42}/32$ です。
4. **216 変種の整理と、対称サンドイッチ型 $S$**
   三角形ループの 216 変種のうち八元数を残す 10 変種は、全数照合で、Clifford 型のサンドイッチ条件と一致しました。脚の置換でまとめると、$\mathrm{Tri}$ と $S(T)_j = \sum_p M_p M_j^{\mathsf T} M_p$ の 2 つに帰着します。$S$ は 3 つの脚を独立に回す $O(N)^3$ と可換で、第 1・第 3 脚が反対称なテンソルの上では $S = -\mathrm{Tri}$ です。八元数のまわりでは、数値で調べた範囲で不安定な方向がなく、1 マスの欠陥 512 通りはどれも融けませんでした。

## 見通し（未確認）

$\sum_p M_p M_j M_p$ はジョルダン代数の 2 次表現 $U_a(b) = aba$ の和の形をしています。例外ジョルダン代数 $J_3(\mathbb O)$ との関係は、まだ確かめていません。$S$ で乗数がちょうど 1 になる 350 次元の成分の理由も、次の課題です。

計算と草稿は、筆者の指示のもとで Antigravity（Google Gemini）と Claude Code・claude.ai（Anthropic）を並行して用いて行いました。
