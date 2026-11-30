---
title: "三角形ループ積のシュア・カシミール安定性定理と E8 の直積分裂（速報 A）"
emoji: "🔺"
type: "idea"
topics: ["physics", "liealgebra", "e8", "mathematics", "standardmodel"]
published: true
---

三角形ループ積シリーズ（第 2 次総括論文 Concept DOI: `24667653`）の続編として、**シュア・カシミール安定性定理と $E_8$ の直積分裂（速報 A）**を Zenodo に公開しました。速報 B（別の 3 次自己縮約との比較）と同時公開です。

## 論文（Zenodo・日英 PDF・再現コード一式）

- **Concept DOI（常に最新版を指します）**: https://doi.org/10.5281/zenodo.24672927
- **Version DOI（v1.0）**: https://doi.org/10.5281/zenodo.24672928
- **日本語 PDF**: https://zenodo.org/records/24672928/files/%E4%B8%89%E6%AC%A1%E5%85%83%E6%AD%A3%E6%96%B9%E9%85%8D%E5%88%97%E3%81%AE%E4%B8%89%E8%A7%92%E5%BD%A2%E3%83%AB%E3%83%BC%E3%83%97%E7%A9%8D%E3%81%AB%E3%81%8A%E3%81%91%E3%82%8B%E3%82%B7%E3%83%A5%E3%82%A2%E3%83%BB%E3%82%AB%E3%82%B7%E3%83%9F%E3%83%BC%E3%83%AB%E5%AE%89%E5%AE%9A%E6%80%A7%E5%AE%9A%E7%90%86%E3%81%A8E8%E3%81%AE%E7%9B%B4%E7%A9%8D%E5%88%86%E8%A3%82_%E9%80%9F%E5%A0%B1A_20261130.pdf
- **English PDF**: https://zenodo.org/records/24672928/files/triangle_loop_schur_casimir_theorem_e8_product_splitting_rapidA_en.pdf
- **関連リポジトリ**: https://github.com/WurabeSeiji/ai-chat-logs-open/tree/main/%E6%AC%A1%E5%85%83%E3%81%AE%E7%94%9F%E6%88%90%E6%A7%8B%E9%80%A0/%E4%B8%89%E6%AC%A1%E5%85%83%E6%AD%A3%E6%96%B9%E9%85%8D%E5%88%97%E3%81%AE%E7%A9%8D%E3%81%A8%E8%87%AA%E5%B7%B1%E7%84%A1%E6%92%9E%E7%9D%80_20261127

## 主な結果（乱数なし・機械精度）

1. **シュア・カシミール安定性定理**
   単純リー代数の構造定数結晶 $\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$ を、$\mathrm{Sym}^2(\mathfrak{g})$ の既約表現 $R$ に属する対称行列で計量変形すると、接空間乗数は $\mu(R) = 3 - C_2(R)/h^\vee$ と厳密に決まります。不安定条件は $C_2(R) < 2h^\vee$ の 1 行です。$SU(2), SU(3), SO(8), E_8$ で誤差 $10^{-15}$ で確認しました。
2. **$E_8$ は積の群の方向にだけ割れる**
   $\mathrm{Sym}^2(\mathbf{248}) = \mathbf{1} \oplus \mathbf{3875} \oplus \mathbf{27000}$ から乗数は $3,\ 7/5,\ 14/15$ の 3 値だけです。全ての正則極大部分群を調べると、単純な $SO(16), SU(9)$ は安定、積の $E_7 \times SU(2),\ E_6 \times SU(3),\ SU(5) \times SU(5)$（と $G_2 \times F_4$）だけが $7/5$ で不安定でした。Part XI の「3 世代選択的 SSB」という読みは「積への分裂」に改めます。
3. **リッチ流と閾値がちょうど 2 倍違う**
   $E_8$ の左不変計量のリッチ流を直接線形化すると不安定条件は $C_2(R) < h^\vee$ で、Tri の $2h^\vee$ の半分です。$\mathbf{3875}$（$C_2 = 48$）はその間の帯に入るので、$E_8$ の積への分裂はリッチ流では起きず、Tri の力学でだけ起きます。

## 仮説（検証待ち）

標準模型のゲージ群が積 $SU(3) \times SU(2) \times U(1)$ であることの起源が、この「積への分裂だけが不安定」という選択則にあるという仮説を立てます。どの積が最終的に選ばれるかは線形の段階では決まらず、非線形の競争の検証が次の課題です。
