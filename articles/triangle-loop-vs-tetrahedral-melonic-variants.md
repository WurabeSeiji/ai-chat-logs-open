---
title: "三角形ループ積と四面体テンソル模型・メロン型・216 変種の比較（速報 B）"
emoji: "🔺"
type: "idea"
topics: ["physics", "tensor", "octonion", "e8", "mathematics"]
published: true
---

三角形ループ積シリーズ（第 2 次総括論文 Concept DOI: `24667653`）の続編として、**三角形ループ積と別の 3 次自己縮約の比較（速報 B）**を Zenodo に公開しました。速報 A（シュア・カシミール安定性定理）と同時公開です。

## 論文（Zenodo・日英 PDF・再現コード一式）

- **Concept DOI（常に最新版を指します）**: https://doi.org/10.5281/zenodo.24672929
- **Version DOI（v1.0）**: https://doi.org/10.5281/zenodo.24672930
- **日本語 PDF**: https://zenodo.org/records/24672930/files/%E4%B8%89%E8%A7%92%E5%BD%A2%E3%83%AB%E3%83%BC%E3%83%97%E7%A9%8D%E3%81%A8%E5%88%A5%E3%81%AE3%E6%AC%A1%E8%87%AA%E5%B7%B1%E7%B8%AE%E7%B4%84%E3%81%AE%E6%AF%94%E8%BC%83_%E5%9B%9B%E9%9D%A2%E4%BD%93%E3%83%86%E3%83%B3%E3%82%BD%E3%83%AB%E6%A8%A1%E5%9E%8B%E3%83%BB%E3%83%A1%E3%83%AD%E3%83%B3%E5%9E%8B%E3%83%BB216%E5%A4%89%E7%A8%AE_%E9%80%9F%E5%A0%B1B_20261130.pdf
- **English PDF**: https://zenodo.org/records/24672930/files/triangle_loop_vs_tetrahedral_melonic_216variants_rapidB_en.pdf
- **関連リポジトリ**: https://github.com/WurabeSeiji/ai-chat-logs-open/tree/main/%E6%AC%A1%E5%85%83%E3%81%AE%E7%94%9F%E6%88%90%E6%A7%8B%E9%80%A0/%E4%B8%89%E6%AC%A1%E5%85%83%E6%AD%A3%E6%96%B9%E9%85%8D%E5%88%97%E3%81%AE%E7%A9%8D%E3%81%A8%E8%87%AA%E5%B7%B1%E7%84%A1%E6%92%9E%E7%9D%80_20261127

## 主な結果（乱数なし）

全く別の理論が同じことをしていないかを確かめるため、三角形ループ積 $\mathrm{Tri}$ と同じく 3 次斉次・$O(N)$ 共変な自己縮約（三角形ループ族 216 変種、四面体型 $K_4$ 不変量の勾配、メロン型不変量の勾配）を、シリーズと同じ順番・同じ判定の実験にかけました。

1. **リー代数の領域では、Tri は四面体テンソル模型の勾配流そのもの**
   完全反対称なテンソルの上で $\nabla I_{K_4} = 4\,\mathrm{Tri}(T)$ が恒等的に成り立ちます。$E_8$ の安定性スペクトル（$14/15$ と $7/5$）も一致します。$I_{K_4}$ は Klebanov–Tarnopolsky / Carrozza–Tanasa のテンソル模型の四面体相互作用と同じ型です。
2. **八元数の領域では Tri の代わりが効かない**
   Tri は $\mathbb{H}, \mathbb{O}$ だけを結晶として残し $\mathbb{C}$ を消しますが、四面体型の勾配は $\mathbb{O}$ を崩し、メロン型は何も選びません。216 変種のうち $\mathbb{O}$ を残すのは 10 変種（6 つの同値類）だけで、Tri はその一つです。
3. **メロン型は何も選別しない対照群**
   $E_8$ 結晶はメロン型では全方向に不安定で、単純群と積を区別しません。Tri（＝四面体型）の「単純群は安定、積は不安定」という選別が自明でないことが分かります。

まとめると、Tri は「リー代数の領域では既存の四面体テンソル模型と一致し、非結合的な八元数の領域ではそれを超えて選別する演算」です。
