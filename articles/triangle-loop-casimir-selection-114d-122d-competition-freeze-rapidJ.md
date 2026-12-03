---
title: "三角形ループ積の一般Casimir表現選択定理・114D/122D厳密有理閉包・単一セクター自発停止不存在証明および表現間競合・SM破れ凍結機構（速報 J）"
emoji: "🔺"
type: "idea"
topics: ["mathematics", "physics", "su5", "so10", "e8"]
published: true
---

三角形ループ積シリーズの **速報 J** を Zenodo に公開しました。速報 H・I の 54D 結晶 $\mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$ を $E_8$ 親代数由来の 114D 空間（$+\mathbf{10}\oplus\overline{\mathbf{10}}$）、122D 世代ゲージ拡張（$+\mathfrak{su}(3)_F$）、および $SO(10)\oplus 3(\mathbf{16}\oplus\overline{\mathbf{16}})$ へ拡張し、乱数ゼロ・新規規格化なしの 5 本の決定的検証（Z1–Z5）と破れなし対照実験付き独立監査により、表現拡張と停止段数内部決定の 2 大課題を白黒判定しました。

## 論文（Zenodo・日英 PDF・再現コード一式）

- **Concept DOI（常に最新版を指します）**: https://doi.org/10.5281/zenodo.24766801
- **Version DOI（v1.0）**: https://doi.org/10.5281/zenodo.24766802
- **日本語 PDF**: https://zenodo.org/records/24766802/files/%E4%B8%89%E8%A7%92%E5%BD%A2%E3%83%AB%E3%83%BC%E3%83%97%E7%A9%8D%E3%81%AE%E4%B8%80%E8%88%ACCasimir%E8%A1%A8%E7%8F%BE%E9%81%B8%E6%8A%9E%E5%AE%9A%E7%90%86%E3%83%BB114D%E3%81%A8122D%E5%8E%B3%E5%AF%86%E6%9C%89%E7%90%86%E9%96%89%E5%8C%85%E3%83%BB%E5%8D%98%E4%B8%80%E3%82%BB%E3%82%AF%E3%82%BF%E3%83%BC%E8%87%AA%E7%99%BA%E5%81%9C%E6%AD%A2%E4%B8%8D%E5%AD%98%E5%9C%A8%E8%A8%BC%E6%98%8E%E3%81%8A%E3%82%88%E3%81%B3SM%E7%A0%B4%E3%82%8C4%E3%82%BB%E3%82%AF%E3%82%BF%E3%83%BCCKM%E5%90%8C%E6%99%82%E5%87%8D%E7%B5%90_%E9%80%9F%E5%A0%B1J_20261203.pdf
- **English PDF**: https://zenodo.org/records/24766802/files/triangle_loop_casimir_selection_114d_122d_closure_no_single_stop_competition_freeze_rapidJ_en.pdf
- **関連リポジトリ**: https://github.com/WurabeSeiji/ai-chat-logs-open/tree/main/%E6%AC%A1%E5%85%83%E3%81%AE%E7%94%9F%E6%88%90%E6%A7%8B%E9%80%A0/%E4%B8%89%E6%AC%A1%E5%85%83%E6%AD%A3%E6%96%B9%E9%85%8D%E5%88%97%E3%81%AE%E7%A9%8D%E3%81%A8%E8%87%AA%E5%B7%B1%E7%84%A1%E6%92%9E%E7%9D%80_20261127

## 主な結果（乱数ゼロ・独立監査＆対照実験済み）

1. **一般 Casimir 表現選択定理（検証 Z2）**
   任意の単純リー代数 $\mathfrak{g}$ と複素既約表現 $R$ に対し、自己 3 次係数が $c_3(R) = \frac{1}{2}(C_2(\mathrm{adj}) - 2 C_2(R))$ となることを 4 群 8 表現（$SU(3)[\mathbf{3},\mathbf{6}],\,SU(4)[\mathbf{4},\mathbf{6}],\,SU(5)[\mathbf{5},\mathbf{10}],\,SO(10)[\mathbf{10},\mathbf{16}]$）で最大誤差 $2.22\times 10^{-15}$ で実証。複素表現で自己強化 $c_3 > 0$ を満たすのは全単純リー代数のうち $SU(N)$ の基本表現 $\mathbf{N}$ のみです（$SU(5)\,\mathbf{10}$ は $-11/10$、$SO(10)\,\mathbf{16}$ は $-13/8$）。
2. **114D $E_8$ 型 4 変数厳密有理閉包と全 7 対称性非等価不動点（検証 Z1・Z2）**
   $SU(5)$ 不変 $\mathbf{5}\text{–}\mathbf{10}\text{–}\mathbf{10}$ 湯川テンソル $T_{\mathrm{yuk}}$ は、$\epsilon_{ijklm}$ の対称性により $\Lambda^3$ 反対称性が世代反対称 $\epsilon_{cde}$ を自動強制し、$(a, y_5, y_{10}, h)$ が相対誤差 $2.92\times 10^{-16}$ の厳密有理 3 次多項式で閉じます。$h\neq 0$ 共存解は反ヤコビ枝・ヤコビ枝双方に存在しますが鞍点です。
3. **単一セクター有限比アトラクタ不存在定理と $c_3<0$ の `2-deg` 準停止プラトー（検証 Z3）**
   $c_3 < 0$（$\mathbf{10}, \mathbf{16}$）の 2 正根構造でもゲージ整合条件に厳密ギャップ（$+0.4818$ / $+0.9959$）があり、単一セクターでの自発停止アトラクタは代数的に不存在。一方で `2-deg` 固有値 $+1.073\text{–}+1.090$ による 2 段階プラトーが、$\mathbf{10}$ に $\mathbf{5}$ より急峻な 1-2-3 階層スプレッドを与えます。
4. **表現間 Casimir 競合による $\mathbf{10}$・CKM 内部凍結 vs. SM 破れ固有の $L$ 凍結・純 $\mathbf{10}$ 3 分岐（検証 Z4＋対照実験）**
   破れあり／なしの対照実験により、$\mathbf{10}$ 表現の世代比（破れあり $0.576/0.572/0.601$ vs 破れなし $0.567$）と CKM 角（双方 $19.4829^\circ$）は SM 破れがなくても $\mathbf{5}$ との競合敗北（$\|Y_{10}\|\to 0$）で内部凍結することが判明（逆向きの候補 A）。一方、SM 破れ固有の効果は Run 2 の $L$ 凍結（$1.88\times 10^{-4}\to 0.0512$）と Run 1（純 $\mathbf{10}$）の 3 分岐（$e^c$ 瞬間凍結・$Q$ 減衰凍結・$u^c$ 単独進化）です。なお、凍結セクターの振幅ノルムは $0$ へ向かい（$d^c$ のみ残存）、凍結値は初期値依存である点も限界として明記しています。
5. **122D 世代ゲージ $\mathfrak{su}(3)_F$ 拡張の厳密 7 変数閉包と双表現 Casimir 相互抑制則（検証 Z5）**
   122D 空間の 7 変数 $(a_G, a_F, y_5, y_{10}, z_5, z_{10}, h)$ が閉包漏れ $1.52\times 10^{-15}$、多項式誤差 $2.60\times 10^{-16}$ で厳密閉包。双表現交差項は必ず負の Casimir 係数（$-4/3, -12/5, -18/5$）となり、速報 H の単純統一群不可欠性定理を $SU(5)\times SU(3)_F$ へ一般化します。
