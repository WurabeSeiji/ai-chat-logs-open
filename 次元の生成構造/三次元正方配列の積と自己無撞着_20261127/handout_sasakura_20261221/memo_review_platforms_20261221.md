# 査読・公開の場の比較メモ（2026-12-21）

ai-chat-logs 側のセッションで、木原さんの質問に答えて調べた内容です。引き継ぎのために残します。出典はページ末尾にまとめました。

## 前提：今使っている場

- **Hexagon**（hexagonmath.org）
  - 2026-09-28 に投稿の受付を始めました。arXiv が AI を使った数学を載せないと決めたことを受けて作られた場です。
  - 運営は非営利団体の Hexagon Mathematics Foundation で、代表は Benjamin Antieau（Northwestern 大学）です。理事は Abouzaid、F. Charles、Kra、Savitt、L. Williams です。
  - 公式には「査読はしない」と明記していて、モデレーションをするだけです。自動で確認したあと、試験運用中の今は人も読みます。
  - 重要さや新しさを理由に却下はしませんが、先行研究を適切に引用していることが条件です。
  - ただ、木原さんが受けた2回の指摘は中身に踏み込んだものでした。木原さん本人も「かなり厳しい査読がある」と受け止めています。
    - 1回目は、要旨や結論が命題 11.1 などで示した範囲を超えている、という指摘でした。
    - 2回目は、著者の申告が論文と食い違っている点と、Qi、Lim、Kolda–Mayo、Sasakura の論文を読んで引用していない点を突いていました。
  - 実際の審査は、正しさの保証ではないものの、書きすぎていないか、引用が足りているか、申告が正直か、を細かく見ている、というのが実態です。
  - 論文ごとに、文章のどれだけを AI が書いたか、内容を投稿者がどこまで理解しているか、という表示が付きます。
  - hexagon:2612.00191v2 は 2026-12-21 01:30 JST に公開されました。
- **XSci**（xsci.com）
  - AI 査読のレポート（XSci AI Review、Reviewer3、xPeerd）を、論文の横に並べて公開するプレプリントの場です。
  - 外部の人による評価は、検索では見つかりませんでした。
  - XSci 自身、レポートは学術誌の査読ではなく、論文を保証するものでもない、と明記しています。
  - 自社の調べでは指摘の的中率は 97% だとしていますが、自分たちの数字です。
  - 45人の専門家による別の研究では、AI の査読者は小さな問題に厳しすぎる傾向があると報告されています。
  - 位置づけとしては、Hexagon などに出す前に弱点を洗い出す道具です。
  - 割引価格で頼んだレポートは自動で公開されるので、修正版では指摘への答えを示しておくのがよいです。

## 追加の候補

| 場 | 査読 | 制限・注意点 | 見立て |
|---|---|---|---|
| **Qeios** | 公開されたレビューが付く | 生成 AI は、何にどう使ったかを示し、著者が責任を持てば使える。無料の形は自分から読んでくれた人のレビューを待つだけ。有料の Qeios Pro なら、査読者に Qeios が依頼を出す。確定版の論文に上がるには、レビュー4件以上・総合などの平均3以上・新しさ2.5以上が必要。参照した規定のページは約2年前のもの | すぐ足せる。分野が狭いので、レビューを集めるには Pro が現実的 |
| **SciPost**（Physics Core が現実的） | 学術誌の正式な査読。やりとりも公開 | 費用はかからない。arXiv を通さず PDF を直接投稿できる。投稿のときに LLM の使用を書く欄がある。アカウント登録に審査があり、職業として研究している人が前提だったはず（未確認）。担当を引き受ける編集委員がいないと返される（未確認） | 引用と主張を整えた論文で挑戦する。登録できるかを先に確かめる |
| **Jxiv**（JST） | **査読なし**（形式と倫理の確認だけ） | 所属のない個人が投稿できるかは未確認 | 日本語の論文を公的な場に DOI 付きで残す用途。Hexagon と同じ重みはない |
| Preprints.org（MDPI） | 簡単な審査とコメント | MDPI の学術誌に回せる | 補助的 |
| PREreview / Sciety | 外部の人が書いたレビュー | 生物医学が中心 | 物理や数学は弱い |
| Episciences | 数学系の学術誌の査読 | Zenodo から投稿できるはずだが、今も受け付けているかは未確認 | 確認する価値あり |
| viXra、ResearchGate、Academia.edu | なし | viXra は評判を落とすおそれがある | 勧めない |

- **arXiv**：2026年7月に Cornell 大学から独立しました。それでも、所属のない人には推薦者が要るという壁は変わっていません。Hexagon の公開記録と XSci のレポートは、推薦を頼むときの材料になります。

## 分野が狭く、レビューが集まりにくい問題への見立て

- Hexagon の指摘で、木原さんの写像は、完全対称なテンソルでは Sasakura (2010) の三次の縮約と同じだと分かりました。
- そのため、この論文は次の2つの研究の流れにつなげられます。
  - テンソルの固有対の研究（Qi、Lim、Kolda–Mayo）：数値線形代数の分野で、研究者が多い領域です。
  - テンソル模型（Sasakura）：量子重力の分野です。
- v1.4 の §2.5 でこの関係を書いたので、どちらの分野の人にとっても「自分の分野に関係する論文」に見える下地はできています。
- 査読者を自分で集めなくても済む道もあります。編集者が探してくれる学術誌（SciPost、Linear Algebra and its Applications など）や、依頼を出してくれる Qeios Pro です。
- 木原さんに勧めた順番は「Qeios を先に使い、整えた論文で SciPost Physics Core に挑む」です。木原さんはまだ決めていません。

## 出典

- Hexagon：https://hexagonmath.org/ ／ https://hexagonmath.org/about ／ https://antieau.github.io/2026/10/05/hexagon.html ／ https://www.techtimes.com/articles/328761/20261007/mathematicians-create-nonprofit-archive-ai-generated-proofs-arxiv-declined-host.htm
- XSci：https://xsci.com/ai-paper-review ／ https://xsci.com/about ／ https://xsci.com/news/report/260803
- AI 査読の評価：https://arxiv.org/pdf/2605.20668 ／ https://arxiv.org/pdf/2611.17052
- Qeios：https://www.qeios.com/publishing-policy
- SciPost：https://scipost.org/SciPostSelect/authoring ／ https://git.scipost.org/scipost/SciPost/-/issues/32 ／ https://scipost.org/SciPostPhysCore/about
- arXiv：https://physicstoday.aip.org/news/arxiv-sets-out-on-its-own ／ https://papex.org/blog/how-to-get-arxiv-endorsement
- オープン査読の場12か所の比較：https://egusphere.copernicus.org/preprints/2026/egusphere-2026-8013/
