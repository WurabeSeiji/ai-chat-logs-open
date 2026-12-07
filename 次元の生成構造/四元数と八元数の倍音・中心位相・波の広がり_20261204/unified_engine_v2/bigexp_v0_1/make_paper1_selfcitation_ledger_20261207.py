#!/usr/bin/env python3
"""
第 1 論文（作り直し中）のための自己引用の整理表を作る（2026-12-07）。

- 題名・Version DOI（目録上の最新版）・Concept DOI・公開日・版は、リポジトリ直下の PAPERS_ja.md
  （tools/gen_paper_index.py が Zenodo API から自動生成した論文目録）から読む。手で書かない。
- 判定（有効・要修正・全面キャンセル）は、訂正総括 [Err] の監査台帳
  reports/全33論文_統一多倍長エンジンv2_0精読監査およびキャンセル仕分け一覧.md の第 1 節と第 3 節の判定を写したもの。
  監査対象外（11/28 より前）の論文は「監査対象外」とする。
- 「第 1 論文の図との関係」は、作り直した図 23 枚（plot_paper1_figures_20261207.py）のどれと比べる相手かを書いたもの。
  先行論文は前提にしない。新しい図の結果と比べる相手として扱う。

出力：../../第1論文_自己引用の整理_20261207.md（本スクリプトと同じ内容を毎回作り直す）
"""
from __future__ import annotations

import hashlib
import os
import re

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", "..", ".."))
PAPERS = os.path.join(REPO, "PAPERS_ja.md")
LEDGER = os.path.join(SCRIPT_DIR, "reports", "全33論文_統一多倍長エンジンv2_0精読監査およびキャンセル仕分け一覧.md")
OUT_MD = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", "第1論文_自己引用の整理_20261207.md"))

# (記号, 目録で探す DOI 番号（版でも概念でもよい）, 台帳の判定, 第 1 論文の図との関係, 引用の扱い)
ENTRIES = [
    ("Err", "24886184", "（台帳を出した論文自身）",
     "走行系の出典：エンジン `tri_bigexp_mp_engine`、背景 H（N=64、O8×O8 ＋ 種、τ=400）。図 2-2・2-3 の背景の成り立ちと精度。"
     "台帳の類型 8「内側添字の {4,5} ハードコード（256 bit {4,5} vs 512 bit {2,3}）」は図 2-2 の結果と同じ事実。",
     "引用する（走行系の出典）"),
    ("S6", "24621454", "有効",
     "図 3-1（4 段階 R1・C2・H4・O8 の残り方）と比べる相手。Hurwitz 4 段階の追加非ゼロ数と衣／芯比。",
     "引用する（比較）"),
    ("S1", "24614040", "要修正",
     "図 3-1・9-2：C2 が 1 歩で消えること、H4・O8 の周期 2。台帳で核は生存（C2 消滅・周期 2）、S16 自壊などはエイリアス。",
     "引用するなら核の部分だけ、[Err] の判定を併記"),
    ("S2", "24618400", "要修正（§4 Case 1/2 は撤回要）",
     "図 4 系（背景に置いたプローブの衣）と比べる相手。σ2 不変量とプローブ衣形成は生存、§4 Case 1/2 は撤回。",
     "引用するなら生存部分だけ、[Err] の判定を併記"),
    ("S5", "24621139", "要修正",
     "図 3-2・3-3（振幅を上げたときの崩壊）と図 8-1（方向ごとの歪み）と比べる相手。臨界崩壊区間と 4 クラス 7 方向等方歪みは生存、"
     "崩壊後の遠方切断はアンダーフロー。第 1 論文の系列 1B の臨界点（0.72〜0.73）とは置き方が違うので、同じ量として扱わない。",
     "引用するなら生存部分だけ、[Err] の判定を併記"),
    ("RB", "24672929", "有効",
     "図 3-1 の 4 段階の選別（Hurwitz 選別）の代数的な背景。",
     "必要なら引用（比較）"),
    ("Hex2", "24734461", "有効",
     "背景が鞍型の特異点の近くにあるという見方。第 1 論文の図とは直接比べない。",
     "本文で使わなければ引用しない"),
    ("Res", "24097612", "監査対象外（11/10）",
     "図 6 系（位相の読み方）と巻数・分解能の議論。",
     "本文で使うときだけ引用"),
    ("Obs", "23857885", "監査対象外（11/01）",
     "第 1 論文の図とは直接関係しない。",
     "引用しない"),
]

# 撤回・連鎖で使えないもの（第 1 論文の根拠に使わない。撤回の事実は [Err] で述べる）
NOT_TO_USE = [
    ("Part II", "24622566", "全面キャンセル", "固定基底 {e1,e2,e3} の外部 3D 空間読み"),
    ("Part III", "24625962", "全面キャンセル", "xyzt 読出しの震源、遠方切断はアンダーフロー"),
    ("Part V", "24627519", "全面キャンセル", "スピン 2 の符号が背景の位相で反転"),
    ("Part VI", "24628297", "全面キャンセル", "purity・CHSH の値がバグとアンダーフロー"),
    ("速報 K", "24784349", "全面キャンセル", "土台の Case 2 解凍相が丸めの産物"),
    ("Syn（18 論文自己再査読総括）", "24667653", "要修正", "v2.0 以前の査読で float64 エイリアス 6 件を見落とし。根拠には [Err] を使う"),
]


def sha256(p: str) -> str:
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_catalog() -> list[dict]:
    lines = open(PAPERS, encoding="utf-8").read().splitlines()
    items = []
    for i, ln in enumerate(lines):
        m = re.match(r"^\s*\d+\. \*\*(.+?)\*\*\s*$", ln)
        if not m:
            continue
        en = lines[i + 1].strip()
        doi_line = lines[i + 2]
        v = re.search(r"DOI \[10\.5281/zenodo\.(\d+)\]", doi_line)
        c = re.search(r"Concept \[10\.5281/zenodo\.(\d+)\]", doi_line)
        d = re.search(r"· (\d{4}-\d{2}-\d{2})", doi_line)
        ver = re.search(r"· (v[\d.]+)", doi_line)
        items.append({"ja": m.group(1), "en": en, "version": v.group(1) if v else "",
                      "concept": c.group(1) if c else "", "date": d.group(1) if d else "",
                      "ver": ver.group(1) if ver else "（目録に版の記載なし）"})
    return items


def find(items: list[dict], num: str) -> dict:
    hits = [it for it in items if num in (it["version"], it["concept"])]
    if len(hits) != 1:
        raise SystemExit(f"目録で {num} が {len(hits)} 件見つかった（1 件であるべき）")
    return hits[0]


def main() -> None:
    items = load_catalog()
    L = ["# 第 1 論文（作り直し中）の自己引用の整理（2026-12-07）", "",
         "作成：`unified_engine_v2/bigexp_v0_1/make_paper1_selfcitation_ledger_20261207.py`（この md はスクリプトが毎回作り直す）。", "",
         "- 題名・DOI・日付・版は論文目録 `PAPERS_ja.md`（Zenodo API からの自動生成）から読んだ。Version DOI は目録上の最新版。",
         "- 判定は訂正総括 [Err] の監査台帳（`reports/全33論文_統一多倍長エンジンv2_0精読監査およびキャンセル仕分け一覧.md`）による。",
         "- 先行論文は前提にしない。新しい図・観察と比べる相手として扱い、生存部分だけを引く。", "",
         "## 1. 引用の候補", ""]
    for key, num, judge, rel, use in ENTRIES:
        it = find(items, num)
        L += [f"### [{key}] {it['ja']}", "",
              f"- 英題：{it['en']}",
              f"- 公開日・版：{it['date']}・{it['ver']}",
              f"- Version DOI：`10.5281/zenodo.{it['version']}`　Concept DOI：`10.5281/zenodo.{it['concept']}`",
              f"- [Err] 台帳の判定：{judge}",
              f"- 第 1 論文の図との関係：{rel}",
              f"- 扱い：{use}", ""]
    L += ["## 2. 根拠に使わないもの（撤回・要修正の総括）", "",
          "撤回の事実は [Err] を引いて述べる。個別には引かない。", ""]
    for name, num, judge, why in NOT_TO_USE:
        it = find(items, num)
        L.append(f"- **{name}**：{it['ja']}（Version `10.5281/zenodo.{it['version']}`、Concept `10.5281/zenodo.{it['concept']}`）。"
                 f"判定：{judge}。理由：{why}。")
    L += ["", "## 3. 入力ファイル", "",
          f"- `PAPERS_ja.md`：sha256 `{sha256(PAPERS)}`",
          f"- 監査台帳：sha256 `{sha256(LEDGER)}`",
          f"- 本スクリプト：sha256 `{sha256(os.path.abspath(__file__))}`", ""]
    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print("Saved ->", OUT_MD)


if __name__ == "__main__":
    main()
