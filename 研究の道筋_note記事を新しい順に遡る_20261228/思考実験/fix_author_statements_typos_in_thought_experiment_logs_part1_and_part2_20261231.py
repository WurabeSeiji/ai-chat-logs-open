#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 1（80 の問答）とその 2（続きの 21）の清書の、著者の発言を直す。1 回だけ実行する修正の記録。

その 3・その 4 と同じ直し方をする。
  - 全角の空白で区切ってある所に、句点・読点を入れる。
  - 「んー」のあとに読点を入れる。？のあとに半角の空白を入れる。文末に句点を補う。
  - 話し言葉の縮み（してる → している など）、半角の括弧、S^3 のような肩の数字、誤字を直す。
  - 日本語と英数字のあいだに半角の空白を入れる。
  - 助詞と読点だけの太字を外す（あれば）。
規則で直したあと、規則では合わない発言は OVERRIDE に書いた文で置き換える。
元の文字は git の履歴（この修正の前のコミット）と、その 1 は「…_原文写し_20261229.md」にある。

使い方:  python3 この.py          直す前と直した後を並べて表示するだけ（ファイルは変えない）
         python3 この.py --write  ファイルを書き換える（冒頭の一覧に 1 行足すので、2 回目は止まる）
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
P1 = "波の線形性と透過_共通のLと直積_結合係数_視野角_倍音_Geminiとの思考実験ログ_20261229.md"
P2 = "状態の更新というイベント_偏微分方程式との違い_閾値と不可逆_光速はどこで出るか_LC連鎖回路_S3の定常波_Geminiとの思考実験ログ_20261230.md"

HEAD_NOTE = "著者の発言は、誤字と誤変換を直し、句読点を補った。"

FINAL = ("です", "ます", "ません", "ました", "でした", "ですよ", "ますよ", "ですね", "ますね", "でしょう", "ください",
         "ますか", "ですか", "よ", "ね", "ない", "シンプル", "ここです", "飛躍しすぎ", "慎重に")

WORDS = [
    ("んーー", "んー"),
    ("スレッシホールド", "スレッショルド"),
    ("安易にすぎます", "安易に過ぎます"),
    ("ではなかったでしたっけ", "ではありませんでしたっけ"),
    ("同じくγで", "同じγで"),
    ("話されてたのが", "話されていたのが"),
    ("計算してたの思いだしました", "計算していたのを思い出しました"),
    ("あれれなんか変です", "あれれ、なんか変です"),
    ("そっか結合係数", "そうか、結合係数"),
    ("答えわかってますよ波ひとつでは", "答えがわかっていますよ。波ひとつでは"),
    ("共通な(つまり移動差ゼロ)の", "共通な（つまり移動差ゼロの）"),
    ("乗ってるって", "乗っていると"),
    ("同じこと言ってるだけで", "同じことを言っているだけで"),
    ("例え忘れてませんか", "例えを忘れていませんか"),
    ("到達してるんですね", "到達しているんですね"),
    ("決めてるんですか", "決めているんですか"),
    ("決めてるように", "決めているように"),
    ("見えてないですよね", "見えていないですよね"),
    ("導入してませんか", "導入していませんか"),
    ("周してるか", "周しているか"),
    ("わかってますよ", "わかっていますよ"),
    ("使ってます", "使っています"),
    ("失敗してます", "失敗しています"),
    ("予言されてますよね", "予言されていますよね"),
    ("ズルではないですか", "ずるではないですか"),
    ("自然では　これなら", "自然では。これなら"),
    ("分解能がある　N次元", "分解能がある。N次元"),
    ("どこにあるんですかね、周期性は", "どこにあるんですかね。周期性は"),
    ("割とシンプルですよね、関係の", "割とシンプルですよね。関係の"),
    ("存在してるように", "存在しているように"),
    ("間違ってない気が", "間違っていない気が"),
    ("自分の位置読めない", "自分の位置を読めない"),
    ("原点導入して", "原点を導入して"),
    ("連鎖振動回路作ってみては", "連鎖振動回路を作ってみては"),
]

# 規則では合わない発言。(ファイル, 「**著者**」の行番号): 直した発言
OVERRIDE = {}


def rule(text):
    out = []
    for line in text.split("\n"):
        if line.startswith("http") or line.startswith("（"):
            out.append(line)
            continue
        s = line
        for a, b in WORDS:
            s = s.replace(a, b)
        s = s.replace("(", "（").replace(")", "）")
        s = re.sub(r"S\^([123])", lambda m: "S" + "¹²³"[int(m.group(1)) - 1], s)
        s = s.replace("zn^2", "zn²").replace("ψ_i^2", "ψ_i²")
        s = re.sub(r"^んー(?![、？。ー])", "んー、", s)
        # 全角の空白 → 句点か読点
        parts = re.split(r"\s*　\s*", s)
        t = parts[0]
        for p in parts[1:]:
            if not p:
                continue
            if not t or t[-1] in "、。？！（":
                t += p
            elif t.endswith(FINAL):
                t += "。" + p
            else:
                t += "、" + p
        s = t
        s = re.sub(r"([？！])(?=[^\s？！）」。、])", r"\1 ", s)
        # 日本語と英数字のあいだの空白
        J = r"[ぁ-んァ-ヶー一-龥々]"
        A = r"[A-Za-z0-9α-ωΑ-ΩΔΣ∑¹²³]"
        s = re.sub(f"({J})({A})", r"\1 \2", s)
        s = re.sub(f"({A})({J})", r"\1 \2", s)
        s = s.rstrip("、")
        if s and s[-1] not in "。？！）":
            s += "。"
        s = s.replace("、。", "。").replace("。、", "。")
        out.append(s)
    return "\n".join(out)


def unbold(hits):
    def f(m):
        if re.fullmatch(r"[とやかがもこ、]{1,4}", m.group(1)):
            hits.append(m.group(1))
            return m.group(1)
        return m.group(0)
    return f


def main():
    write = "--write" in sys.argv
    for name in (P2, P1):
        src = HERE / name
        lines = src.read_text(encoding="utf-8").split("\n")
        starts = [i for i, l in enumerate(lines) if l == "**著者**"]
        n = 0
        for i in reversed(starts):
            end = i + 1
            while lines[end].strip():
                end += 1
            old = "\n".join(lines[i + 1:end])
            new = OVERRIDE.get((name, i + 1)) or rule(old)
            if new != old:
                n += 1
                if not write:
                    print(f"--- {name[:6]} {i + 1}\n- {old}\n+ {new}")
            lines[i + 1:end] = new.split("\n")
        text = "\n".join(lines)
        hits = []
        text = "\n".join(re.sub(r"\*\*(.+?)\*\*", unbold(hits), l) for l in text.split("\n"))
        heads = [l for l in text.split("\n")[:12] if l.startswith("- **校正・注釈**")]
        assert len(heads) == 1 and HEAD_NOTE not in heads[0], heads
        text = text.replace(heads[0], heads[0].rstrip("。") + "。" + HEAD_NOTE, 1)
        print(f"{name[:12]}…: 著者の発言 {len(starts)} 個のうち {n} 個を直した。助詞だけの太字 {len(hits)} 個 {hits}。$ の数 {text.count('$')}")
        if write:
            src.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
