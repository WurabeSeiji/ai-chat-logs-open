#!/usr/bin/env python3
"""Gemini との思考実験ログ（その 2：状態の更新というイベント、LC 連鎖回路、S³ の定常波）を note 用の原稿に変換する。

変換の本体（表→箇条書き、LaTeX→Unicode、太字の規則）は、前回の
convert_thought_experiment_log_with_gemini_md_to_note_format_…_20261229.py をそのまま使う。
この記録に固有の処理だけをここで行う。

  1. 図（![説明](ファイル)）   → 「【図をここに入れる】ファイル名」と説明の 2 行（note では画像を手で入れる）
  2. 図の説明（*図：…*）        → 斜体の記号を外す
  3. シミュレータへのリンク     → GitHub の URL
  4. 前の記録へのリンク         → 前回の note 記事の URL
  5. 引用の枠（注釈）          → コードブロック（``` の枠）に直す
  6. 見出し                    → 節（## n.）を大見出しのまま残す（目次に 21 節と付録が並ぶ）

使い方:
  python3 この.py
"""
import importlib.util
import re
import unicodedata
import sys
from pathlib import Path
from urllib.parse import quote

HERE = Path(__file__).resolve().parent
BASE = HERE / "convert_thought_experiment_log_with_gemini_md_to_note_format_tables_to_lists_latex_to_unicode_bold_rules_20261229.py"
SRC = HERE / "状態の更新というイベント_偏微分方程式との違い_閾値と不可逆_光速はどこで出るか_LC連鎖回路_S3の定常波_Geminiとの思考実験ログ_20261230.md"
FRAME = HERE / "note_front_and_back_matter_of_the_thought_experiment_log_with_gemini_part2_update_events_lc_chain_s3_ja_v1.md"
OUT = HERE.parent / "note_thought_experiment_log_with_gemini_part2_update_events_pde_threshold_speed_of_light_lc_chain_s3_standing_wave_21_sections_ja_v1.md"
LC = "LC連鎖振動回路_離散位相の進行波シミュレータ_Gemini作成_20261230.html"
S1 = "S1大円上の複素波シミュレータ_実効半径Reffと位相ゲージの比較_Gemini作成_20261230.html"
PREV_NOTE = "https://note.com/kiharanoriaki/n/ne0492f2ce460"
REPO = "https://github.com/WurabeSeiji/ai-chat-logs-open/blob/main/"
# シミュレータは GitHub Pages（docs フォルダ）に複製を置いてあり、リンクを開くとそのまま動く。
# blob の URL では HTML のソースが表示されるだけなので、記事にはこちらを載せる。
PAGES = "https://wurabeseiji.github.io/ai-chat-logs-open/interactive/"
PAGES_LC = "lc_chain_discrete_phase_travelling_wave_simulator.html"
PAGES_S1 = "s1_complex_wave_effective_radius_vs_phase_gauge_simulator.html"

spec = importlib.util.spec_from_file_location("base", BASE)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

# 前回の変換の本体が知らない記号を足す（本体のファイルは変えない）
base.SYM.update({
    "eta": "η", "epsilon": "ε", "vartheta": "ϑ", "tau": "τ", "Lambda": "Λ", "ell": "ℓ",
    "leftrightarrow": "↔", "iff": "⟺", "perp": "⊥", "oint": "∮", "ll": "≪", "gg": "≫",
    "le": "≤", "equiv": "≡", "div": "÷", "tanh": "tanh",
})
base.SKIP.update({"bigl", "bigr"})
base.BB.update({"RP": "ℝℙ"})
base.FUNCS.add("tanh")
base.SUB["−"] = "₋"                      # V_{n-1} → Vₙ₋₁
LITERAL = {"\\mathcal{A}": "𝒜", "\\ddot{V}": "V\u0308"}   # 本体に無い命令は、先に文字へ置き換える


def url(name):
    rel = HERE.relative_to(HERE.parent.parent) / name
    return REPO + quote(str(rel))


def pre(lines):
    out = []
    for n, l in enumerate(lines):
        l = re.sub(r"\*\*([^*]+?):\*\*", r"**\1**:", l)     # 太字を半角コロンの前で閉じる
        m = re.match(r"^!\[(.*)\]\((.+)\)$", l)
        if m:
            assert (HERE / m.group(2)).exists(), m.group(2)
            out.append("【図をここに入れる】" + m.group(2))
            nxt = next((x for x in lines[n + 1:] if x.strip()), "")
            if not nxt.startswith("*図："):                   # 説明の行が続かない図には、代わりの説明を付ける
                out.append("")
                out.append("（図：" + m.group(1) + "）")
            continue
        m = re.match(r"^\*(図：.*)\*$", l)
        if m:
            out.append("（" + m.group(1) + "）")
            continue
        m = re.match(r"^- シミュレータ本体：\[(.+?)\]\((.+?)\)（.*）$", l)
        if m:
            out.append("（シミュレータは、記事の末尾のリンクを開くとそのまま動きます）")
            continue
        m = re.match(r"^- \*\*前の記録\*\*：\[(.+?)\]\((.+?)\)(.*)$", l)
        if m:
            out.append("- **前の記録**：" + m.group(1) + " " + PREV_NOTE + " " + m.group(3))
            continue
        assert "](" not in l, l
        for k, v in LITERAL.items():
            l = l.replace(k, v)
        out.append(l)
    return out


WRAP = 30  # コードブロックの中の 1 行の長さ（全角の文字数。半角は 0.5 文字と数える）
NO_HEAD = set("、。，．）」』】〉》］｝・：；？！ー〜…‥)]},.:;?!")  # 行の頭に置かない文字
NO_TAIL = set("（「『【〈《［｛([{")  # 行の末尾に置かない文字


def _wide(ch):
    return unicodedata.east_asian_width(ch) in ("W", "F")


def _width(s):
    return sum(1.0 if _wide(c) else 0.5 for c in s)


def _tokens(s):
    """全角の文字は 1 文字ずつ、半角の文字の並び（英単語・数・式）は空白までを 1 つにまとめる。"""
    out, buf = [], ""
    for c in s:
        if _wide(c) or c == " ":
            if buf:
                out.append(buf)
                buf = ""
            out.append(c)
        else:
            buf += c
    if buf:
        out.append(buf)
    return out


def wrap(line):
    """コードブロックの中の 1 行を、WRAP 文字程度で折り返す。
    note のコードブロックは長い行を折り返さず横スクロールにするので、こちらで改行を入れる。
    箇条書きと字下げした式は、続きの行を同じ深さまで字下げする。"""
    m = re.match(r"^([ 　]*(?:- |\d+\. )?)", line)
    head = m.group(1)
    rest = line[len(head):]
    indent = re.match(r"^[ 　]*", head).group(0) + ("  " if head.strip() else "")
    out, cur, first = [], "", True
    toks = _tokens(rest)
    for i, t in enumerate(toks):
        prefix = head if first else indent
        limit = WRAP - _width(prefix)
        if cur and _width(cur) + _width(t) > limit and t[0] not in NO_HEAD and t != " ":
            carry = ""
            while cur and cur[-1] in NO_TAIL:
                carry = cur[-1] + carry
                cur = cur[:-1]
            out.append((prefix + cur).rstrip())
            first = False
            cur = carry + t
        else:
            cur += t
    out.append(((head if first else indent) + cur).rstrip())
    return out


def unquote(lines):
    """引用の枠（> で始まる行）を、コードブロック（``` で囲んだ枠）に直す。
    note に貼ると引用の枠は落ちるが、コードブロックは枠として残り、本文と区別できる。
    コードブロックの中では太字の記号がそのまま見えてしまうので、** は外す。"""
    out, inside = [], False
    for l in lines:
        if l.startswith(">"):
            body = l[2:] if l.startswith("> ") else l[1:]
            if not inside:
                assert body.startswith(("【精査】", "【誤り】")), body[:30]   # 【誤り】はその 1 の注釈（2026-12-31）
                out.append("```")
                inside = True
            assert "```" not in body
            out.extend(wrap(body.replace("**", "")))
        else:
            if inside:
                while out and out[-1] == "":
                    out.pop()
                out.append("```")
                if l != "":
                    out.append("")
                inside = False
            out.append(l)
    assert not inside
    return out


def heading(line):
    if line.startswith("### "):
        return "■ " + line[4:]
    return line


def main():
    src = SRC.read_text(encoding="utf-8").split("\n")
    assert src[0].startswith("# "), src[0]
    body = pre(src[1:])
    body = base.join_display_math(body)
    body = base.convert_tables(body)
    body = [base.convert_math(l) for l in body]
    body = [base.convert_bold(l) for l in body]
    body = [heading(l) for l in body]
    body = unquote(body)
    # 2026-12-31 追加。note の編集画面に貼ると起きる崩れを避ける（その 4 の変換プログラムの paste_safe）。
    import importlib.util as _iu
    _f = next(Path(__file__).resolve().parent.glob("convert_thought_experiment_log_part4_*_20261231.py"))
    _spec = _iu.spec_from_file_location("p4", _f)
    _p4 = _iu.module_from_spec(_spec)
    _spec.loader.exec_module(_p4)
    body = _p4.paste_safe(body)
    text = "\n".join(body).strip("\n")
    # 読み違えやすい形を直す：√LC → √(LC)、√ε₀μ₀ → √(ε₀μ₀)、| z₁| → |z₁|
    text = re.sub(r"√(LC|mk)", r"√(\1)", text)
    text = text.replace("(√(LC))", "√(LC)").replace("(√(mk))", "√(mk)")
    text = re.sub(r"\| (d?[zm])", r"|\1", text)
    text = text.replace("√ε₀μ₀", "√(ε₀μ₀)")
    frame = FRAME.read_text(encoding="utf-8")
    for key, val in (("<<<URL_MD>>>", url(SRC.name)), ("<<<URL_LC>>>", PAGES + PAGES_LC), ("<<<URL_S1>>>", PAGES + PAGES_S1)):
        assert frame.count(key) == 1, key
        frame = frame.replace(key, val)
    assert frame.count("<<<BODY>>>") == 1
    result = frame.replace("<<<BODY>>>", text)
    OUT.write_text(result, encoding="utf-8")

    rl = result.split("\n")
    print("書き出し:", OUT.name)
    print("文字数:", len(result), "行数:", len(rl))
    print("残った $ :", result.count("$"))
    print("残った \\ :", re.findall(r"\\[a-zA-Z]+", result))
    print("残った表の行:", [l[:40] for l in rl if re.match(r"(?:>\s?)?\s*\|", l)])
    spans = [m.group(1) for l in rl for m in re.finditer(r"\*\*(.+?)\*\*", l)]
    print("太字:", len(spans), "「」入りの太字:", sum(1 for c in spans if "「" in c or "」" in c),
          "約物で終わる太字:", sum(1 for c in spans if c[-1] in "：。、？！）」』】"))
    print("大見出し:", sum(1 for l in rl if l.startswith("## ")), "小見出し:", sum(1 for l in rl if l.startswith("### ")))
    print("著者:", result.count("**著者**"), "Gemini:", result.count("**Gemini**"))
    print("図を入れる場所:", sum(1 for l in rl if l.startswith("【図をここに入れる】")))


if __name__ == "__main__":
    sys.exit(main())
