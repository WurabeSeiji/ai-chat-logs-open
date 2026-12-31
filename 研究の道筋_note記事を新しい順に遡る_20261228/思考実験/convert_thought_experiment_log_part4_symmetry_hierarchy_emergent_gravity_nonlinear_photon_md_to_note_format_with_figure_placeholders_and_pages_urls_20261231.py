#!/usr/bin/env python3
"""Gemini との思考実験ログ（その 4：note の精読から、創発重力の検証、非線形光子と 2 成分の電子まで）を note 用の原稿に変換する。

変換の本体は、その 3 の convert_thought_experiment_log_part3_…_20261230.py（さらにその中で 12/29・12/30 の 2 本）を
そのまま読み込んで使う。読み込むファイルは変えない。この記録に固有の処理だけをここで行う。

  1. 図・図の説明・シミュレータへのリンク   → その 3 と同じ（図の位置の目印、GitHub Pages の URL）
  2. 本文中のリンク                          → 題名と URL が同じものは URL だけ、前の記録は note 記事の URL、
                                                そのほかのファイルは GitHub の URL
  3. この記録で新しく出てくる LaTeX の命令   → 走らせて「残った \\」に出たものを下の表に足す

使い方:
  python3 この.py
"""
import importlib.util
import re
import sys
from pathlib import Path
from urllib.parse import quote

HERE = Path(__file__).resolve().parent
P3 = HERE / "convert_thought_experiment_log_part3_localization_on_s3_without_harmonics_md_to_note_format_with_figure_placeholders_and_pages_urls_20261230.py"
SRC = HERE / "ノートの精読から_更新と読み出しの分離_時間も閉じている_対蹠点の自分の影_振幅と曲率半径の結合_創発重力の検証と反証_非線形光子と2成分の電子_Geminiとの思考実験ログ_20261231.md"
RAW = HERE / "Geminiとの会話の書き出し_ノートの精読分析_52往復_ブラウザから取得した原文_20261231.md"
FRAME = HERE / "note_front_and_back_matter_of_the_thought_experiment_log_with_gemini_part4_symmetry_hierarchy_emergent_gravity_nonlinear_photon_ja_v1.md"
OUT = HERE.parent / "note_thought_experiment_log_with_gemini_part4_symmetry_hierarchy_emergent_gravity_nonlinear_photon_two_component_electron_52_sections_ja_v1.md"
REPO = "https://github.com/WurabeSeiji/ai-chat-logs-open/blob/main/"
PAGES = "https://wurabeseiji.github.io/ai-chat-logs-open/interactive/"
SIMS = [
    ("8次元符号空間_時空と内部空間の対応_インタラクティブ図_Gemini作成_20261230.html",
     "eight_dimensional_signature_space_spacetime_r_t_and_internal_space_R_Q_interactive_visual.html"),
    ("非線形波動と創発重力の厳密検証シミュレータ_統合環境_emergent_gravity_workbench_Gemini作成_20261230.html",
     "emergent_gravity_workbench_nonlinear_wave_and_emergent_gravity_verification_simulator.html"),
    ("非線形光子と2成分ジグザグ電子の検証ワークベンチ_photon_zigzag_workbench_Gemini作成_20261231.html",
     "photon_zigzag_workbench_nonlinear_photon_and_two_component_zigzag_electron.html"),
]
DOCS = HERE.parent.parent / "docs" / "interactive"
PREV = {
    "倍音を作り込まずに": "https://note.com/kiharanoriaki/n/n096cc463e5ff",
    "状態の更新というイベント": "https://note.com/kiharanoriaki/n/n1ba8f28ed64e",
    "波の線形性と透過": "https://note.com/kiharanoriaki/n/ne0492f2ce460",
}

spec = importlib.util.spec_from_file_location("p3", P3)
p3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p3)
p2, base = p3.p2, p3.base

# ---------------------------------------------------------------- この記録で新しく出てくる記号と命令

# 花文字（\mathcal）と太字（\mathbf）。𝒜 と 𝟏 と同じ区画の文字で、note の画面で表示できる。
for _k in range(26):
    p3.CAL.setdefault(chr(65 + _k), chr(0x1D49C + _k))
p3.CAL.update({"B": "ℬ", "E": "ℰ", "F": "ℱ", "H": "ℋ", "I": "ℐ", "L": "ℒ", "M": "ℳ", "R": "ℛ"})     # この 8 文字は別の区画にある
for _k in range(26):
    p3.BOLD.setdefault(chr(65 + _k), chr(0x1D400 + _k))
    p3.BOLD.setdefault(chr(97 + _k), chr(0x1D41A + _k))
base.SYM.update({"emptyset": "∅", "hookrightarrow": "↪", "twoheadrightarrow": "↠", "mapsto": "↦", "oplus": "⊕",
                 "subset": "⊂", "supset": "⊃", "Vert": "‖", "dim": "dim", "lim": "lim"})
base.FUNCS.update({"dim", "lim"})
base.BB.update({"CP": "ℂP", "RP": "ℝP", "H": "ℍ", "O": "𝕆", "Z": "ℤ", "C": "ℂ", "R": "ℝ"})
_p3_rewrite = p3.rewrite


def rewrite(s):
    """その 3 の rewrite が知らない命令を、先に知っている形へ直す。"""
    s = re.sub(r"\\displaystyle\s*", "", s)
    s = re.sub(r"\\(?:vert|mid)(?![a-zA-Z])(?:\{\})?", "|", s)
    s = re.sub(r"\\Vert\{\}", r"\\Vert ", s)
    s = re.sub(r"\\bmod(?![a-zA-Z])", r"\\ \\mathrm{mod}\\ ", s)
    s = s.replace("\\widetilde{\\mathrm{Gr}}", "\\mathrm{G}\\tilde{r}")      # 向きつきグラスマン多様体。チルダは 1 文字にしか載せられない
    s = s.replace("\\mathrm{s^{-1}}", "\\mathrm{s}^{-1}").replace("\\mathrm{eV\\,s}", "\\mathrm{eV}\\,\\mathrm{s}")      # 単位の中の肩つきと空き
    s = s.replace("\\mathscr", "\\mathcal").replace("\\widetilde", "\\tilde")
    out, i = [], 0
    while True:                                     # 太字の中身が 1 文字でないもの（式や語）は、太字にせず中身だけ残す
        j = s.find("\\mathbf{", i)
        if j < 0:
            break
        a, k = base._group(s, j + len("\\mathbf"))
        out.append(s[i:j])
        out.append(s[j:k] if a in p3.BOLD else "{" + a + "}")
        i = k
    return _p3_rewrite("".join(out) + s[i:])


p3.rewrite = rewrite      # その 3 の tex と rewrite は、この名前を呼ぶ


def link(m):
    text, target = m.group(1), m.group(2)
    if target.startswith("http"):
        return target if text == target else text + "（" + target + "）"
    note = next((v for k, v in PREV.items() if target.startswith(k)), None)
    if note:
        return text + " " + note + " "
    assert (HERE / target).exists(), target
    return text + " " + REPO + quote(str(HERE.relative_to(HERE.parent.parent) / target)) + " "


def pre(lines):
    out = []
    sims = dict(SIMS)
    for n, l in enumerate(lines):
        l = re.sub(r"\*\*([^*]+?):\*\*", r"**\1**:", l)     # 太字を半角コロンの前で閉じる
        m = re.match(r"^!\[(.*)\]\((.+)\)$", l)
        if m:
            assert (HERE / m.group(2)).exists(), m.group(2)
            out.append("【図をここに入れる】" + m.group(2))
            nxt = next((x for x in lines[n + 1:] if x.strip()), "")
            assert nxt.startswith("*図："), nxt[:40]
            continue
        m = re.match(r"^\*(図：.*)\*$", l)
        if m:
            out.append("（" + m.group(1) + "）")
            continue
        m = re.match(r"^- シミュレータ本体：\[(.+?)\]\((.+?)\)（.*）$", l)
        if m:
            page = sims.pop(m.group(2))
            assert (DOCS / page).read_bytes() == (HERE / m.group(2)).read_bytes(), page   # 複製が元と同じ
            out.append("シミュレータ（リンクを開くと、ブラウザの中でそのまま動きます）：")
            out.append(PAGES + page)
            continue
        l = re.sub(r"\[([^\[\]]+?)\]\(([^()\s]+)\)", link, l)
        assert "](" not in l, l
        out.append(l)
    assert not sims, sims
    return out


def keep_numbers(lines):
    """番号つきの行のうち、note に貼ると番号が 1 から振り直されてしまうものを、リストにしない書き方（「2\\. 」）に直す。

    note は「数字. 」で始まる行を番号つきリストにし、番号をいつも 1 から振る。Gemini の小見出し（「2. …」が 1 行だけ）や、
    間に段落をはさんで続く番号は、そのまま貼ると全部「1.」になる。続いた行が 1, 2, 3, … と 2 行以上並ぶものだけをリストに残す。
    """
    out, code, i = list(lines), False, 0
    num = re.compile(r"^(\s*)(\d+)\. ")
    while i < len(out):
        if out[i].strip() == "```":
            code = not code
        m = None if code else num.match(out[i])
        if not m:
            i += 1
            continue
        ind, idx, nums, j = m.group(1), [i], [int(m.group(2))], i + 1
        while j < len(out):                         # 同じ字下げの番号つきの行を、すぐ下に続く字下げの行（入れ子の箇条書き）を飛ばして集める。空行があれば、そこでかたまりは終わる（note はそこでリストを切る）
            mj = num.match(out[j])
            if mj and mj.group(1) == ind:
                idx.append(j)
                nums.append(int(mj.group(2)))
            elif out[j].startswith(ind + " ") and out[j].strip():
                pass
            else:
                break
            j += 1
        if not (len(nums) >= 2 and nums == list(range(1, len(nums) + 1))):
            for k in idx:
                out[k] = num.sub(lambda mm: mm.group(1) + mm.group(2) + "\\. ", out[k])
        i = idx[-1] + 1
    return out


def paste_safe(body):
    """note の編集画面に貼ると起きる崩れを避ける処理をまとめたもの（その 1・その 2 の変換プログラムから呼ぶ）。

    1. 1 行だけの番号つきの行は、番号が「1.」に振り直されるので逃がす（keep_numbers）。
    2. 箇条書きの項目の続きの段落（空行のあとの字下げの行）は、字下げを外す（リストの先頭の項目が消えるのを避ける）。
    3. 1 個だけの星は星の演算子（∗、U+2217）に直す。文中のバッククォートは外す。
    4. 助詞と読点だけの太字、「」の外に残ったつなぎの言葉だけの太字は、太字を外す。
    5. 文字のすぐあとで（…）から始まる太字は、（…）を太字の外に出す。
    """
    def loose(m):
        s, a, b = m.group(1), m.string[m.start() - 1:m.start()], m.string[m.end():m.end() + 1]
        if re.fullmatch(r"[とやかがもこ、]{1,4}", s) or a == "」" or (b == "「" and re.match(r"[ぁ-ん]", s)):
            return s
        return m.group(0)
    body = [l if l.strip() == "```" else re.sub(r"\*\*(.+?)\*\*", loose, l) for l in body]
    body = keep_numbers(body)
    # 5. 文字のすぐあとで（…）から始まる太字は、開きの記号が太字として読まれず、記号のまま残る。（…）を太字の外に出す。
    def paren(m):
        before = m.string[m.start() - 1:m.start()]
        mm = re.match(r"（([^（）]*)）(.+)", m.group(1))
        if mm and before.strip():
            return "（" + mm.group(1) + "）**" + mm.group(2) + "**"
        return m.group(0)
    body = [l if l.strip() == "```" else re.sub(r"\*\*(.+?)\*\*", paren, l) for l in body]
    code = False
    for k, l in enumerate(body):
        if l.strip() == "```":
            code = not code
        elif not code and k and body[k - 1].strip() == "" and l.startswith(" ") and l.strip() and not re.match(r"\s*(- |\d+\\?\. )", l):
            body[k] = l.lstrip(" ")
    body = [re.sub(r"(?<!\*)\*(?!\*)", "∗", l) for l in body]
    return [l if l.strip() == "```" else l.replace("`", "") for l in body]


def main():
    src = SRC.read_text(encoding="utf-8").split("\n")
    assert src[0].startswith("# "), src[0]
    body = pre(src[1:])
    body = base.join_display_math(body)
    body = base.convert_tables(body)
    body = [base.convert_math(l) for l in body]
    body = [base.convert_bold(l) for l in body]
    # 「」の外に残った、つなぎの言葉だけの太字（」**と**「 や 」**という見立ては…が、**「 など）は太字を外す。
    # 「」入りの太字を分けた残りで、そこだけ太いと読みにくい。助詞と読点だけの太字も外す。
    def loose(m):
        s, a, b = m.group(1), m.string[m.start() - 1:m.start()], m.string[m.end():m.end() + 1]
        if re.fullmatch(r"[とやかがもこ、]{1,4}", s) or a == "」" or (b == "「" and re.match(r"[ぁ-ん]", s)):
            return s
        return m.group(0)
    body = [l if l.strip() == "```" else re.sub(r"\*\*(.+?)\*\*", loose, l) for l in body]
    body = [p2.heading(l) for l in body]
    body = p2.unquote(body)
    body = keep_numbers(body)
    # 箇条書きの項目の続きの段落（空行のあとの字下げの行）は、字下げを外して地の段落にする。
    # note に貼ると、続きの段落を持つ項目がリストの先頭にあるとき、その項目が丸ごと消える（下書きとの突き合わせで 5 か所見つかった）。
    code = False
    for k, l in enumerate(body):
        if l.strip() == "```":
            code = not code
        elif not code and k and body[k - 1].strip() == "" and l.startswith(" ") and l.strip() and not re.match(r"\s*(- |\d+\\?\. )", l):
            body[k] = l.lstrip(" ")
    # 複素共役の肩の星（z^*）は、note に貼ると斜体の記号と読まれて消え、太字も崩す。星の演算子（∗、U+2217）に直す。
    # 斜体（*…*）は note に無いので、記号を外す。
    body = [re.sub(r"(?<!\*)\*([^*\n]+?)\*(?!\*)", r"\1", l.replace("^*", "∗")) for l in body]
    assert not any("*" in l.replace("**", "") for l in body), [l[:60] for l in body if "*" in l.replace("**", "")][:5]
    # 文中のコード書き（`tri` など）のバッククォートは、note に貼ると記号のまま文字として見える（下書きで 140 個）。記号だけ外す。
    # コードブロックの枠（``` だけの行）はそのまま残す。
    body = [l if l.strip() == "```" else l.replace("`", "") for l in body]
    text = "\n".join(body).strip("\n")
    frame = FRAME.read_text(encoding="utf-8")
    url = lambda p: REPO + quote(str(p.relative_to(HERE.parent.parent)))
    keys = [("<<<URL_MD>>>", url(SRC)), ("<<<URL_RAW>>>", url(RAW))] + [("<<<URL_SIM%d>>>" % (k + 1), PAGES + page) for k, (_, page) in enumerate(SIMS)]
    for key, val in keys:
        assert frame.count(key) == 1, key
        frame = frame.replace(key, val)
    assert frame.count("<<<BODY>>>") == 1
    result = frame.replace("<<<BODY>>>", text)
    assert "\u20d7" not in result       # 矢印の結合文字は note で豆腐になる
    OUT.write_text(result, encoding="utf-8")

    rl = result.split("\n")
    print("書き出し:", OUT.name)
    print("文字数:", len(result), "行数:", len(rl))
    print("残った $ :", result.count("$"))
    print("残った \\ :", sorted(set(re.findall(r"\\[a-zA-Z,;!]+|\^\{|_\{", result))))
    print("残った { } :", sum(1 for l in rl if re.search(r"[{}]", l)))
    print("残った表の行:", [l[:40] for l in rl if re.match(r"(?:>\s?)?\s*\|", l)])
    print("残った引用の枠:", sum(1 for l in rl if l.startswith(">")))
    spans = [m.group(1) for l in rl for m in re.finditer(r"\*\*(.+?)\*\*", l)]
    print("太字:", len(spans), "「」入りの太字:", sum(1 for c in spans if "「" in c or "」" in c),
          "約物で終わる太字:", sum(1 for c in spans if c[-1] in "：。、？！）」』】"))
    print("大見出し:", sum(1 for l in rl if l.startswith("## ")), "小見出し:", sum(1 for l in rl if l.startswith("### ")))
    print("著者:", result.count("**著者**"), "Gemini:", result.count("**Gemini**"))
    print("図を入れる場所:", sum(1 for l in rl if l.startswith("【図をここに入れる】")))
    print("コードブロックの枠:", sum(1 for l in rl if l == "```"), "枠の中の最長の行（全角換算）:",
          max(p2._width(l) for l in "\n".join(re.findall(r"```\n(.*?)\n```", result, flags=re.S)).split("\n")))
    print("シミュレータの URL:", result.count(PAGES))
    print("本文に出てくる文字のうち、これまでの記事に無い記号:", "".join(sorted(set(re.findall(r"[^\u0000-\u00ff\u3000-\u30ff\u4e00-\u9fff\uff00-\uffef]", result)))))


if __name__ == "__main__":
    sys.exit(main())
