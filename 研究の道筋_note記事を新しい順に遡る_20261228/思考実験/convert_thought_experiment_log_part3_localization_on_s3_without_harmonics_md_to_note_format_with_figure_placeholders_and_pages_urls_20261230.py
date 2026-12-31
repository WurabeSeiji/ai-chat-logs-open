#!/usr/bin/env python3
"""Gemini との思考実験ログ（その 3：倍音を作り込まずに S³ で局在を作る機構）を note 用の原稿に変換する。

変換の本体（表→箇条書き、LaTeX→Unicode、太字の規則）は 12/29 の
convert_thought_experiment_log_with_gemini_md_to_note_format_…_20261229.py を、
注釈のコードブロック化と 30 文字の折り返しは 12/30 の
convert_thought_experiment_log_part2_…_20261230.py を、そのまま読み込んで使う。
この記録に固有の処理だけをここで行う（読み込む 2 本のファイルは変えない）。

  1. 図（![説明](ファイル)）   → 「【図をここに入れる】ファイル名」（note では画像を手で入れる）
  2. 図の説明（*図：…*）        → 斜体の記号を外す
  3. シミュレータへのリンク     → GitHub Pages の URL（開くとそのまま動く）をその場に書く
  4. 前の記録へのリンク         → これまでの note 記事の URL
  5. 引用の枠（注釈）          → コードブロックに直し、30 文字程度で折り返す
  6. この記録で新しく出てくる LaTeX の命令（\\tilde、\\operatorname、\\binom、\\xrightarrow など）

使い方:
  python3 この.py
"""
import importlib.util
import re
import sys
from pathlib import Path
from urllib.parse import quote

HERE = Path(__file__).resolve().parent
P2 = HERE / "convert_thought_experiment_log_part2_update_events_lc_chain_s3_md_to_note_format_with_figure_placeholders_20261230.py"
SRC = HERE / "倍音を作り込まずにS3で局在を作る機構_線形和と側波帯_スカーミオン型とQボール型_3ノードの曲率_符号は読み出し_Geminiとの思考実験ログ_20261230.md"
FRAME = HERE / "note_front_and_back_matter_of_the_thought_experiment_log_with_gemini_part3_localization_on_s3_without_harmonics_ja_v1.md"
OUT = HERE.parent / "note_thought_experiment_log_with_gemini_part3_localization_on_s3_without_harmonics_nonlinear_skyrmion_qball_three_node_curvature_23_sections_ja_v1.md"
REPO = "https://github.com/WurabeSeiji/ai-chat-logs-open/blob/main/"
PAGES = "https://wurabeseiji.github.io/ai-chat-logs-open/interactive/"
# シミュレータ（この記録のフォルダのファイル名 → docs/interactive に置いた複製の名前）。記録に出てくる順。
SIMS = [
    ("S3局在定常波シミュレータ_次数0から8_複素係数9個_Gemini作成_20261230.html",
     "s3_localized_standing_wave_orders_0_to_8_nine_complex_coefficients_simulator.html"),
    ("S3上の局在定常波_ユークリッド空間への写像ビューア_Gemini作成_20261230.html",
     "s3_localized_standing_wave_mapping_to_euclidean_space_viewer.html"),
    ("S3局在定常波_3D高さ表現と側波帯の比較ビューア_Gemini作成_20261230.html",
     "s3_localized_standing_wave_3d_height_and_sideband_comparison_viewer.html"),
    ("S3非線形定常波シミュレータ_曲率半径Rの変動とゲージの歪み_見かけの倍音と意図的倍音_Gemini作成_20261230.html",
     "s3_nonlinear_standing_wave_radius_variation_gauge_distortion_apparent_vs_intended_harmonics_simulator.html"),
    ("S3スカーミオンとS3Qボールの時間発展シミュレータ_Gemini作成_20261230.html",
     "s3_skyrmion_and_s3_qball_time_evolution_simulator.html"),
]
DOCS = HERE.parent.parent / "docs" / "interactive"
# 前の記録（md のファイル名の先頭 → note 記事の URL）
PREV = {
    "状態の更新というイベント": "https://note.com/kiharanoriaki/n/n1ba8f28ed64e",
    "波の線形性と透過": "https://note.com/kiharanoriaki/n/ne0492f2ce460",
}

spec = importlib.util.spec_from_file_location("p2", P2)
p2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p2)
base = p2.base

# ---------------------------------------------------------------- 本体が知らない記号と命令を足す

base.SYM.update({
    "lambda": "λ", "Omega": "Ω", "zeta": "ζ", "Gamma": "Γ", "Sigma": "Σ",
    "ge": "≥", "nabla": "∇", "triangle": "△", "prec": "≺", "nprec": "⊀", "setminus": "∖",
    "uparrow": "↑", "downarrow": "↓", "lesssim": "≲", "gtrsim": "≳", "ldots": "…", "prod": "Π",
    "min": "min", "cot": "cot", "arg": "arg", "ln": "ln",
})
base.FUNCS.update({"min", "cot", "arg", "ln"})
base.SUB.update(dict(zip("aeoxr", "ₐₑₒₓᵣ")))
base.SUP.update({"n": "ⁿ", "i": "ⁱ"})
_orig_sub = base._sub


def _sub(x):
    """結合文字の付いた添字（x̃ など）は、うしろの文字とつながって見えないように括弧でくくる。"""
    r = _orig_sub(x)
    return "_(" + r[1:] + ")" if r.startswith("_") and not r.startswith("_(") and any(c in base.MARKS for c in r) else r


base._sub = _sub
# 結合文字（チルダ・上の点・上の 2 点）と新しい下付き文字を、「文字 1 つ」の判定に入れる
base.MARKS = base.MARKS + "\u0303\u0307\u0308"
base.SCRIPTS = "′₀-₉ᵢⱼₙₖₘₛₜₐₑₒₓᵣ⁰¹²³⁴-⁹ⁿⁱᵀᴺ" + base.MARKS
_LET = r"A-Za-zα-ωΑ-Ωϕℏℓ𝒜ℰ"
_TAIL = r"(?:[" + base.SCRIPTS + r"]|_[A-Za-z0-9]+)*"       # 添字（E_FB、ℓ_Q のように下付き文字に直せないものを含む）
base.SIMPLE = re.compile(r"[0-9√_" + _LET + base.SCRIPTS + r"]+")
base.ATOM = re.compile(r"(?:[0-9.]+|√[0-9]+|√?d?[" + _LET + r"]|\|[^|\s]+\|)" + _TAIL)

CAL = {"A": "𝒜", "E": "ℰ"}
BOLD = {"1": "𝟏"}
ACCENT = {"tilde": "\u0303", "dot": "\u0307", "ddot": "\u0308"}
_orig_tex = base.tex


def rewrite(s):
    """本体の tex が知らない命令を、知っている形か、そのまま通る文字に書き換える。"""
    out, i = [], 0
    while i < len(s):
        m = re.match(r"\\([a-zA-Z]+)", s[i:])
        if not m:
            out.append(s[i])
            i += 1
            continue
        name, j = m.group(1), i + m.end()
        if name in ACCENT:
            a, j = base._group(s, j)
            a = tex(a)
            assert len(a) == 1, (name, a)
            out.append(a + ACCENT[name])
        elif name in ("lvert", "langle"):           # |U₄| や ⟨zᵢ|zⱼ⟩ の左の括弧のあとに空白を残さない
            out.append("|" if name == "lvert" else "⟨")
            while j < len(s) and s[j] == " ":
                j += 1
        elif name == "vec":                         # 矢印の結合文字（U+20D7）は note の画面で豆腐になるので、矢印を付けない
            a, j = base._group(s, j)
            out.append("{" + rewrite(a) + "}")
        elif name == "mathcal":
            a, j = base._group(s, j)
            out.append(CAL[a])
        elif name == "mathbf":
            a, j = base._group(s, j)
            out.append(BOLD[a])
        elif name == "operatorname":
            a, j = base._group(s, j)
            rest = s[j:]
            glue = "" if rest[:1] in ("(", " ", "") or rest.startswith(("\\left", "\\big")) else "\\ "
            out.append("\\mathrm{" + a + "}" + glue)
        elif name == "binom":
            a, j = base._group(s, j)
            b, j = base._group(s, j)
            out.append("\\mathrm{C}(" + rewrite(a) + ", " + rewrite(b) + ")")
        elif name == "xrightarrow":
            a, j = base._group(s, j)
            out.append("\\to〔" + rewrite(a) + "〕")
        elif name == "pmod":
            a, j = base._group(s, j)
            out.append("\\ (\\mathrm{mod}\\ " + rewrite(a) + ")")
        else:
            out.append(s[i:j])
        i = j
    return "".join(out)


def tex(s):
    return _orig_tex(rewrite(s))


base.tex = tex      # 本体の tex は自分自身を base.tex の名前で呼ぶので、入れ子の中でも書き換えが効く

# ---------------------------------------------------------------- この記録に固有の前処理


def url(name):
    rel = HERE.relative_to(HERE.parent.parent) / name
    return REPO + quote(str(rel))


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
        m = re.match(r"^- \*\*(前の記録|その前の記録)\*\*：\[(.+?)\]\((.+?)\)(.*)$", l)
        if m:
            note = next(v for k, v in PREV.items() if m.group(3).startswith(k))
            out.append("- **" + m.group(1) + "**：" + m.group(2) + " " + note + " " + m.group(4))
            continue
        assert "](" not in l, l
        out.append(l)
    assert not sims, sims
    return out


def main():
    src = SRC.read_text(encoding="utf-8").split("\n")
    assert src[0].startswith("# "), src[0]
    body = pre(src[1:])
    body = base.join_display_math(body)
    body = base.convert_tables(body)
    body = [base.convert_math(l) for l in body]
    body = [base.convert_bold(l) for l in body]
    body = [p2.heading(l) for l in body]
    body = p2.unquote(body)
    # 2026-12-31 追加。note の編集画面に貼ると起きる崩れを避ける（その 4 の下書きで見つけ、公開済みのこの記事にも起きていた）。
    #   1. 1 行だけの番号つきの行は、番号が「1.」に振り直される（29 か所）。その 4 の変換プログラムの keep_numbers で逃がす。
    #   2. 1 行に 2 個ある星（λ_* … λ_*）は斜体の記号と読まれて消える（約 22 か所）。星の演算子（∗、U+2217）に直す。
    #   3. 箇条書きの項目の続きの段落（空行のあとの字下げの行）は、字下げを外す。
    #   4. 文中のバッククォートは記号のまま見えるので外す。
    import importlib.util
    p4file = next(HERE.glob("convert_thought_experiment_log_part4_*_20261231.py"))
    spec = importlib.util.spec_from_file_location("p4", p4file)
    p4 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p4)
    body = p4.keep_numbers(body)
    code = False
    for k, l in enumerate(body):
        if l.strip() == "```":
            code = not code
        elif not code and k and body[k - 1].strip() == "" and l.startswith(" ") and l.strip() and not re.match(r"\s*(- |\d+\\?\. )", l):
            body[k] = l.lstrip(" ")
    body = [re.sub(r"(?<!\*)\*(?!\*)", "∗", l) for l in body]
    body = [l if l.strip() == "```" else l.replace("`", "") for l in body]
    text = "\n".join(body).strip("\n")
    frame = FRAME.read_text(encoding="utf-8")
    keys = [("<<<URL_MD>>>", url(SRC.name))] + [("<<<URL_SIM%d>>>" % (k + 1), PAGES + page) for k, (_, page) in enumerate(SIMS)]
    for key, val in keys:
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


if __name__ == "__main__":
    sys.exit(main())
