#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Gemini との思考実験ログ（md）を、note.com で表示できる書式の md に変換する。

  入力 : 波の線形性と透過_…_Geminiとの思考実験ログ_20261229.md（数式は LaTeX、表あり）
  入力 : note_front_and_back_matter_…_ja_v1.md（冒頭の導入と末尾のリンク。「<<<BODY>>>」の行に本文が入る）
  出力 : ../note_thought_experiment_log_with_gemini_…_ja_v1.md

中身（文面）は変えない。変えるのは書式だけ：
  1. 表            → 箇条書き（1 列目を親、残りの列を「見出し：値」の子にする）
  2. LaTeX の数式  → Unicode の平文（独立した式は全角空白で字下げした行）
  3. 太字          → 「」を含む太字は太字を外す。約物で終わる太字は約物を外に出す
  4. 見出し        → 編を ##、節を ###、節の中の小見出しを「■」の行にする

使い方:
  python3 この.py            # 変換して書き出し、確認の数字を表示
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "波の線形性と透過_共通のLと直積_結合係数_視野角_倍音_Geminiとの思考実験ログ_20261229.md"
FRAME = HERE / "note_front_and_back_matter_of_the_thought_experiment_log_with_gemini_ja_v1.md"
OUT = HERE.parent / "note_thought_experiment_log_with_gemini_linearity_of_waves_direct_product_viewing_angle_hierarchy_80_sections_ja_v1.md"

# ---------------------------------------------------------------- 数式

SYM = {
    "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "varepsilon": "ε", "theta": "θ",
    "kappa": "κ", "mu": "μ", "nu": "ν", "xi": "ξ", "pi": "π", "rho": "ρ", "sigma": "σ",
    "phi": "φ", "varphi": "ϕ", "chi": "χ", "psi": "ψ", "omega": "ω",
    "Delta": "Δ", "Phi": "Φ", "Psi": "Ψ",
    "cos": "cos", "sin": "sin", "tan": "tan", "cosh": "cosh", "sinh": "sinh",
    "log": "log", "exp": "exp", "det": "det", "max": "max",
    "neq": "≠", "times": "×", "otimes": "⊗", "cdot": "·", "to": "→", "pm": "±",
    "approx": "≈", "sim": "∼", "geq": "≥", "leq": "≤", "cong": "≅", "propto": "∝", "in": "∈",
    "implies": "⟹", "Longrightarrow": "⟹", "Leftrightarrow": "⇔",
    "sum": "Σ", "int": "∫", "partial": "∂", "infty": "∞", "hbar": "ℏ",
    "dots": "…", "cdots": "⋯", "circ": "∘", "dagger": "†",
    "lvert": "|", "rvert": "|", "langle": "⟨", "rangle": "⟩",
    "quad": "　", "qquad": "　　",
}
SKIP = {"left", "right", "big", "Big"}
BB = {"C": "ℂ", "Z": "ℤ", "R": "ℝ"}
SUB = dict(zip("0123456789ijnkmst+-=()", "₀₁₂₃₄₅₆₇₈₉ᵢⱼₙₖₘₛₜ₊₋₌₍₎"))
SUP = dict(zip("0123456789+-−()", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁻⁽⁾"))
SUP_LETTER = {"T": "ᵀ", "N": "ᴺ"}
MARKS = "\u20d7\u0302\u0304"                                   # 矢印・ハット・バー（結合文字）
SCRIPTS = "′₀-₉ᵢⱼₙₖₘₛₜ⁰¹²³⁴-⁹ᵀᴺ" + MARKS
SIMPLE = re.compile(r"[0-9A-Za-zα-ωΑ-Ωϕ√ℏ" + SCRIPTS + r"]+")      # 空白や演算子を含まない積
ATOM = re.compile(r"(?:[0-9.]+|d?[A-Za-zα-ωΑ-Ωϕℏ]|\|[^|\s]+\|)[" + SCRIPTS + r"]*")   # 数 1 つ、または文字 1 つ（添字つき）
FUNCS = {"cos", "sin", "tan", "cosh", "sinh", "log", "exp", "det", "max"}


def _group(s, i):
    """s[i] から 1 つの引数を読む。{...} なら中身、\\cmd なら命令ごと、それ以外は 1 文字。"""
    while i < len(s) and s[i] == " ":
        i += 1
    if i >= len(s):
        return "", i
    if s[i] == "{":
        depth, j = 1, i + 1
        while j < len(s) and depth:
            if s[j] == "\\" and j + 1 < len(s):
                j += 2
                continue
            if s[j] == "{":
                depth += 1
            elif s[j] == "}":
                depth -= 1
            j += 1
        return s[i + 1:j - 1], j
    if s[i] == "\\":
        m = re.match(r"\\[a-zA-Z]+", s[i:])
        if m:
            name = m.group(0)[1:]
            j = i + m.end()
            if name in ("text", "mathrm", "mathbb", "vec", "hat", "bar", "sqrt"):
                _, j2 = _group(s, j)
                return s[i:j2], j2
            return s[i:j], j
        return s[i:i + 2], i + 2
    return s[i], i + 1


def _closed(x):
    """x が (…) の 1 かたまり（うしろに添字だけ付いてもよい）なら True。"""
    if not x.startswith("("):
        return False
    depth = 0
    for k, c in enumerate(x):
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 0:
                return re.fullmatch("[" + SCRIPTS + "]*", x[k + 1:]) is not None
    return False


def _wrap(x):
    """分子・根号の中：空白や演算子を含むときだけ括弧でくくる。"""
    return x if SIMPLE.fullmatch(x) or ATOM.fullmatch(x) or _closed(x) else "(" + x + ")"


def _wrap_den(x):
    """分母：数 1 つか文字 1 つでなければ括弧でくくる（a/2R と読み違えないように）。"""
    return x if ATOM.fullmatch(x) or _closed(x) else "(" + x + ")"


def _sub(x):
    x = x.strip()
    if x and all(c in SUB for c in x):
        return "".join(SUB[c] for c in x)
    return "_" + x if not re.search(r"[\s,]", x) else "_(" + x + ")"


def _sup(x):
    x = x.strip()
    if x == "∘":
        return "°"
    if x == "†":
        return "†"
    if x in SUP_LETTER:
        return SUP_LETTER[x]
    if x and all(c in SUP for c in x):
        return "".join(SUP[c] for c in x)
    return "^" + x if len(x) == 1 else "^(" + x + ")"


def _matrix(body):
    rows = [r.strip() for r in re.split(r"\\\\", body) if r.strip()]
    cells = [[tex(c.strip()) for c in r.split("&")] for r in rows]
    if all(len(r) == 1 for r in cells):
        return "(" + ", ".join(r[0] for r in cells) + ")ᵀ"
    return "[[" + "], [".join(", ".join(r) for r in cells) + "]]"


def tex(s):
    """LaTeX の数式 1 つを Unicode の平文にする。"""
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c == "\\":
            m = re.match(r"\\([a-zA-Z]+)", s[i:])
            if not m:
                nx = s[i + 1] if i + 1 < len(s) else ""
                out.append({",": " ", ";": " ", " ": " ", "!": "", "|": "‖", "{": "{", "}": "}"}.get(nx, nx))
                i += 2
                continue
            name, i = m.group(1), i + m.end()
            if name in SKIP:
                continue
            if name in ("frac", "dfrac", "tfrac"):
                a, i = _group(s, i)
                b, i = _group(s, i)
                f = _wrap(tex(a)) + "/" + _wrap_den(tex(b))
                after_func = len(out) >= 2 and out[-1] == " " and out[-2] in FUNCS
                if after_func:              # log の直後の分数は log(a/b) と書く
                    out.pop()
                prev = out[-1][-1:] if out else ""
                rest = s[i:]
                nxt = rest[:1]
                closing = nxt in ("", " ", ")", ",", "}") or rest.startswith("\\right")
                alone = not after_func and prev in ("", " ", "(", "=", "+", "−", ",", "　") and closing
                out.append(f if alone else "(" + f + ")")
            elif name == "sqrt":
                a, i = _group(s, i)
                out.append("√" + _wrap(tex(a)))
            elif name in ("text", "mathrm"):
                a, i = _group(s, i)
                out.append(a)
            elif name == "mathbb":
                a, i = _group(s, i)
                out.append(BB[a])
            elif name in ("vec", "hat", "bar"):
                a, i = _group(s, i)
                a = tex(a)
                mark = {"vec": "\u20d7", "hat": "\u0302", "bar": "\u0304"}[name]
                if len(a) != 1:
                    raise ValueError("accent on more than one letter: " + a)
                out.append(a + mark)
            elif name == "underbrace":
                a, i = _group(s, i)
                j = i
                while j < len(s) and s[j] == " ":
                    j += 1
                if j < len(s) and s[j] == "_":
                    b, i = _group(s, j + 1)
                    out.append(tex(a) + "〔" + tex(b) + "〕")
                else:
                    out.append(tex(a))
            elif name == "begin":
                env, i = _group(s, i)
                end = s.index("\\end{" + env + "}", i)
                out.append(_matrix(s[i:end]))
                i = end + len("\\end{" + env + "}")
            elif name in FUNCS:
                prev = out[-1][-1:] if out else ""
                if prev and prev not in " (=+−[,/　|":
                    out.append(" ")
                out.append(name)
                rest = s[i:]
                if rest and rest[0] not in "(^_ " and not rest.startswith("\\left"):
                    out.append(" ")
            elif name in SYM:
                out.append(SYM[name])
                # 関数名や記号の直後に英字が続くときは空白を入れる（cos z など）
            else:
                raise ValueError("unknown command: \\" + name)
        elif c == "_":
            a, i = _group(s, i + 1)
            out.append(_sub(tex(a)))
        elif c == "^":
            a, i = _group(s, i + 1)
            out.append(_sup(tex(a)))
        elif c == "{":
            a, i = _group(s, i)
            out.append(tex(a))
        elif c == "'":
            out.append("′")
            i += 1
        elif c == "-":
            out.append("−")
            i += 1
        elif c == "~":
            out.append(" ")
            i += 1
        else:
            out.append(c)
            i += 1
    r = "".join(out)
    r = re.sub(r"[ \t]+", " ", r)
    r = re.sub(r"\b(" + "|".join(sorted(FUNCS, key=len, reverse=True)) + r") \(", r"\1(", r)   # cos (x) → cos(x)
    return r.strip()


def convert_math(line):
    """1 行の中の $$…$$ と $…$ を平文にする。独立した式は全角空白で字下げする。"""
    m = re.fullmatch(r"((?:>\s?)?\s*)\$\$(.+)\$\$\s*", line)
    if m:
        pre, body = m.group(1), m.group(2).strip()
        a = re.fullmatch(r"\\begin\{aligned\}(.*)\\end\{aligned\}", body)
        if a:   # 複数行の式は 1 行ずつ字下げして並べる
            rows = [r.replace("&", "").strip() for r in re.split(r"\\\\", a.group(1)) if r.strip()]
            return "\n".join(pre + "　" + tex(r) for r in rows)
        return pre + "　" + tex(body)
    if "$$" in line:
        raise ValueError("display math not alone on its line: " + line[:80])
    return re.sub(r"\$([^$]+)\$", lambda mm: tex(mm.group(1)), line)


# ---------------------------------------------------------------- 表

def _cells(row):
    row = row.strip()
    if row.startswith("|"):
        row = row[1:]
    if row.endswith("|"):
        row = row[:-1]
    return [c.strip().replace("**", "") for c in re.split(r"(?<!\\)\|", row)]


def join_display_math(lines):
    """複数行にまたがる $$…$$ を 1 行にまとめる（引用の枠の中のものは枠の印を外してつなぐ）。"""
    out, i = [], 0
    while i < len(lines):
        l = lines[i]
        if l.count("$$") % 2 == 1:
            pre = re.match(r"((?:>\s?)?\s*)", l).group(1)
            buf = [l]
            i += 1
            while lines[i].count("$$") % 2 == 0:
                buf.append(re.sub(r"^>\s?", "", lines[i]) if pre.startswith(">") else lines[i])
                i += 1
            buf.append(re.sub(r"^>\s?", "", lines[i]) if pre.startswith(">") else lines[i])
            out.append(" ".join(b.strip() if k else b.rstrip() for k, b in enumerate(buf)))
        else:
            out.append(l)
        i += 1
    return out


def convert_tables(lines):
    out, i = [], 0
    while i < len(lines):
        m = re.match(r"((?:>\s?)?)\s*\|", lines[i])
        if not m:
            out.append(lines[i])
            i += 1
            continue
        pre = m.group(1)
        block = []
        while i < len(lines) and re.match(r"(?:>\s?)?\s*\|", lines[i]):
            block.append(lines[i][len(pre):] if lines[i].startswith(pre) else lines[i])
            i += 1
        head = _cells(block[0])
        assert re.match(r"\s*\|\s*-", block[1]), block[1]
        for row in block[2:]:
            c = _cells(row)
            assert len(c) == len(head), (head, c)
            top = (head[0] + "：" if head[0] else "") + c[0]
            out.append(pre + "- " + top)
            for h, v in zip(head[1:], c[1:]):
                out.append(pre + "  - " + (h + "：" if h else "") + v)
    return out


# ---------------------------------------------------------------- 太字

END_PUNCT = "：。、？！"
CLOSERS = "）」』】"


def _bold(m):
    c = m.group(1)
    if "「" in c or "」" in c:
        return c
    tail = ""
    while c and c[-1] in END_PUNCT:
        tail = c[-1] + tail
        c = c[:-1]
    if not c or c[-1] in CLOSERS or c[-1] in END_PUNCT:
        return c + tail
    return "**" + c + "**" + tail


def convert_bold(line):
    return re.sub(r"\*\*(.+?)\*\*", _bold, line)


# ---------------------------------------------------------------- 見出し

def convert_heading(line):
    if line.startswith("# "):
        return "## " + line[2:]
    if line.startswith("## "):
        return "### " + line[3:]
    if line.startswith("### "):
        return "■ " + line[4:]
    return line


def main():
    src = SRC.read_text(encoding="utf-8").split("\n")
    assert src[0].startswith("# "), src[0]
    body = src[1:]                      # 1 行目の題は note の題に置き換える
    body = join_display_math(body)
    body = convert_tables(body)
    body = [convert_math(l) for l in body]
    body = [convert_bold(l) for l in body]
    body = [convert_heading(l) for l in body]
    import importlib.util as _iu
    # 2026-12-31 追加。注釈の引用枠（> の行）をコードブロックに直す（その 2 の変換プログラムの unquote）。
    # note に貼ると、空行や箇条書きを含む引用枠は中身が落ちる（公開記事で 49 個のうち 37 個が空になっていた）。
    _f2 = next(Path(__file__).resolve().parent.glob("convert_thought_experiment_log_part2_*_20261230.py"))
    _spec2 = _iu.spec_from_file_location("p2", _f2)
    _p2 = _iu.module_from_spec(_spec2)
    _spec2.loader.exec_module(_p2)
    body = _p2.unquote(body)
    # 2026-12-31 追加。note の編集画面に貼ると起きる崩れを避ける（その 4 の変換プログラムの paste_safe）。
    _f = next(Path(__file__).resolve().parent.glob("convert_thought_experiment_log_part4_*_20261231.py"))
    _spec = _iu.spec_from_file_location("p4", _f)
    _p4 = _iu.module_from_spec(_spec)
    _spec.loader.exec_module(_p4)
    body = _p4.paste_safe(body)
    text = "\n".join(body).strip("\n")
    frame = FRAME.read_text(encoding="utf-8")
    assert frame.count("<<<BODY>>>") == 1
    result = frame.replace("<<<BODY>>>", text)
    OUT.write_text(result, encoding="utf-8")

    # 確認
    print("書き出し:", OUT.name)
    print("文字数:", len(result))
    print("残った $ :", result.count("$"))
    print("残った \\ :", len(re.findall(r"\\[a-zA-Z]", result)))
    print("残った表の行:", sum(1 for l in result.split("\n") if re.match(r"(?:>\s?)?\s*\|", l)))
    spans = [m.group(1) for l in result.split("\n") for m in re.finditer(r"\*\*(.+?)\*\*", l)]
    print("太字:", len(spans), "「」入りの太字:", sum(1 for c in spans if "「" in c or "」" in c),
          "約物で終わる太字:", sum(1 for c in spans if c[-1] in "：。、？！）」』】"))
    print("大見出し:", sum(1 for l in result.split("\n") if l.startswith("## ")),
          "小見出し:", sum(1 for l in result.split("\n") if l.startswith("### ")))
    print("著者:", result.count("**著者**"), "Gemini:", result.count("**Gemini**"))


if __name__ == "__main__":
    sys.exit(main())
