#!/usr/bin/env python3
"""note の編集画面（または公開ページ）の本文の HTML と、note 用の原稿（md）を、文字の並びで突き合わせる。

空白・改行と、md の記号（見出しの #、箇条書きの「- 」、番号リストの「1. 」、太字の **、コードの枠、区切り線、
番号を保つための「\\.」）を両方から除いて比べ、食い違う場所を前後の文字つきで出す。
使い方:  python3 この.py <本文の HTML ファイル> [原稿の md]
"""
import difflib, html, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MD = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "note_thought_experiment_log_with_gemini_part4_symmetry_hierarchy_emergent_gravity_nonlinear_photon_two_component_electron_52_sections_ja_v1.md"
h = Path(sys.argv[1]).read_text(encoding="utf-8")
h = re.sub(r"<figcaption[^>]*>.*?</figcaption>", "", h, flags=re.S)
dom = html.unescape(re.sub(r"<[^>]+>", "", h))

out, code = [], False
for l in MD.read_text(encoding="utf-8").split("\n")[1:]:
    if l.strip() == "```":
        code = not code
        continue
    if not code:
        if l.strip() == "---":
            continue
        head = re.match(r"^#{2,3} ", l)
        l = re.sub(r"^#{2,3} ", "", l)
        l = re.sub(r"^\s*- ", "", l)
        if not head:
            l = re.sub(r"^(\s*)\d+\. ", r"\1", l)      # リストに残した番号は、画面では文字でない
        l = re.sub(r"^(\s*\d+)\\\. ", r"\1. ", l)
        l = l.replace("**", "")
    out.append(l)
md = "\n".join(out)
strip = lambda s: re.sub(r"[\s\u3000\u200b]+", "", s)
a, b = strip(md), strip(dom)
print("原稿:", len(a), "画面:", len(b), "一致:", a == b)
if a != b:
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    n = 0
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag != "equal":
            n += 1
            if n <= 60 and not ("%E" in a[i1:i2] or "%E" in a[max(0, i1 - 15):i2 + 15]):
                print(tag, "| 原稿:", repr((a[max(0, i1 - 15):i1] + "【" + a[i1:i2][:60] + "】" + a[i2:i2 + 15])), "| 画面:", repr((b[max(0, j1 - 15):j1] + "【" + b[j1:j2][:60] + "】" + b[j2:j2 + 15])))
    print("食い違いの数:", n)
