#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Line-by-line mechanical check of the English translation of the thought-experiment paper (2026-12-28).

For every line N of the Japanese .md and line N of the English .md it compares:
  - the formulas ($...$ and $$...$$), as a multiset
  - the DOIs and URLs
  - the code spans (`...`)
  - the citation tags after the fixed mapping of the author's own tags (TAGS below)
  - the image paths (the English one ends with _en.png where the Japanese one ends with _ja.png)
  - the numbers (digit strings, commas removed); a line whose numbers differ is listed for reading,
    not counted as an error (dates and "万" are written differently in English)
and lists English lines that still hold Japanese characters outside code spans.
Usage: python3 <this file> <ja.md> <en.md>      Output: results/<...>.tsv and a summary on the screen.
"""
import collections
import pathlib
import re
import sys

TAGS = {"中心投影1": "CP1", "中心投影2": "CP2", "論文0": "P0", "曲率波": "CurvW", "零二乗和": "ZSS", "二文法": "TwoGr",
        "急拡大": "Exp", "二層": "TwoLayer", "四次元": "4D", "閉包": "Closure", "インフレ": "Infl", "複素閉性": "CClos",
        "思2": "TE2", "思4": "TE4", "思14": "TE14", "統合仮説": "UH", "四元数結晶": "QCrys", "複素数再検討": "CRev",
        "数値実験": "NumExp"}
ja_path, en_path = map(pathlib.Path, sys.argv[1:3])
ja = ja_path.read_text(encoding="utf-8").split("\n")
en = en_path.read_text(encoding="utf-8").split("\n")
out = [("line", "kind", "japanese", "english")]
count = collections.Counter()
if len(ja) != len(en):
    print("LINE COUNTS DIFFER", len(ja), len(en))
    sys.exit(1)
F = re.compile(r"\$\$.*?\$\$|\$[^$]+\$")
C = re.compile(r"`[^`]*`")
D = re.compile(r"10\.\d{4,5}/[^\s）)。、,;]+|https?://[^\s`）)]+")
T = re.compile(r"\[([^\]\[]{1,14})\]")
I = re.compile(r"!\[[^\]]*\]\(([^)]*)\)")
N = re.compile(r"\d[\d,]*\.?\d*")
JP = re.compile(r"[\u3040-\u30ff\u4e00-\u9fff\uff00-\uffef\u3000-\u303f]")
tagset = set(TAGS.values()) | {"YM", "R1", "Hex", "Err", "α2"}
for n, (a, b) in enumerate(zip(ja, en), 1):
    def diff(kind, x, y):
        if collections.Counter(x) != collections.Counter(y):
            count[kind] += 1
            out.append((n, kind, " | ".join(sorted(set(x) - set(y))) or "(count)", " | ".join(sorted(set(y) - set(x))) or "(count)"))
    diff("formula", F.findall(a), F.findall(b))
    diff("code span", C.findall(a), C.findall(b))
    diff("doi or url", [x.rstrip(".") for x in D.findall(C.sub("", a))], [x.rstrip(".") for x in D.findall(C.sub("", b))])
    ta = [TAGS.get(t, t) for t in T.findall(a) if re.fullmatch(r"[A-Za-z0-9α]+", TAGS.get(t, t))]
    tb = [t for t in T.findall(b) if re.fullmatch(r"[A-Za-z0-9α]+", t)]
    diff("tag", [t for t in ta if t in tagset or t[0].isupper()], [t for t in tb if t in tagset or t[0].isupper()])
    diff("image", [p.replace("_ja.png", "_en.png") for p in I.findall(a)], I.findall(b))
    plain_a, plain_b = F.sub("", C.sub("", I.sub("", a))), F.sub("", C.sub("", I.sub("", b)))
    na = sorted(x.replace(",", "").rstrip(".") for x in N.findall(D.sub("", plain_a)))
    nb = sorted(x.replace(",", "").rstrip(".") for x in N.findall(D.sub("", plain_b)))
    if na != nb:
        count["numbers (to read)"] += 1
        out.append((n, "numbers (to read)", " ".join(na), " ".join(nb)))
    if JP.search(plain_b):
        count["japanese left"] += 1
        out.append((n, "japanese left", "", "".join(sorted(set(JP.findall(plain_b))))))
    if bool(a.strip()) != bool(b.strip()):
        count["blank mismatch"] += 1
        out.append((n, "blank mismatch", a[:40], b[:40]))
res = pathlib.Path(__file__).resolve().parent.parent / "results" / "english_translation_line_by_line_check_formulas_numbers_dois_tags_code_spans_leftover_japanese_v1_20261228.tsv"
res.write_text("\n".join("\t".join(str(c) for c in r) for r in out) + "\n", encoding="utf-8")
print("lines", len(ja), "| findings:", dict(count) or "none", "| written", res.name)
