#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Audit of the 38 published Tri papers: collects, with file names and line numbers,
  - the forms of the Tri formula written in each paper (order of the three factors),
  - the lines of each paper that state a procedure of computation,
  - the programs each paper names,
  - how each named program multiplies the three factors.
Follows the definition document of this folder (fixed before this program was written).
Reads files only. Computes no step of Tri. Writes only inside results/ and logs/ of this folder.
Usage:  python3 <this file>          (run once; refuses to run if results/ is not empty)
"""
import datetime
import fnmatch
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)                      # 次元の生成構造
REPO = os.path.dirname(BASE)
RESULTS = os.path.join(HERE, "results")
LOGS = os.path.join(HERE, "logs")

TRI_FOLDERS = [
    "三次元正方配列の積と自己無撞着_20261127",
    "八元数インフレーション実験_準備_20261127",
    "四元数と八元数の倍音・中心位相・波の広がり_20261204",
    "Tri写像と正準テンソル模型の接続_笹倉論文の精読_20261221",
]

RE_FORMULA = re.compile(r"T_\{[a-z ]{3,5}\}[^T\n]{0,12}T_\{[a-z ]{3,5}\}[^T\n]{0,12}T_\{[a-z ]{3,5}\}")
RE_STRIP = re.compile(r"\\[,;!]|\\cdot|\\times|[ ~*]")
PROC_KEYS = ["X_{ipjr}", "行列積", "einsum", "matmul", "BLAS", "2 回", "二段", "2 段", "縮約の順", "掛ける順", "和の順"]
RE_PROGNAME = re.compile(r"[A-Za-z0-9_\*\-\.]+\.(?:py|cpp)\b")
RE_EINSUM = re.compile(r"einsum\(\s*['\"]([A-Za-z,]+->[A-Za-z]*)['\"]")
RE_MATMUL12 = re.compile(r"reshape\(\s*N\s*\*\s*N\s*,\s*N\s*\)\s*@\s*.*reshape\(\s*N\s*,\s*N\s*\*\s*N\s*\)")
RE_LOOP12 = re.compile(r"A\[i\]\[p\]\[j\]")
RE_IMPORT = re.compile(r"^\s*from\s+([A-Za-z0-9_\.]+)\s+import\s+(.*)$")
RE_BACKTICK = re.compile(r"`([^`]+)`")


def rel(path):
    return os.path.relpath(path, REPO)


def read_lines(path):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return f.read().split("\n")


def index_tri_files():
    """name -> list of paths, for every .py / .cpp under the Tri folders, runs excluded."""
    idx = {}
    for folder in TRI_FOLDERS:
        root = os.path.join(BASE, folder)
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = sorted(d for d in dirnames if d not in ("runs", "__pycache__", "Library", "Temp", "Logs", ".git"))
            for name in sorted(filenames):
                if name.endswith(".py") or name.endswith(".cpp"):
                    idx.setdefault(name, []).append(os.path.join(dirpath, name))
    return idx


def classify_python(lines):
    marks = {"E3": [], "E3opt": [], "S12": [], "S13": [], "OTHER3": [], "IMPORT": []}
    for n, line in enumerate(lines, 1):
        for m in RE_EINSUM.finditer(line):
            s = m.group(1)
            left, _, out = s.partition("->")
            ops = left.split(",")
            if s == "ipq,qjr,rpk->ijk":
                marks["E3"].append(str(n))
                if "optimize" in line:
                    marks["E3opt"].append(str(n))
            elif len(ops) == 2 and ops[0] == "ipq" and ops[1] == "qjr":
                marks["S12"].append("%d(%s)" % (n, s))
            elif len(ops) == 2 and ops[0] == "ipq" and ops[1] == "rpk":
                marks["S13"].append("%d(%s)" % (n, s))
            elif len(ops) == 3 and all(len(o) == 3 for o in ops) and len(out) == 3:
                marks["OTHER3"].append("%d(%s)" % (n, s))
        if RE_MATMUL12.search(line):
            marks["S12"].append("%d(matmul)" % n)
        if RE_LOOP12.search(line):
            marks["S12"].append("%d(loop)" % n)
        m = RE_IMPORT.match(line)
        if m and "tri" in m.group(2).lower():
            marks["IMPORT"].append("%d(%s:%s)" % (n, m.group(1), m.group(2).strip()))
    return marks


def classify_cpp(lines):
    """CPP13: a product after a lookup of rpk_by_p[ that comes before a lookup of qjr_by_qr[ followed by a product."""
    marks = {"CPP13": [], "CPP_other": []}
    first = None
    for n, line in enumerate(lines, 1):
        if "push_back" in line:
            continue
        if "rpk_by_p[" in line and first is None:
            first = ("rpk", n)
        elif "qjr_by_qr[" in line:
            if first is not None and first[0] == "rpk":
                marks["CPP13"].append("%d-%d" % (first[1], n))
                first = None
            else:
                marks["CPP_other"].append(str(n))
    if not marks["CPP13"] and not marks["CPP_other"]:
        for n, line in enumerate(lines, 1):
            if "stage 1" in line and ("A_i" in line or "W_" in line):
                marks["CPP_other"].append("%d(stage 1 comment)" % n)
    return marks


def classify_file(path, idx, depth=0):
    lines = read_lines(path)
    if path.endswith(".cpp"):
        mk = classify_cpp(lines)
        return {k: v for k, v in mk.items() if v}
    mk = classify_python(lines)
    out = {k: v for k, v in mk.items() if v}
    if depth == 0 and mk["IMPORT"]:
        for item in mk["IMPORT"]:
            module = item.split("(", 1)[1].split(":", 1)[0].split(".")[-1]
            for cand in idx.get(module + ".py", []):
                sub = classify_file(cand, idx, depth=1)
                for k, v in sub.items():
                    if k == "IMPORT":
                        continue
                    out.setdefault("via_import:" + k, []).append("%s:%s" % (os.path.basename(cand), ",".join(v)))
                break
    return out


def find_paper_mds(note_lines, workdir):
    found = []
    for line in note_lines:
        for tok in RE_BACKTICK.findall(line):
            tok = tok.strip()
            if tok.endswith(".pdf"):
                stem = tok[:-4]
                cand = os.path.join(workdir, os.path.basename(stem) + ".md")
                if os.path.isfile(cand) and cand not in found:
                    found.append(cand)
            elif tok.endswith(".md") and "RELEASE_NOTES" not in tok:
                cand = os.path.join(workdir, os.path.basename(tok))
                if os.path.isfile(cand) and cand not in found and ("論文" in tok or "速報" in tok or "paper" in tok or "triangle" in tok):
                    found.append(cand)
    return found


def main():
    os.makedirs(RESULTS, exist_ok=True)
    os.makedirs(LOGS, exist_ok=True)
    if os.listdir(RESULTS):
        sys.exit("results/ is not empty: this version is run once. Make a new version file for another run.")
    log = open(os.path.join(LOGS, "run_log.txt"), "w", encoding="utf-8")

    def say(msg):
        log.write(msg + "\n")
        log.flush()

    say("start " + datetime.datetime.now().isoformat(timespec="seconds"))
    say("program " + os.path.basename(__file__))
    idx = index_tri_files()
    say("indexed program names: %d" % len(idx))

    notes = sorted(n for n in os.listdir(BASE)
                   if n.startswith("RELEASE_NOTES_triangle_loop_") or n == "RELEASE_NOTES_tri_and_canonical_tensor_model_v1.md")
    say("release notes: %d" % len(notes))

    f_papers = open(os.path.join(RESULTS, "papers.tsv"), "w", encoding="utf-8")
    f_form = open(os.path.join(RESULTS, "formulas.tsv"), "w", encoding="utf-8")
    f_proc = open(os.path.join(RESULTS, "procedure_lines.tsv"), "w", encoding="utf-8")
    f_prog = open(os.path.join(RESULTS, "programs.tsv"), "w", encoding="utf-8")
    f_sum = open(os.path.join(RESULTS, "summary.txt"), "w", encoding="utf-8")
    f_papers.write("release_note\tdate\tworkdir\tpaper_mds\tformula_forms\tn_named_programs\tn_found\tn_not_found\n")
    f_form.write("release_note\tfile\tline\tform\n")
    f_proc.write("release_note\tfile\tline\ttext\n")
    f_prog.write("release_note\tprogram_name\tfound_at\tmarks\n")

    for note in notes:
        note_path = os.path.join(BASE, note)
        nl = read_lines(note_path)
        date = ""
        workdir = ""
        for line in nl:
            if "公開日" in line and not date:
                m = re.search(r"\d{4}-\d{2}-\d{2}", line)
                if m:
                    date = m.group(0)
            if "作業ディレクトリ" in line and not workdir:
                toks = RE_BACKTICK.findall(line)
                if toks:
                    workdir = toks[0].strip().rstrip("/")
        wd_abs = os.path.join(REPO, workdir) if workdir else ""
        if not (wd_abs and os.path.isdir(wd_abs)):
            wd_abs = os.path.join(BASE, TRI_FOLDERS[0])
        mds = find_paper_mds(nl, wd_abs)

        forms = {}
        names = []
        sources = [(note_path, nl)] + [(p, read_lines(p)) for p in mds]
        for path, lines in sources:
            is_paper = path != note_path
            for n, line in enumerate(lines, 1):
                if is_paper:
                    for m in RE_FORMULA.finditer(line):
                        form = RE_STRIP.sub("", m.group(0))
                        forms[form] = forms.get(form, 0) + 1
                        f_form.write("%s\t%s\t%d\t%s\n" % (note, rel(path), n, form))
                    if any(k in line for k in PROC_KEYS):
                        f_proc.write("%s\t%s\t%d\t%s\n" % (note, rel(path), n, line.strip()[:400].replace("\t", " ")))
                for m in RE_PROGNAME.finditer(line):
                    nm = m.group(0).lstrip(".-")
                    if nm not in names:
                        names.append(nm)

        expanded = []
        for nm in names:
            if "*" in nm:
                hits = sorted(x for x in os.listdir(wd_abs) if fnmatch.fnmatch(x, nm))
                for h in hits:
                    if h not in expanded:
                        expanded.append(h)
                if not hits and nm not in expanded:
                    expanded.append(nm)
            elif nm not in expanded:
                expanded.append(nm)

        n_found = 0
        n_missing = 0
        prog_rows = []
        for nm in expanded:
            base = os.path.basename(nm)
            cand = os.path.join(wd_abs, base)
            paths = [cand] if os.path.isfile(cand) else idx.get(base, [])
            if not paths:
                n_missing += 1
                f_prog.write("%s\t%s\tNOT FOUND\t\n" % (note, nm))
                prog_rows.append((nm, "NOT FOUND", {}))
                continue
            n_found += 1
            for p in paths:
                mk = classify_file(p, idx)
                txt = "; ".join("%s=%s" % (k, ",".join(v)) for k, v in sorted(mk.items())) or "NONE"
                f_prog.write("%s\t%s\t%s\t%s\n" % (note, nm, rel(p), txt))
                prog_rows.append((nm, rel(p), mk))

        forms_txt = "; ".join("%s x%d" % (k, v) for k, v in sorted(forms.items(), key=lambda kv: -kv[1]))
        f_papers.write("%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\n" % (
            note, date, workdir, " | ".join(rel(p) for p in mds) or "PAPER MD NOT FOUND", forms_txt, len(expanded), n_found, n_missing))

        f_sum.write("=" * 100 + "\n%s  (%s)\n" % (note, date))
        f_sum.write("  paper md: %s\n" % (" | ".join(os.path.basename(p) for p in mds) or "NOT FOUND"))
        f_sum.write("  formula forms: %s\n" % (forms_txt or "none found"))
        kinds = {}
        for nm, where, mk in prog_rows:
            if where == "NOT FOUND":
                key = "NOT FOUND"
            elif not mk:
                key = "NONE"
            else:
                key = "+".join(sorted(set(k.split(":")[-1] if k.startswith("via_import:") else k for k in mk if k != "IMPORT"))) or "IMPORT only"
            kinds.setdefault(key, []).append(nm)
        for key in sorted(kinds):
            f_sum.write("  [%s] %d: %s\n" % (key, len(kinds[key]), ", ".join(kinds[key])))
        say("done %s: mds=%d forms=%d programs=%d found=%d missing=%d" % (note, len(mds), len(forms), len(expanded), n_found, n_missing))

    for f in (f_papers, f_form, f_proc, f_prog, f_sum):
        f.close()
    say("end " + datetime.datetime.now().isoformat(timespec="seconds"))
    log.close()


if __name__ == "__main__":
    main()
