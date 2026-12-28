#!/usr/bin/env python3
"""Tri の公開論文 38 本の区分の判定のし直し：名指しのプログラム全部から、Tri を計算する行を拾う。v1、2026-12-28

定義は同じフォルダの「定義_Triの公開論文38本の区分の判定のし直し_…_20261228.md」。ファイルを読むだけ。計算はしない。
入力: ../audit_of_the_38_tri_papers_…_v1_20261227/results/programs.tsv と papers.tsv
出力（このフォルダの中だけ。logs があれば何も始めない）: results/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import csv, hashlib, os, re, sys, time
from collections import Counter, defaultdict
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parent.parent
AUD = HERE.parent / "audit_of_the_38_tri_papers_order_of_the_three_factors_in_the_formula_and_in_the_named_programs_v1_20261227" / "results"
LOGS = HERE / "logs"; RES = HERE / "results"
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

EIN = re.compile(r"einsum\(\s*[\"']([a-zA-Z,]+)->([a-zA-Z]*)[\"']")
DEF = re.compile(r"^\s*def\s+([A-Za-z_0-9]+)\s*\(")
IMP = re.compile(r"^\s*(?:from\s+([A-Za-z_0-9]+)\s+import|import\s+([A-Za-z_0-9]+))")
ENG = re.compile(r"tri_unified_mp_engine|bigexp_v0_|bitexact_v1_|tri_bigexp|_engine")
KNOWN = {"tri_prod_fast": "FAST", "op_tri": "OPTRI", "op_einsum": "OPTRI"}

def kind_of_function(name):
    if name in KNOWN: return KNOWN[name]
    if "sandwich" in name: return "SANDWICH"
    if name.startswith("tri") or "_tri" in name: return "TRIFUNC"
    return None

def marks_of_line(line, funcs):
    """記号の一覧。funcs: このファイルから見える関数名 -> 種類"""
    s = line.split("#", 1)[0]
    if not s.strip(): return []
    out = []
    m = DEF.match(s)
    if m:
        k = kind_of_function(m.group(1))
        if k: out.append(k + "_DEF")
        return out
    for m in EIN.finditer(s):
        ins = m.group(1).split(","); o = m.group(2)
        if ins == ["ipq", "qjr", "rpk"] and o == "ijk": out.append("E3OPT" if "optimize" in s else "E3")
        elif len(ins) == 2 and ins == ["ipq", "qjr"]: out.append("S12")
        elif len(ins) == 2 and ins == ["ipq", "rpk"]: out.append("S13")
        elif len(ins) == 2 and ins == ["qjr", "rpk"]: out.append("S23")
        elif len(ins) == 3 and all(len(x) == 3 for x in ins) and len(o) == 3: out.append("OTHER3")
    if re.search(r"A\[i\]\[p\]\[j\]", s) or re.search(r"Aipj\[r\]\s*\+=", s): out.append("LOOP12")
    for name in set(re.findall(r"([A-Za-z_][A-Za-z_0-9]*)\s*\(", s)):
        k = kind_of_function(name)
        if k: out.append(k + "_CALL")
    if s.count("@") >= 2: out.append("MATMUL3")
    if ENG.search(s): out.append("ENGINE")
    return out

def body(lines, n):  # 関数 def の行 n（0 始まり）から本体（最大 40 行）
    ind = len(lines[n]) - len(lines[n].lstrip()); out = [lines[n]]
    for x in lines[n + 1:n + 40]:
        if x.strip() and len(x) - len(x.lstrip()) <= ind: break
        out.append(x)
    return out

def work():
    RES.mkdir()
    papers = list(csv.DictReader(open(AUD / "papers.tsv"), delimiter="\t"))
    progs = list(csv.DictReader(open(AUD / "programs.tsv"), delimiter="\t"))
    say(f"papers {len(papers)}, named programs {len(progs)}")
    cache = {}; bodies = {}
    def scan(path):  # 1 ファイルの (行番号, 記号, 文面) と import 先
        if path in cache: return cache[path]
        try: lines = path.read_text(errors="replace").splitlines()
        except Exception as ex: cache[path] = (None, []); return cache[path]
        hits = []; imps = []
        for n, l in enumerate(lines):
            m = IMP.match(l)
            if m:
                q = path.parent / ((m.group(1) or m.group(2)) + ".py")
                if q.exists() and q != path: imps.append(q)
            for k in marks_of_line(l, None):
                hits.append((n + 1, k, l.strip()[:300]))
                if k.endswith("_DEF") and (path, n) not in bodies: bodies[(path, n)] = body(lines, n)
        cache[path] = (hits, imps); return cache[path]
    fl = open(RES / "lines.tsv", "w"); fl.write("release_note\tprogram\tfile\tvia_import\tline\tmark\ttext\n")
    perprog = []; perpaper = defaultdict(lambda: {"named": 0, "not_found": 0, "not_python": 0, "prog": Counter(), "lines": Counter(), "prog_imp": Counter()})
    for p in progs:
        rn = p["release_note"]; pp = perpaper[rn]; pp["named"] += 1
        if p["found_at"] == "NOT FOUND": pp["not_found"] += 1; perprog.append((rn, p["program_name"], "NOT FOUND", Counter(), Counter())); continue
        path = ROOT / p["found_at"]
        if path.suffix != ".py": pp["not_python"] += 1
        own = Counter(); imp = Counter(); seen = set(); todo = [(path, False)]
        while todo:
            q, via = todo.pop(0)
            if q in seen: continue
            seen.add(q); hits, imps = scan(q)
            if hits is None: say("   cannot read", q); continue
            for n, k, t in hits:
                (imp if via else own)[k] += 1
                fl.write(f"{rn}\t{p['program_name']}\t{q.relative_to(ROOT)}\t{'import' if via else ''}\t{n}\t{k}\t{t}\n")
            todo += [(x, True) for x in imps]
        perprog.append((rn, p["program_name"], p["found_at"], own, imp))
        for k in own: pp["prog"][k] += 1; pp["lines"][k] += own[k]
        for k in imp: pp["prog_imp"][k] += 1
    fl.close()
    MARKS = ["FAST_DEF", "FAST_CALL", "LOOP12", "S12", "E3OPT", "E3", "OPTRI_DEF", "OPTRI_CALL", "S13", "S23", "OTHER3", "SANDWICH_DEF", "SANDWICH_CALL", "TRIFUNC_DEF", "TRIFUNC_CALL", "MATMUL3", "ENGINE"]
    with open(RES / "per_program.tsv", "w") as f:
        f.write("release_note\tprogram\tfound_at\t" + "\t".join(MARKS) + "\t" + "\t".join("import_" + m for m in MARKS) + "\n")
        for rn, name, at, own, imp in perprog:
            f.write(f"{rn}\t{name}\t{at}\t" + "\t".join(str(own[m]) for m in MARKS) + "\t" + "\t".join(str(imp[m]) for m in MARKS) + "\n")
    with open(RES / "per_paper.tsv", "w") as f:
        f.write("release_note\tdate\tnamed_programs\tnot_found\t" + "\t".join("programs_with_" + m for m in MARKS) + "\t" + "\t".join("programs_with_import_" + m for m in MARKS) + "\n")
        for pa in papers:
            rn = pa["release_note"]; pp = perpaper[rn]
            f.write(f"{rn}\t{pa['date']}\t{pp['named']}\t{pp['not_found']}\t" + "\t".join(str(pp["prog"][m]) for m in MARKS) + "\t" + "\t".join(str(pp["prog_imp"][m]) for m in MARKS) + "\n")
            say(f"{rn}: named {pp['named']}, not found {pp['not_found']}; own {dict(pp['prog'])}; via import {dict(pp['prog_imp'])}")
    with open(RES / "function_bodies.txt", "w") as f:
        for (path, n), b in sorted(bodies.items(), key=lambda x: (str(x[0][0]), x[0][1])):
            f.write(f"=== {path.relative_to(ROOT)} line {n + 1}\n" + "\n".join(b) + "\n\n")
    say(f"files read {len(cache)}, function bodies {len(bodies)}")

def child():
    for _ in range(200):
        if os.getppid() == 1: break
        time.sleep(0.05)
    say(f"pid {os.getpid()}; parent {os.getppid()}; process group {os.getpgrp()}")
    ok = True
    try: work()
    except Exception as ex:
        import traceback; say("ERROR", repr(ex)); traceback.print_exc(); ok = False
    say("end" if ok else "end with an error"); sys.stdout.flush()
    (LOGS / "done.txt").write_text(time.strftime("%Y-%m-%d %H:%M:%S") + (" ok\n" if ok else " ERROR\n"))
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))

if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] != "start": print(__doc__); sys.exit(1)
    if LOGS.exists(): print("the folder logs exists already; nothing is started"); sys.exit(1)
    LOGS.mkdir()
    if os.fork() > 0: sys.exit(0)
    os.setsid()
    if os.fork() > 0: os._exit(0)
    fd = os.open(str(LOGS / "run_log.txt"), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
    os.dup2(fd, 1); os.dup2(fd, 2); os.close(0)
    child()
