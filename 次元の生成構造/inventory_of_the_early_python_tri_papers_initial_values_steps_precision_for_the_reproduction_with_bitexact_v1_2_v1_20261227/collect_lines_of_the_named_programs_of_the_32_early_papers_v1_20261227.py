#!/usr/bin/env python3
"""初期の Python の Tri 論文 32 本: 名指しされたプログラムから、初期値・歩数・精度に関わる行を拾う（段階 1）。v1、2026-12-27

定義は同じフォルダの「定義_初期のPythonのTri論文の一覧_初期値・歩数・精度_再現テストの準備_20261227.md」。読むだけ。走行はしない。
出力は results/ と sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import csv, hashlib, re, sys, time
from collections import Counter, defaultdict
from pathlib import Path
HERE = Path(__file__).resolve().parent; REPO = HERE.parent.parent
AUD = HERE.parent / "audit_of_the_38_tri_papers_order_of_the_three_factors_in_the_formula_and_in_the_named_programs_v1_20261227" / "results"
RES = HERE / "results"
EXCLUDE = {"RELEASE_NOTES_triangle_loop_bigexp_v2_erratum_v1.md", "RELEASE_NOTES_triangle_loop_paper1_single_state_addition_v1.md",
           "RELEASE_NOTES_triangle_loop_seed_on_every_state_at_every_step_v1.md", "RELEASE_NOTES_triangle_loop_initial_value_usable_as_base_point_v1.md",
           "RELEASE_NOTES_triangle_loop_harmonics_base_wave_phase_lattice_v1.md", "RELEASE_NOTES_tri_and_canonical_tensor_model_v1.md"}
PAT = [("N", re.compile(r"\bN\s*=\s*\d+|(zeros|ones|empty)\(\s*\(\s*\w+\s*,\s*\w+\s*,\s*\w+\s*\)|make_cd|cd_table|\bO8\b|\bH4\b|\bS16\b|\bC2\b|kron|octonion", re.I)),
       ("seed", re.compile(r"seed|\beps\w*|perturb|noise|random|\brng\b|delta", re.I)),
       ("steps", re.compile(r"for\s+\w+\s+in\s+range\(|steps|n_iter|n_steps|\btau\b|T_max", re.I)),
       ("precision", re.compile(r"float64|complex128|longdouble|float128|mp\.dps|mp\.prec|\bmpf\b|mpmath|Fraction|sympy|Rational|dtype\s*=\s*object")),
       ("tri", re.compile(r"einsum|def\s+(tri|Tri|triangle)\w*")),
       ("normalization", re.compile(r"norm|/="))]
NVAL = re.compile(r"\bN\s*=\s*(\d+)"); PREC = re.compile(r"float64|complex128|longdouble|float128|mp\.dps\s*=\s*\d+|mp\.prec\s*=\s*\d+|\bmpf\b|Fraction|sympy|Rational|dtype\s*=\s*object")
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def main():
    if RES.exists(): print("the folder results exists already; nothing is overwritten; stopped"); return 1
    RES.mkdir(); say(f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    papers = [r for r in csv.DictReader(open(AUD / "papers.tsv"), delimiter="\t") if r["release_note"] not in EXCLUDE]
    progs = defaultdict(list)
    for r in csv.DictReader(open(AUD / "programs.tsv"), delimiter="\t"):
        if r["release_note"] not in EXCLUDE: progs[r["release_note"]].append(r)
    say(f"papers {len(papers)}; named programs {sum(len(v) for v in progs.values())}")
    ev = open(RES / "evidence_lines.tsv", "w"); ev.write("release_note\tprogram\tkind\tline_number\tline\n")
    ps = open(RES / "programs_summary.tsv", "w")
    ps.write("release_note\tprogram\tfound_at\tlines_of_the_file\t" + "\t".join(f"lines_{k}" for k, _ in PAT) + "\tvalues_of_N_assigned\tprecision_words\n")
    pp = open(RES / "papers_summary.tsv", "w")
    pp.write("release_note\tdate\tnamed_programs\tprograms_read\tprograms_not_found_or_not_python\tprograms_with_tri_lines\tprograms_with_steps_lines\tprograms_with_seed_lines\tvalues_of_N_assigned_in_any_program\tprecision_words_in_any_program\n")
    for p in sorted(papers, key=lambda r: (r["date"], r["release_note"])):
        rn = p["release_note"]; nread = nmiss = ntri = nst = nsd = 0; allN = Counter(); allP = Counter()
        for r in progs[rn]:
            fa = r["found_at"].split(" | ")[0].strip(); path = REPO / fa if fa else None
            if not fa or not path.is_file() or path.suffix != ".py":
                nmiss += 1; ps.write(f"{rn}\t{r['program_name']}\t{fa or 'NOT FOUND'}\t-\t" + "\t".join("-" for _ in PAT) + "\t-\t-\n"); continue
            lines = path.read_text(errors="replace").split("\n"); nread += 1; cnt = Counter(); Ns = Counter(); Ps = Counter()
            for n, l in enumerate(lines, 1):
                s = l.strip()
                if not s or s.startswith("#"): continue
                for k, rx in PAT:
                    if rx.search(l): cnt[k] += 1; ev.write(f"{rn}\t{r['program_name']}\t{k}\t{n}\t{s[:300]}\n")
                for m in NVAL.finditer(l): Ns[m.group(1)] += 1
                for m in PREC.finditer(l): Ps[re.sub(r"\s+", "", m.group(0))] += 1
            ntri += cnt["tri"] > 0; nst += cnt["steps"] > 0; nsd += cnt["seed"] > 0; allN.update(Ns); allP.update(Ps)
            ps.write(f"{rn}\t{r['program_name']}\t{fa}\t{len(lines)}\t" + "\t".join(str(cnt[k]) for k, _ in PAT) + "\t" + " ".join(sorted(Ns, key=int)) + "\t" + " ".join(sorted(Ps)) + "\n")
        pp.write(f"{rn}\t{p['date']}\t{len(progs[rn])}\t{nread}\t{nmiss}\t{ntri}\t{nst}\t{nsd}\t" + " ".join(sorted(allN, key=int)) + "\t" + " ".join(sorted(allP)) + "\n")
        say(f"{p['date'] or '(no date)'} {rn}: named {len(progs[rn])}, read {nread}, not read {nmiss}, with tri lines {ntri}, N assigned {sorted(allN, key=int)}, precision {sorted(allP)}")
    ev.close(); ps.close(); pp.close(); (RES / "log.txt").write_text("\n".join(LOG) + "\n")
    files = sorted(q for q in HERE.rglob("*") if q.is_file() and q.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in q.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(q.read_bytes()).hexdigest()}\t{q.relative_to(HERE)}\n" for q in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
