#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""一覧：2×2×2 の配列を見つける前（フォルダの日付が 2026-12-16 より前、または日付なし）の過去の走行。読むだけで、走行はしない。2026-12-22
系 R で同じ規則の対照がとれるもの（実数、κ = 1、反対称化なし、毎歩の種なし、τ = 0 から）と、とれないものを分ける。
end64: 最後に保存した状態で、最大から 64 ビット以内にあるマスの数。end_plates: そのうちの板（2 番目の添字）の数。
検証用（check, verify, equivalence, bench, V1 など）は除き、除いた数を書く。
出力: runs/list_past_runs_before_the_2x2x2_was_found_20261222.tsv、_summary.txt
"""
import json, pathlib, re, sys
sys.set_int_max_str_digits(0)

HERE = pathlib.Path(__file__).resolve().parent; UE = HERE.parent
SKIP = re.compile(r"check|verify|equivalence|bench|/V\d|threads|tau10_|step_memory|__step|stepwise|per_step|runs/stage\d_.*?/old", re.I)


def end(p):
    N, r = None, []
    for l in open(p, encoding="ascii"):
        if l[0] == "#":
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); N = int(v) if k == "N" else N
            if k == "FORMAT" and "HEX" not in v:
                return None, None, None
            continue
        a = l.split()
        if len(a) != 5:
            return None, None, None
        m, _, x = a[3].lstrip("-").partition("@"); r.append((4 * int(x) + int(a[4]), int(a[1])))
    if not r:
        return 0, 0, 0
    t = max(x[0] for x in r); q = [x for x in r if x[0] > t - 64]
    return len(q), len({x[1] for x in q}), len(r)


rows, other, skipped = [], [], 0
for m in sorted(UE.glob("bigexp_v0_[1-5]*/runs/**/run_meta.json")):
    rel = str(m.parent.relative_to(UE)); d = [int(x) for x in re.findall(r"2026\d{4}", rel)]
    if d and max(d) >= 20261216:
        continue
    if SKIP.search(rel):
        skipped += 1; continue
    try:
        j = json.loads(m.read_text(encoding="utf-8"))
    except Exception:
        skipped += 1; continue
    ok = j.get("is_pure_tri") is True and not j.get("seed_all_every_step") and j.get("tau_start") == 0 and not j.get("antisym")
    st = sorted((m.parent / "states").glob("state_tau_*.tri2"))
    r = [str(max(d)) if d else "-", rel, j.get("N"), j.get("prec_bits_requested"), j.get("final_tau"), j.get("init_builtin") or pathlib.Path(j.get("init_file") or "-").name, len(j.get("seeds", [])), len(st), round(float(j.get("elapsed_sec") or 0))]
    (rows if ok else other).append((r, st[-1] if st else None, j))
out = ["date\trun\tN\tprec\tsteps\tinit\tseeds\tsaved\tsec\tlast_saved\tend64\tend_plates\tend_nonzero"]
S = {}
for r, p, j in rows:
    e = end(p) if p and p.stat().st_size < 60e6 else (None, None, None)
    out.append("\t".join(map(str, r + [int(p.stem[-6:]) if p else "-", *e])))
    S.setdefault((r[0], str(pathlib.Path(r[1]).parent)), []).append((r, e))
b = HERE / "runs" / "list_past_runs_before_the_2x2x2_was_found_20261222"
pathlib.Path(str(b) + ".tsv").write_text("\n".join(out) + "\n", encoding="utf-8")
txt = [f"comparable with system R: {len(rows)}; not comparable (kappa < 1, complex, seed at every step, resumed ...): {len(other)}; checks and benchmarks left out: {skipped}"]
for (dt, g), v in sorted(S.items(), key=lambda t: (str(t[0][0]), t[0][1])):
    f = lambda i: "/".join(map(str, sorted({x[0][i] for x in v}, key=lambda z: (str(type(z)), z))))
    e = [x[1][0] for x in v]; c = {}
    for x in e:
        c[x] = c.get(x, 0) + 1
    txt.append(f"{dt} {g}\n     {len(v)} runs, N {f(2)}, {f(3)} bit, steps {f(4)}, {sum(x[0][8] for x in v)} s; cells left at the end: " + ", ".join(f"{k} x{n}" for k, n in sorted(c.items(), key=lambda t: (t[0] is None, t[0] or 0))[:14]))
pathlib.Path(str(b) + "_summary.txt").write_text("\n".join(txt) + "\n", encoding="utf-8"); print("\n".join(txt))
