#!/usr/bin/env python3
"""査読：八元数の走行 4 本（板 j を e_j の向きに置いた初期値に種を 1 セル入れたもの）の、歩ごとのゼロでないセル・成分・仮数部のビット数。v1、2026-12-27

定義は同じフォルダの「定義_査読_八元数の走行4本_板jをe_jの向きに置いた初期値に種を1セル入れたもの_歩ごとのゼロでないセルと成分と仮数部のビット数_20261227.md」。
保存済みの状態ファイルを読むだけ。Tri の演算はしない。走行系は動かさない。整数だけで数える。
出力は review/、data/、logs/、sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import hashlib, sys, time
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RUNDIR = F / "run_n8_octonion_plate_j_along_e_j_with_a_seed_of_2_to_the_minus_8_in_the_initial_value_4_files_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227"
INITDIR = F / "octonion_initial_value_sets_n8_plate_j_along_e_j_with_a_seed_of_2_to_the_minus_8_in_one_cell_of_plate_1_real_part_or_part_1_4_files_initial_values_only_20261227"
SETS = ["set_1_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1", "set_1_seed_part_1_plus_2_to_the_minus_8_in_cell_0_1_1",
        "set_2_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1", "set_2_seed_part_1_plus_2_to_the_minus_8_in_cell_0_1_1"]
STEPS = 1000; PICKED = [0, 1, 2, 3, 4, 5, 6, 8, 10, 20, 50, 100, 500, 1000]; FULL_BITS = 572
OUT = []
def say(s):
    OUT.append(s); print(s, flush=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def part(mt, et):  # 走行系の読み方（set_from_hex_tokens）と同じ規則。値 = m * 2^e（m は奇数、ゼロは None）
    if mt == "0": return None
    neg = mt.startswith("-"); mant, ex16 = mt.lstrip("-").split("@"); ip, fp = mant.split(".")
    n = int(ip + fp, 16); e = 4 * (int(ex16) - len(fp)) + int(et)
    while n % 2 == 0: n //= 2; e += 1
    return (-n if neg else n, e)
def read_state(path):
    cells = {}; body = False
    for ln in path.read_text().splitlines():
        if not ln or ln[0] == "#": continue
        t = ln.split()
        if not body:
            if t[0] == "FORMAT":
                if t[1] != "BIGEXP_OCTONION_HEX": raise RuntimeError(f"format {t[1]} in {path.name}")
                body = True
            continue
        v = tuple(part(t[3 + 2 * x], t[4 + 2 * x]) for x in range(8))
        if any(x is not None for x in v): cells[(int(t[0]), int(t[1]), int(t[2]))] = v
    return cells

def main():
    for d in ("review", "data", "logs"):
        if (HERE / d).exists(): print(f"the folder {d} exists already; nothing is overwritten; stopped"); return 1
    say(f"review made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    rows = [l.rstrip("\n").split("\t") for l in (RUNDIR / "sha256.tsv").read_text().splitlines() if l.strip()]
    ok = sum((RUNDIR / r[1]).is_file() and sha(RUNDIR / r[1]) == r[0] for r in rows)
    say(f"1 sha256.tsv of the run folder: {ok} of {len(rows)} lines equal to the hash computed again")
    per_step = ["run\ttau\tcells_not_zero\tcells_with_1_part\tcells_with_2_parts\tcells_with_3_or_more_parts\tcells_with_a_part_other_than_j\tcells_with_part_j_zero\tlargest_mantissa_bits\tlargest_gap_in_bits_between_the_largest_and_the_smallest_part_of_a_cell\tgap_in_bits_between_the_largest_and_the_smallest_cell"]
    picked = ["run\ttau\tplate_j\tparts_not_zero\tcells"]
    for name in SETS:
        D = RUNDIR / "runs" / name; say(f"== {name} ==")
        rows = [l.split("\t") for l in (D / "states_sha256.tsv").read_text().splitlines() if l.strip()]
        ok = sum((D / r[1]).is_file() and sha(D / r[1]) == r[0] for r in rows)
        say(f"   2 states_sha256.tsv: {ok} of {len(rows)} lines equal to the hash computed again")
        same = (D / "states" / "state_tau_000000.tri2").read_bytes() == (INITDIR / "init" / f"{name}.tri2").read_bytes()
        say(f"   3 the state file of step 0 is the initial value file byte for byte: {same}")
        nfiles = len(list((D / "states").glob("state_tau_*.tri2")))
        say(f"   4 engine exit code: {(D / 'engine_exit_code.txt').read_text().strip()!r}; stderr bytes: {(D / 'engine_stderr.txt').stat().st_size}; state files: {nfiles}")
        S = {}
        for t in range(STEPS + 1):
            got = read_state(D / "states" / f"state_tau_{t:06d}.tri2")
            n1 = n2 = n3 = other = jzero = 0; bits = 0; gap = 0; tops = []; pat = Counter()
            for c, v in got.items():
                j = c[1]; nzp = [m for m in range(8) if v[m] is not None]; k = len(nzp)
                n1 += k == 1; n2 += k == 2; n3 += k >= 3; other += any(m != j for m in nzp); jzero += v[j] is None
                tp = [abs(v[m][0]).bit_length() + v[m][1] for m in nzp]; gap = max(gap, max(tp) - min(tp)); tops.append(max(tp))
                bits = max(bits, max(abs(v[m][0]).bit_length() for m in nzp)); pat[(j, tuple(nzp))] += 1
            S[t] = (len(got), n1, n2, n3, other, jzero, bits, gap, max(tops) - min(tops))
            per_step.append(f"{name}\t{t}\t" + "\t".join(str(x) for x in S[t]))
            if t in PICKED:
                for (j, nzp), n in sorted(pat.items()): picked.append(f"{name}\t{t}\t{j}\t{' '.join(str(m) for m in nzp)}\t{n}")
                if t == STEPS: last = pat
        nzs = [S[t][0] for t in range(STEPS + 1)]
        say(f"   5a cells not zero at steps 0 to 10: {nzs[:11]}; smallest and largest over steps 11 to {STEPS}: {min(nzs[11:])}, {max(nzs[11:])}; at step {STEPS}: {nzs[-1]}")
        say(f"   5b cells with 1 / 2 / 3 or more parts not zero at steps 0, 1, 2, 3, 5, 10, 100, {STEPS}: " + "; ".join(f"{t}: {S[t][1]}/{S[t][2]}/{S[t][3]}" for t in (0, 1, 2, 3, 5, 10, 100, STEPS)))
        oth = [S[t][4] for t in range(STEPS + 1)]
        say(f"   5c cells with a part other than part j not zero: at steps 0 to 10: {oth[:11]}; steps with none: {sum(x == 0 for x in oth)} of {STEPS + 1}; largest: {max(oth)}; at step {STEPS}: {oth[-1]}")
        say(f"   5d cells not zero with part j zero: largest over all steps: {max(S[t][5] for t in S)}; at step {STEPS}: {S[STEPS][5]}")
        bl = [S[t][6] for t in range(STEPS + 1)]; first = next((t for t, b in enumerate(bl) if b >= FULL_BITS), None)
        say(f"   6 largest mantissa bits at steps 0 to 10: {bl[:11]}; largest over all steps: {max(bl)}; first step with at least {FULL_BITS} bits: {first}")
        say(f"   5e largest gap in bits between the largest and the smallest part of a cell, at steps 0, 1, 2, 3, 5, 10, 20, 50, 100, 500, {STEPS}: " + ", ".join(str(S[t][7]) for t in (0, 1, 2, 3, 5, 10, 20, 50, 100, 500, STEPS)))
        say(f"   5f gap in bits between the largest and the smallest cell, at the same steps: " + ", ".join(str(S[t][8]) for t in (0, 1, 2, 3, 5, 10, 20, 50, 100, 500, STEPS)))
        say(f"   7 at step {STEPS}, plate j: (parts not zero: cells): " + "; ".join(f"j={j}: " + ", ".join(f"({' '.join(str(m) for m in nzp)}): {n}" for (jj, nzp), n in sorted(last.items()) if jj == j) for j in range(8)))
    for d in ("review", "data", "logs"): (HERE / d).mkdir()
    (HERE / "review" / "review.txt").write_text("\n".join(OUT) + "\n"); (HERE / "data" / "per_step.tsv").write_text("\n".join(per_step) + "\n")
    (HERE / "data" / "parts_by_plate_at_picked_steps.tsv").write_text("\n".join(picked) + "\n"); (HERE / "logs" / "run_log.txt").write_text("\n".join(OUT) + "\n")
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
