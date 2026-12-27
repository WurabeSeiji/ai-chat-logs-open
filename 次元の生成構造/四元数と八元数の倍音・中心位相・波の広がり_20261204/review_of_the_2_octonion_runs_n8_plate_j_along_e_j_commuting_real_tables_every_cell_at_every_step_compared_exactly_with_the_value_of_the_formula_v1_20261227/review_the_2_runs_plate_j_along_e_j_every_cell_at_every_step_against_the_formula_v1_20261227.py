#!/usr/bin/env python3
"""査読：八元数の走行 2 本（板 j を e_j の向きに置いた初期値 2 組）の全セル・全歩を式の値と厳密に照合する。v1、2026-12-27

定義は同じフォルダの「定義_査読_八元数の走行2本_板jをe_jの向きに置いた初期値_全セル全歩を式の値と厳密に照合_20261227.md」。
保存済みの状態ファイルを読むだけ。Tri の演算はしない。走行系は動かさない。整数だけで比べる（丸め無し、割り算無し）。
出力は review/、data/、logs/、sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import hashlib, sys, time
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RUNDIR = F / "run_n8_octonion_plate_j_along_e_j_commuting_real_tables_2_sets_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227"
INITDIR = F / "octonion_initial_value_sets_n8_plate_j_along_e_j_with_commuting_real_tables_4_plates_square_plus_and_4_plates_square_minus_2_sets_initial_values_only_20261227"
SETS = ["set_1_x_is_0_-1_1_0_cells_are_0_or_plus_minus_e_j", "set_2_x_is_1_1_-2_-1_cells_are_0_or_plus_minus_1_2_4_8_times_e_j"]
STEPS = 1000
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
def read_state(path):  # E_DEC（整数）と {(i, j, k): 8 成分の (m, e) か None}。ゼロでない成分を持つセルだけ返す
    E = None; cells = {}; body = False
    for ln in path.read_text().splitlines():
        if not ln or ln[0] == "#": continue
        t = ln.split()
        if not body:
            if t[0] == "E_DEC": E = int(t[1])
            elif t[0] == "FORMAT":
                if t[1] != "BIGEXP_OCTONION_HEX": raise RuntimeError(f"format {t[1]} in {path.name}")
                body = True
            continue
        v = tuple(part(t[3 + 2 * x], t[4 + 2 * x]) for x in range(8))
        if any(x is not None for x in v): cells[(int(t[0]), int(t[1]), int(t[2]))] = v
    return E, cells

def main():
    for d in ("review", "data", "logs"):
        if (HERE / d).exists(): print(f"the folder {d} exists already; nothing is overwritten; stopped"); return 1
    say(f"review made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    rows = [l.rstrip("\n").split("\t") for l in (RUNDIR / "sha256.tsv").read_text().splitlines() if l.strip()]
    ok = sum((RUNDIR / r[1]).is_file() and sha(RUNDIR / r[1]) == r[0] for r in rows)
    say(f"1 sha256.tsv of the run folder: {ok} of {len(rows)} lines equal to the hash computed again")
    per_step = ["set\ttau\tcells_not_zero\tset_of_cells_differs_from_the_initial_value\tcells_with_a_part_other_than_j\tcells_with_mantissa_not_1_bit\tcells_with_sign_not_as_the_formula\tcells_with_exponent_not_as_the_formula\tE_DEC_number_of_bits"]
    for name in SETS:
        D = RUNDIR / "runs" / name; say(f"== {name} ==")
        rows = [l.split("\t") for l in (D / "states_sha256.tsv").read_text().splitlines() if l.strip()]
        ok = sum((D / r[1]).is_file() and sha(D / r[1]) == r[0] for r in rows)
        say(f"   2 states_sha256.tsv: {ok} of {len(rows)} lines equal to the hash computed again")
        same = (D / "states" / "state_tau_000000.tri2").read_bytes() == (INITDIR / "init" / f"{name}.tri2").read_bytes()
        say(f"   3 the state file of step 0 is the initial value file byte for byte: {same}")
        nfiles = len(list((D / "states").glob("state_tau_*.tri2")))
        say(f"   4 engine exit code: {(D / 'engine_exit_code.txt').read_text().strip()!r}; stderr bytes: {(D / 'engine_stderr.txt').stat().st_size}; state files: {nfiles}")
        T = [l.split("\t") for l in (D / "trajectory.tsv").read_text().splitlines()]; h = T[0]; T = T[1:]
        nz = [int(r[h.index("nz")]) for r in T]; kt = {int(r[h.index("tau")]): int(r[h.index("k_tri")]) for r in T}
        say(f"   5 nz smallest {min(nz)}, largest {max(nz)}; k_tri at step 1: {kt[1]}; k_tri at steps 2 to {STEPS} (value: steps): {dict(sorted(Counter(v for t, v in kt.items() if t >= 2).items()))}")
        sj = [l.split("\t") for l in (INITDIR / "counts" / f"s_j_and_S_j_{name}.tsv").read_text().splitlines()]; hh = sj[0]
        S = {int(r[hh.index("j")]): int(r[hh.index("S_j")]) for r in sj[1:]}
        say(f"      S_j read from the folder of the initial values: {S}")
        E0, init = read_state(INITDIR / "init" / f"{name}.tri2")
        tot = Counter(); first = []; L = 0  # L = (3^t - 1) / 2 を L -> 3 L + 1 で進める
        for t in range(STEPS + 1):
            if t > 0: L = 3 * L + 1
            E, got = read_state(D / "states" / f"state_tau_{t:06d}.tri2")
            dset = set(got) != set(init); other = mant = sign = expo = 0
            for c in sorted(set(got) & set(init)):
                j = c[1]; v = got[c]; v0 = init[c][j]
                if any(x is not None for m, x in enumerate(v) if m != j): other += 1
                if v[j] is None: continue
                m, e = v[j]; want_sign = (1 if v0[0] > 0 else -1) * ((-1) ** t if S[j] < 0 else 1)
                bm = abs(m) != 1; bs = (1 if m > 0 else -1) != want_sign; be = e + E != v0[1] + E0 + L
                mant += bm; sign += bs; expo += be
                if (bm or bs or be) and len(first) < 5: first.append(f"tau {t} cell {c}: m {m if abs(m) < 10**6 else str(abs(m).bit_length()) + ' bits'}, sign wrong {bs}, exponent wrong {be}")
            tot["steps_with_a_different_set_of_cells"] += dset; tot["other_part"] += other; tot["mantissa"] += mant; tot["sign"] += sign; tot["exponent"] += expo; tot["cells_compared"] += len(set(got) & set(init))
            per_step.append(f"{name}\t{t}\t{len(got)}\t{int(dset)}\t{other}\t{mant}\t{sign}\t{expo}\t{E.bit_length()}")
        say(f"   6 every cell at every step against the formula, steps 0 to {STEPS} (cells compared in total: {tot['cells_compared']}):")
        say(f"      steps in which the set of cells not zero differs from the initial value: {tot['steps_with_a_different_set_of_cells']} of {STEPS + 1}")
        say(f"      cells with a part other than part j not zero: {tot['other_part']}")
        say(f"      cells whose mantissa is not 1 bit: {tot['mantissa']}")
        say(f"      cells whose sign is not as the formula: {tot['sign']}")
        say(f"      cells whose exponent (with E_DEC) is not as the formula: {tot['exponent']}")
        say(f"      first disagreements (up to 5): {first if first else 'none'}")
        sz = [(D / "states" / f"state_tau_{t:06d}.tri2").stat().st_size for t in range(STEPS + 1)]
        say(f"   7 state file sizes in bytes: smallest {min(sz)}, largest {max(sz)}; steps 0 to 8: {sz[:9]}")
    for d in ("review", "data", "logs"): (HERE / d).mkdir()
    (HERE / "review" / "review.txt").write_text("\n".join(OUT) + "\n"); (HERE / "data" / "per_step.tsv").write_text("\n".join(per_step) + "\n")
    (HERE / "logs" / "run_log.txt").write_text("\n".join(OUT) + "\n")
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
