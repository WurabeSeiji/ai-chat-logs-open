#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512, O8xO8xO8 + single seed (0,1,0) = 64/10000, 512 bit, tau = 150 (2026-12-10).

Purpose: the saved run with seed 1/10000 (runs/n512_background_20261208/I1_prec512) ends on the
"C" side (only the 8 entries with all indices in {0,1} stay), while N = 8 and N = 64 with the same seed
end on the "C3" side (48 remainder positions, later one S1-type pair). Reading under test: a single seed
is diluted by 1/64 per extra O8 factor. With the seed multiplied by 64, N = 512 should then follow
N = 64 (seed 1/10000): C3 side. Also read how many quotient pieces keep dominant entries.

Engine: tri_bigexp_sparse_engine, unmodified. Same init file as the 2026-12-08 run
(runs/init_O8xO8xO8_N512_20261208/init_O8xO8xO8_N512.tri2, exact +-1), seed is an exact rational,
no random numbers, no normalization added.

Readout: analyze() of bigexp_v0_1/compare_remainder_part_per_tau_n8_n64_n512_20261210.py
(dominant = stored exponent within 20 bits of the largest).

Record of the actual execution (2026-12-10): the first run (run_p512/) stopped at tau = 35 when the
session that launched it ended (no engine error). It was continued from the saved state_tau_000035.tri2
with --resume (run_p512_resume_from35/). The engine counts on from the TAU in the file. Note: a resumed
run is not bit-identical to an uninterrupted one (runs/verify_resume_equiv_n64_20261209: exact_match false),
because the saved state carries the 512-bit mantissa only; the difference is of rounding size.

Usage:
  python3 run_n512_single_seed_64e-4_tau150_20261210.py            # run engine, then analyze
  python3 run_n512_single_seed_64e-4_tau150_20261210.py --resume   # continue from tau = 35, then analyze
  python3 run_n512_single_seed_64e-4_tau150_20261210.py --analyze  # analyze saved states only

Outputs: runs/n512_single_seed_64e-4_tau150_20261210/
  run_p512/ (engine output; states/ is not committed), per_tau.tsv, per_tau_compact.tsv, blocks.tsv, summary.json
"""
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
INIT = HERE / "runs" / "init_O8xO8xO8_N512_20261208" / "init_O8xO8xO8_N512.tri2"
OUT = HERE / "runs" / "n512_single_seed_64e-4_tau150_20261210"
RUN = OUT / "run_p512"
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
from compare_remainder_part_per_tau_n8_n64_n512_20261210 import analyze  # noqa: E402

RESUME_TAU = 35
RUN2 = OUT / f"run_p512_resume_from{RESUME_TAU}"
SEED = "0,1,0,64/10000"
STEPS = 150
PREC = 512
SAVE = [0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 90, 100, 110, 120, 130, 140, 150]


def cp(v):
    if v is None:
        return "-"
    if isinstance(v, list):
        return "[" + ", ".join(cp(x) for x in v) + "]"
    if abs(v) < 10 ** 6:
        return str(v)
    return ("-" if v < 0 else "") + f"2^{abs(v).bit_length()}"


def run_engine():
    RUN.mkdir(parents=True, exist_ok=True)
    args = [str(ENGINE), "--init-file", str(INIT), "--seed", SEED, "--prec", str(PREC), "--steps", str(STEPS),
            "--threads", "10", "--save-steps", ",".join(map(str, SAVE)), "--out-dir", str(RUN)]
    (RUN / "run_args.json").write_text(json.dumps(args, ensure_ascii=False, indent=1), encoding="utf-8")
    t0 = time.time()
    with open(RUN / "stdout.txt", "w") as so, open(RUN / "stderr.txt", "w") as se:
        r = subprocess.run(args, stdout=so, stderr=se)
    print(f"engine rc={r.returncode} elapsed={time.time() - t0:.1f}s", flush=True)
    if r.returncode != 0:
        raise SystemExit("engine failed")


def run_resume():
    RUN2.mkdir(parents=True, exist_ok=True)
    src = RUN / "states" / f"state_tau_{RESUME_TAU:06d}.tri2"
    args = [str(ENGINE), "--init-file", str(src), "--prec", str(PREC), "--steps", str(STEPS - RESUME_TAU),
            "--threads", "10", "--save-steps", ",".join(str(t) for t in SAVE if t > RESUME_TAU), "--out-dir", str(RUN2)]
    (RUN2 / "run_args.json").write_text(json.dumps(args, ensure_ascii=False, indent=1), encoding="utf-8")
    t0 = time.time()
    with open(RUN2 / "stdout.txt", "w") as so, open(RUN2 / "stderr.txt", "w") as se:
        r = subprocess.run(args, stdout=so, stderr=se)
    print(f"resume engine rc={r.returncode} elapsed={time.time() - t0:.1f}s", flush=True)
    if r.returncode != 0:
        raise SystemExit("engine failed")


def state_path(tau):
    p = RUN / "states" / f"state_tau_{tau:06d}.tri2"
    if tau > RESUME_TAU and not p.exists():
        p = RUN2 / "states" / f"state_tau_{tau:06d}.tri2"
    return p


def analyze_all():
    rows, allblocks = [], []
    for tau in SAVE:
        p = state_path(tau)
        if not p.exists():
            print(f"missing tau={tau}", flush=True)
            continue
        res, blocks = analyze(512, str(p), tau)
        pos = res["ref_piece_positions"].split()
        n_c = sum(1 for s in pos if all(ch in "01" for ch in s))
        res["ref_piece_n_dom_C"] = n_c
        res["ref_piece_side"] = "C" if n_c == len(pos) else ("C3" if n_c == 0 else "mixed")
        rows.append(res)
        allblocks.extend(blocks)
        print(json.dumps({k: (cp(v) if k.startswith("top_rel") else v) for k, v in res.items() if k != "ref_piece_positions"},
                         ensure_ascii=False), flush=True)
    cols = ["N", "tau", "nz", "n_dom", "n_pieces_dom", "top_rel_q000", "top_rel_outside_q000", "top_rel_a_pairs",
            "top_rel_b_pairs", "top_rel_c_pairs", "ref_piece", "ref_piece_n_dom", "ref_piece_n_dom_C", "ref_piece_side",
            "ref_piece_positions"]
    with open(OUT / "per_tau.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    ccols = [c for c in cols if c != "ref_piece_positions"]
    with open(OUT / "per_tau_compact.tsv", "w") as f:
        f.write("\t".join(ccols) + "\n")
        for r in rows:
            f.write("\t".join(cp(r[c]) if c.startswith("top_rel") else str(r[c]) for c in ccols) + "\n")
    bcols = ["N", "tau", "piece", "b", "a_pair", "c_pair", "x00", "x01", "x10", "x11", "rel_diag", "rel_off"]
    with open(OUT / "blocks.tsv", "w") as f:
        f.write("\t".join(bcols) + "\n")
        for b in allblocks:
            f.write("\t".join(str(b[c]) for c in bcols) + "\n")
    (OUT / "summary.json").write_text(json.dumps({"seed": SEED, "prec": PREC, "steps": STEPS, "save": SAVE, "per_tau": rows},
                                                 ensure_ascii=False, indent=1), encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if "--resume" in sys.argv:
        run_resume()
    elif "--analyze" not in sys.argv:
        run_engine()
    analyze_all()


if __name__ == "__main__":
    main()
