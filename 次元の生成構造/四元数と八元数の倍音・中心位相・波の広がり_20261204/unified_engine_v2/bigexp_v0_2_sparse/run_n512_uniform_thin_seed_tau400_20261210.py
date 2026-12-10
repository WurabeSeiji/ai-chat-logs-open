#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512, uniform thin seed without defect: O8 (x) O8 (x) (O8 + eps*E(0,1,0)), eps = 1/640000, 512 bit,
tau = 400 (2026-12-10).

Initial value (exact, written as a .tri2 DEC file): the table O8xO8xO8 (262,144 entries +-1) plus 4,096 seeds,
one in every quotient piece where O8(A,B,C)*O8(P,Q,R) is nonzero, at
(i,j,k) = (64A+8P+0, 64B+8Q+1, 64C+8R+0) with value O8(A,B,C)*O8(P,Q,R)*eps. This is exactly the product form
O8 (x) O8 (x) (O8 + eps*E(0,1,0)): no quotient piece is special. No random numbers. Engine unmodified,
no normalization added.

Purpose: separate the two candidate causes of the loss of quotient-side uniformity seen at tau ~ 85 in N = 512
(single seed 64/10000 of today; uniform seed + one defect of 2026-12-09): "the seed is non-uniform" or
"two stacked O8 tables". Here the seed is uniform, so only rounding can start a non-uniformity.
Comparison runs with the same eps: N = 8 (runs/n8_seed_over64_and_over4096_20261210, C3 side) and
N = 64 uniform (runs/n64_uniform_thin_seed_20261210, C3 side, 64 pieces kept to tau = 500).

Readout: analyze() of bigexp_v0_1/compare_remainder_part_per_tau_n8_n64_n512_20261210.py
(dominant = stored exponent within 20 bits of the largest).

Usage:
  python3 run_n512_uniform_thin_seed_tau400_20261210.py              # build init, run, analyze
  python3 run_n512_uniform_thin_seed_tau400_20261210.py --resume T   # continue from saved tau T, then analyze
  python3 run_n512_uniform_thin_seed_tau400_20261210.py --analyze    # analyze saved states only

Outputs: runs/n512_uniform_thin_seed_tau400_20261210/
  init_uniform_seed.tri2 (not committed: large), init_meta.json,
  run_p512/ and run_p512_resume_from<T>/ (engine output; states/ not committed),
  per_tau.tsv, per_tau_compact.tsv, blocks.tsv, summary.json
"""
import hashlib
import json
import pathlib
import subprocess
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n512_uniform_thin_seed_tau400_20261210"
RUN = OUT / "run_p512"
INIT = OUT / "init_uniform_seed.tri2"
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
sys.path.insert(0, "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127")
import tri_bigexp_io as tbio  # noqa: E402
from compare_remainder_part_per_tau_n8_n64_n512_20261210 import analyze  # noqa: E402
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

EPS = Fraction(1, 640000)
STEPS = 400
PREC = 512
SAVE = ([0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 85, 90, 95] + list(range(100, 201, 10))
        + [225, 250, 275, 300, 325, 350, 375, 400])


def cp(v):
    if v is None:
        return "-"
    if isinstance(v, list):
        return "[" + ", ".join(cp(x) for x in v) + "]"
    if abs(v) < 10 ** 6:
        return str(v)
    return ("-" if v < 0 else "") + f"2^{abs(v).bit_length()}"


def build_init():
    O8 = make_mult_table(8)
    nzs = [(a, b, c, O8[a][b][c]) for a in range(8) for b in range(8) for c in range(8) if O8[a][b][c] != 0]
    ent = {}
    n_seed = 0
    for (A, B, C, s1) in nzs:
        for (P, Q, R, s2) in nzs:
            for (a, b, c, s3) in nzs:
                ent[(64 * A + 8 * P + a, 64 * B + 8 * Q + b, 64 * C + 8 * R + c)] = Fraction(s1 * s2 * s3)
            key = (64 * A + 8 * P + 0, 64 * B + 8 * Q + 1, 64 * C + 8 * R + 0)
            assert key not in ent  # (0,1,0) is a zero of the O8 table
            ent[key] = Fraction(s1 * s2) * EPS
            n_seed += 1
    assert len(ent) == 262144 + 4096 and n_seed == 4096
    tbio.write_bigexp_state_dec(str(INIT), 512, ent, E=0, tau=0, prec_bits=PREC)
    sha = hashlib.sha256(INIT.read_bytes()).hexdigest()
    (OUT / "init_meta.json").write_text(json.dumps(
        {"N": 512, "form": "O8 x O8 x (O8 + eps*E(0,1,0))", "eps": str(EPS), "n_table": 262144, "n_seed": n_seed,
         "sha256": sha}, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"init written: nz={len(ent)} sha256={sha}", flush=True)


def run(d, init, steps, save):
    d.mkdir(parents=True, exist_ok=True)
    args = [str(ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(steps), "--threads", "10",
            "--save-steps", ",".join(map(str, save)), "--out-dir", str(d)]
    (d / "run_args.json").write_text(json.dumps(args, ensure_ascii=False, indent=1), encoding="utf-8")
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
        r = subprocess.run(args, stdout=so, stderr=se)
    print(f"engine rc={r.returncode} elapsed={time.time() - t0:.1f}s dir={d.name}", flush=True)
    if r.returncode != 0:
        raise SystemExit("engine failed")


def state_path(tau):
    for d in sorted(OUT.glob("run_p512*")):
        p = d / "states" / f"state_tau_{tau:06d}.tri2"
        if p.exists():
            return p
    return None


def analyze_all():
    rows, allblocks = [], []
    for tau in SAVE:
        p = state_path(tau)
        if p is None:
            print(f"missing tau={tau}", flush=True)
            continue
        res, blocks = analyze(512, str(p), tau)
        pos = res["ref_piece_positions"].split()
        n_c = sum(1 for s in pos if all(ch in "01" for ch in s))
        res["ref_piece_n_dom_C"] = n_c
        res["ref_piece_side"] = "C" if n_c == len(pos) else ("C3" if n_c == 0 else "mixed")
        res["state_dir"] = p.parent.parent.name
        rows.append(res)
        allblocks.extend(blocks)
        print(json.dumps({k: (cp(v) if k.startswith("top_rel") else v) for k, v in res.items() if k != "ref_piece_positions"},
                         ensure_ascii=False), flush=True)
    cols = ["N", "tau", "nz", "n_dom", "n_pieces_dom", "top_rel_q000", "top_rel_outside_q000", "top_rel_a_pairs",
            "top_rel_b_pairs", "top_rel_c_pairs", "ref_piece", "ref_piece_n_dom", "ref_piece_n_dom_C", "ref_piece_side",
            "state_dir", "ref_piece_positions"]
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
    (OUT / "summary.json").write_text(json.dumps({"eps": str(EPS), "prec": PREC, "steps": STEPS, "save": SAVE, "per_tau": rows},
                                                 ensure_ascii=False, indent=1), encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if "--resume" in sys.argv:
        t = int(sys.argv[sys.argv.index("--resume") + 1])
        src = state_path(t)
        if src is None:
            raise SystemExit(f"no saved state at tau={t}")
        run(OUT / f"run_p512_resume_from{t}", src, STEPS - t, [s for s in SAVE if s > t])
    elif "--analyze" not in sys.argv:
        build_init()
        run(RUN, INIT, STEPS, SAVE)
    analyze_all()


if __name__ == "__main__":
    main()
