#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8, O8 + eps*E(0,1,0) with eps = 1/640000 (= (1/10000)/64) and eps = 1/40960000 (= (1/10000)/64^2),
512 bit, tau = 500, every step saved (2026-12-10).

Purpose: test the reading "the single seed 1/10000 placed in N = 512 (O8xO8xO8) acts like the N = 8 seed
with eps divided by 64". Compare the winner (C: all dominant entries in {0,1}^3; C3: the 48 entries) and
the diagonal deviation (x00 - x11)/max|x| of the {0,1}x{0,1} blocks with the saved N = 512 run
runs/n512_background_20261208/I1_prec512 (read by bigexp_v0_1/compare_remainder_part_per_tau_n8_n64_n512_20261210.py).

Engine: tri_bigexp_sparse_engine, unmodified. Initial values are exact rationals (no random numbers).
No normalization is added. The readout uses analyze() of the bigexp_v0_1 script above
(dominant = stored exponent within 20 bits of the largest; rel_diag, rel_off divided by max|x| only to
report digits).

Outputs: runs/n8_seed_over64_and_over4096_20261210/
  <case>/ (engine output: run_meta.json, trajectory.tsv, states/)   states/ is not committed
  per_step.tsv, summary.json, console.txt (stdout of this script, written by the caller)
"""
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n8_seed_over64_and_over4096_20261210"
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
from compare_remainder_part_per_tau_n8_n64_n512_20261210 import analyze  # noqa: E402

CASES = [("eps_1over640000", "1/640000"), ("eps_1over40960000", "1/40960000")]
STEPS = 500
PREC = 512


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    summ = {"engine": str(ENGINE), "prec": PREC, "steps": STEPS, "cases": []}
    for name, eps in CASES:
        d = OUT / name
        d.mkdir(exist_ok=True)
        args = [str(ENGINE), "--init", "O8", "--seed", f"0,1,0,{eps}", "--prec", str(PREC),
                "--steps", str(STEPS), "--threads", "1", "--save-every", "1", "--out-dir", str(d)]
        (d / "run_args.json").write_text(json.dumps(args, ensure_ascii=False, indent=1), encoding="utf-8")
        t0 = time.time()
        r = subprocess.run(args, capture_output=True, text=True)
        (d / "stdout.txt").write_text(r.stdout, encoding="utf-8")
        (d / "stderr.txt").write_text(r.stderr, encoding="utf-8")
        el = time.time() - t0
        print(f"{name}: rc={r.returncode} elapsed={el:.1f}s", flush=True)
        if r.returncode != 0:
            raise SystemExit(f"engine failed for {name}")
        first_c = first_c3 = None
        for tau in range(STEPS + 1):
            p = d / "states" / f"state_tau_{tau:06d}.tri2"
            res, blocks = analyze(8, str(p), tau)
            pos = res["ref_piece_positions"].split()
            n_c = sum(1 for s in pos if all(ch in "01" for ch in s))
            winner = "C" if n_c == len(pos) else ("C3" if n_c == 0 else "mixed")
            cb = {b["b"]: b for b in blocks if b["a_pair"] == [0, 1] and b["c_pair"] == [0, 1] and b["b"] in (0, 1)}
            rows.append({
                "case": name, "eps": eps, "tau": tau, "winner": winner, "n_dom": res["n_dom"], "n_dom_C": n_c,
                "top_rel_a_pairs": res["top_rel_a_pairs"],
                "C_b0_rel_diag": cb[0]["rel_diag"] if 0 in cb else "", "C_b1_rel_diag": cb[1]["rel_diag"] if 1 in cb else "",
                "C_b0_rel_off": cb[0]["rel_off"] if 0 in cb else "",
            })
            if winner == "C" and first_c is None:
                first_c = tau
            if winner == "C3" and first_c3 is None:
                first_c3 = tau
        last = rows[-1]
        summ["cases"].append({"case": name, "eps": eps, "elapsed_sec": el, "winner_tau500": last["winner"],
                              "n_dom_tau500": last["n_dom"], "first_tau_pure_C": first_c, "first_tau_pure_C3": first_c3})
    cols = ["case", "eps", "tau", "winner", "n_dom", "n_dom_C", "top_rel_a_pairs", "C_b0_rel_diag", "C_b1_rel_diag", "C_b0_rel_off"]
    with open(OUT / "per_step.tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    (OUT / "summary.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps(summ, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
