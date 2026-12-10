#!/usr/bin/env python3
"""
N = 8 epsilon sweep of 2026-12-09 (O8 + eps*E(0,1,0), 41 points log10(eps) = -1.0 .. -5.0, 512 bit,
every step saved to tau = 150): for each point and for tau in TAUS, read the saved state and check
whether the dominant 2x2 blocks have the conjugate-complex form [[x, y], [-y, x]] (2026-12-10).

Read-only: no engine run. Uses analyze() of compare_remainder_part_per_tau_n8_n64_n512_20261210.py
(dominant = stored exponent within 20 bits of the largest; rel_diag = (x00 - x11)/max|x|,
rel_off = (x01 + x10)/max|x|, the division only to report digits).

Per (point, tau):
  winner   : "C" if all dominant entries have a, b, c in {0,1}; "C3" if none has; "mixed" otherwise
  n_dom
  max|rel_diag|, max|rel_off| over the dominant blocks
  for the {0,1}x{0,1} blocks (b = 0, 1) alone: rel_diag (to follow the seed pair even when not dominant
  the block is listed only if it holds dominant entries)

Outputs: runs/n8_sweep_conjugate_form_20261210/{form_check.tsv, summary.json}
"""
import json
import os
import sys

import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from compare_remainder_part_per_tau_n8_n64_n512_20261210 import analyze

SWEEP = os.path.join(SCRIPT_DIR, "..", "bigexp_v0_2_sparse", "runs", "n8_eps_sweep_winner_20261209", "per_run")
OUT = os.path.join(SCRIPT_DIR, "runs", "n8_sweep_conjugate_form_20261210")
TAUS = [30, 40, 50, 75, 100, 125, 150]


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    names = sorted(n for n in os.listdir(SWEEP) if n.endswith("_p512"))
    for name in names:
        x = int(name.split("_")[1][1:])  # log10eps_m10_p512 -> 10 -> -1.0
        log10eps = -x / 10.0
        for tau in TAUS:
            p = os.path.join(SWEEP, name, "states", f"state_tau_{tau:06d}.tri2")
            if not os.path.exists(p):
                continue
            r, blocks = analyze(8, p, tau)
            pos = r["ref_piece_positions"].split()
            n_c = sum(1 for s in pos if all(ch in "01" for ch in s))
            winner = "C" if n_c == len(pos) else ("C3" if n_c == 0 else "mixed")
            with mpmath.workprec(200):
                md = max((abs(mpmath.mpf(b["rel_diag"])) for b in blocks), default=mpmath.mpf(0))
                mo = max((abs(mpmath.mpf(b["rel_off"])) for b in blocks), default=mpmath.mpf(0))
                c_blocks = [b for b in blocks if b["a_pair"] == [0, 1] and b["c_pair"] == [0, 1] and b["b"] in (0, 1)]
                row = {
                    "log10eps": log10eps, "tau": tau, "winner": winner, "n_dom": r["n_dom"], "n_blocks": len(blocks),
                    "max_abs_rel_diag": mpmath.nstr(md, 5), "max_abs_rel_off": mpmath.nstr(mo, 5),
                    "C_block_b0_rel_diag": next((b["rel_diag"] for b in c_blocks if b["b"] == 0), ""),
                    "C_block_b1_rel_diag": next((b["rel_diag"] for b in c_blocks if b["b"] == 1), ""),
                    "C_block_b0_rel_off": next((b["rel_off"] for b in c_blocks if b["b"] == 0), ""),
                }
            rows.append(row)
        print(name, "done", flush=True)
    cols = ["log10eps", "tau", "winner", "n_dom", "n_blocks", "max_abs_rel_diag", "max_abs_rel_off",
            "C_block_b0_rel_diag", "C_block_b1_rel_diag", "C_block_b0_rel_off"]
    with open(os.path.join(OUT, "form_check.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump({"taus": TAUS, "rows": rows}, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
