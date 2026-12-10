#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8, O8 + eps*E(0,1,0) with eps = 1/80000 (= (512/10000)/64^2), 512 bit, tau = 500, every step saved
(2026-12-10).

Purpose: predictor for N = 512 (O8xO8xO8) with a single seed (0,1,0) = 512/10000, under the reading
"a single seed is diluted by 1/64 per extra O8 factor". Reads the winner (C or C3).

Same engine call and same readout as run_n8_seed_over64_and_over4096_20261210.py (its main() is reused
with CASES and OUT replaced). Engine unmodified, exact rational seed, no random numbers, no normalization.

Outputs: runs/n8_seed_1over80000_20261210/ (per_step.tsv, summary.json, console.txt; states/ not committed)
"""
import sys

sys.dont_write_bytecode = True
import run_n8_seed_over64_and_over4096_20261210 as base  # noqa: E402

base.CASES = [("eps_1over80000", "1/80000")]
base.OUT = base.HERE / "runs" / "n8_seed_1over80000_20261210"

if __name__ == "__main__":
    base.main()
