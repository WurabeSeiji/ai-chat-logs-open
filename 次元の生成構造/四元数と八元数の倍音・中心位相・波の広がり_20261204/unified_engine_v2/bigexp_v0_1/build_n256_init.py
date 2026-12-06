#!/usr/bin/env python3
"""
Standalone N=256 (H4 x O8 x M8) Analytical Vacuum & Localized Probe Initial-State Builder.

Generates exact multiprecision (600-bit internal, 170-digit decimal output) initial states
compatible with tri_bigexp_mp_engine (--init-file + optional --seed-imag args).

Presets:
  vacuum             : Pure analytical stable background H256 = (H4/4) x (O8/8) x M8_unit (nz=8192)
  case1_1cell_O8     : H256 + eps * [(S=0,0,0) x O8 x M_probe] (real control)
  case2_2cell_C2_asym: H256 + eps * [C2{0,1} x O8 x M_probe] + i*eps_im * [shift(S=0,1 -> 2,3 via B_cell=2) x O8 x M_probe]
  case3_cross_layer  : H256 + eps * [(S=0,0,0) x H4{0..3} x M_probe] + i*eps_im * [(S=1,0,1) x H4'{0,1,4,5} x M_probe]
  all                : Build all 4 presets
"""

from __future__ import annotations
import argparse
import json
import os
import sys
import time
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8

DEFAULT_H_SRC = os.path.join(
    SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2"
)
DEFAULT_OUT_DIR = os.path.join(SCRIPT_DIR, "runs", "n256_inits_v1")


def parse_rational_or_dec(s: str) -> mpmath.mpf:
    if "/" in s:
        a, b = s.split("/", 1)
        return mpmath.mpf(a.strip()) / mpmath.mpf(b.strip())
    return mpmath.mpf(s.strip())


def build_H256_background(h64_unit: dict) -> dict:
    """Build unit-Frobenius-norm H256 = (H4 / 4) (x) H64_unit."""
    H4 = make_mult_table(4)
    out = {}
    with mpmath.workprec(600):
        inv4 = mpmath.mpf(1) / 4
        for s1 in range(4):
            for s2 in range(4):
                for s3 in range(4):
                    vh = H4[s1][s2][s3]
                    if vh == 0:
                        continue
                    coef = mpmath.mpf(vh) * inv4
                    b1, b2, b3 = s1 * 64, s2 * 64, s3 * 64
                    for (i1, j1, k1), v64 in h64_unit.items():
                        out[(b1 + i1, b2 + j1, b3 + k1)] = coef * v64
    return out


def build_unit_n256_probe(
    cell_triples: list[tuple[int, int, int, int]],
    site_triples: list[tuple[int, int, int, int]],
    m8_unit: dict,
    active_ac: list[int],
    probe_b: list[int],
) -> dict:
    """Build unit-Frobenius-norm probe on N=256 in probe_b channel."""
    with mpmath.workprec(600):
        raw = {}
        for s1, s2, s3, vs in cell_triples:
            if vs == 0:
                continue
            for a1, a2, a3, va in site_triples:
                if va == 0:
                    continue
                vsa = mpmath.mpf(vs * va)
                bi, bj, bk = s1 * 64 + a1 * 8, s2 * 64 + a2 * 8, s3 * 64 + a3 * 8
                for a in active_ac:
                    for idx_b, b in enumerate(probe_b):
                        for c in active_ac:
                            val = vsa * m8_unit[(a, idx_b, c)]
                            key = (bi + a, bj + b, bk + c)
                            raw[key] = raw.get(key, mpmath.mpf(0)) + val
        nrm = mpmath.sqrt(sum(v * v for v in raw.values()))
        if nrm == 0:
            raise ValueError("Probe norm is zero")
        return {k: v / nrm for k, v in raw.items() if v != 0}


def build_preset(
    preset: str,
    h256: dict,
    m8_unit: dict,
    active_ac: list[int],
    probe_b: list[int],
    eps: mpmath.mpf,
    eps_im: mpmath.mpf,
) -> tuple[dict, dict, dict]:
    """Return (real_entries_mpf, imag_entries_mpf, extra_meta)."""
    H4 = make_mult_table(4)
    O8 = make_mult_table(8)

    o8_all = [(i, j, k, O8[i][j][k]) for i in range(8) for j in range(8) for k in range(8) if O8[i][j][k] != 0]
    h4_0123 = [(i, j, k, O8[i][j][k]) for i in range(4) for j in range(4) for k in range(4) if O8[i][j][k] != 0]
    sub_p = [0, 1, 4, 5]
    h4_0145 = [(i, j, k, O8[i][j][k]) for i in sub_p for j in sub_p for k in sub_p if O8[i][j][k] != 0]

    real_entries = dict(h256)
    imag_entries: dict = {}
    desc = ""

    with mpmath.workprec(600):
        if preset == "vacuum":
            desc = "Pure analytical background H256 = (H4/4) x (O8/8) x M8_unit"
        elif preset == "case1_1cell_O8":
            desc = "H256 + real O8 probe localized at cell S=0"
            pr = build_unit_n256_probe([(0, 0, 0, 1)], o8_all, m8_unit, active_ac, probe_b)
            for k, v in pr.items():
                real_entries[k] = real_entries.get(k, mpmath.mpf(0)) + eps * v
        elif preset == "case2_2cell_C2_asym":
            desc = "H256 + real C2{0,1} x O8 probe + asymmetric imag shift (S=0,1 -> 2,3 via B_cell=2) x O8"
            c2_cells = [(i, j, k, H4[i][j][k]) for i in range(2) for j in range(2) for k in range(2) if H4[i][j][k] != 0]
            shift_cells = [(s1, 2, s3, H4[s1][2][s3]) for s1 in range(2) for s3 in range(2, 4) if H4[s1][2][s3] != 0]
            pr_re = build_unit_n256_probe(c2_cells, o8_all, m8_unit, active_ac, probe_b)
            pr_im = build_unit_n256_probe(shift_cells, o8_all, m8_unit, active_ac, probe_b)
            for k, v in pr_re.items():
                real_entries[k] = real_entries.get(k, mpmath.mpf(0)) + eps * v
            for k, v in pr_im.items():
                imag_entries[k] = imag_entries.get(k, mpmath.mpf(0)) + eps_im * v
        elif preset == "case3_cross_layer":
            desc = "H256 + real H4{0..3} at cell S=0 + imag tilted H4'{0,1,4,5} at cell S=1 (1,0,1)"
            pr_re = build_unit_n256_probe([(0, 0, 0, 1)], h4_0123, m8_unit, active_ac, probe_b)
            pr_im = build_unit_n256_probe([(1, 0, 1, 1)], h4_0145, m8_unit, active_ac, probe_b)
            for k, v in pr_re.items():
                real_entries[k] = real_entries.get(k, mpmath.mpf(0)) + eps * v
            for k, v in pr_im.items():
                imag_entries[k] = imag_entries.get(k, mpmath.mpf(0)) + eps_im * v
        else:
            raise ValueError(f"Unknown preset: {preset}")

        bg_norm = mpmath.sqrt(sum(v * v for v in h256.values()))
        re_norm = mpmath.sqrt(sum(v * v for v in real_entries.values()))
        im_norm = mpmath.sqrt(sum(v * v for v in imag_entries.values())) if imag_entries else mpmath.mpf(0)

    extra_meta = {
        "description": desc,
        "bg_nz": len(h256),
        "real_total_nz": len(real_entries),
        "imag_nz": len(imag_entries),
        "bg_norm": mpmath.nstr(bg_norm, 20),
        "real_total_norm": mpmath.nstr(re_norm, 20),
        "imag_norm": mpmath.nstr(im_norm, 20),
    }
    return real_entries, imag_entries, extra_meta


def write_preset_files(
    out_dir: str,
    preset: str,
    real_entries: dict,
    imag_entries: dict,
    meta: dict,
    digits: int = 170,
) -> dict:
    os.makedirs(out_dir, exist_ok=True)
    init_path = os.path.join(out_dir, f"init_{preset}.tri2")
    imag_path = os.path.join(out_dir, f"imag_args_{preset}.json")
    meta_path = os.path.join(out_dir, f"meta_{preset}.json")

    with mpmath.workprec(600):
        str_map = {k: mpmath.nstr(v, digits) for k, v in real_entries.items() if v != 0}
        imag_args = []
        for (i, j, k), v in sorted(imag_entries.items()):
            if v != 0:
                imag_args += ["--seed-imag", f"{i},{j},{k},{mpmath.nstr(v, digits)}"]

    tbio.write_bigexp_state_dec(init_path, 256, str_map, E=0, tau=0, prec_bits=512)
    with open(imag_path, "w", encoding="utf-8") as f:
        json.dump(imag_args, f, indent=2)
    meta["files"] = {
        "init_tri2": init_path,
        "imag_args_json": imag_path,
        "meta_json": meta_path,
    }
    with open(meta_path, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2, ensure_ascii=False)
    return meta


def main():
    ap = argparse.ArgumentParser(description="Build N=256 analytical vacuum & localized probe initial states.")
    ap.add_argument(
        "--preset",
        default="all",
        choices=["vacuum", "case1_1cell_O8", "case2_2cell_C2_asym", "case3_cross_layer", "all"],
        help="Preset to generate (default: all)",
    )
    ap.add_argument("--eps", default="16/100", help="Real probe amplitude (exact decimal or rational, default: 16/100)")
    ap.add_argument("--eps-im", default="8/100", help="Imag probe amplitude (exact decimal or rational, default: 8/100)")
    ap.add_argument("--h-src", default=DEFAULT_H_SRC, help="Source 512-bit N=64 state_tau_000400.tri2")
    ap.add_argument("--out-dir", default=DEFAULT_OUT_DIR, help="Output directory")
    args = ap.parse_args()

    t0 = time.time()
    h64_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(args.h_src)
    h256 = build_H256_background(h64_unit)

    with mpmath.workprec(600):
        eps = parse_rational_or_dec(args.eps)
        eps_im = parse_rational_or_dec(args.eps_im)

    presets = (
        ["vacuum", "case1_1cell_O8", "case2_2cell_C2_asym", "case3_cross_layer"]
        if args.preset == "all"
        else [args.preset]
    )

    for p in presets:
        re_ent, im_ent, extra = build_preset(p, h256, m8_unit, active_ac, probe_b, eps, eps_im)
        meta = {
            "N": 256,
            "preset": p,
            "eps": args.eps,
            "eps_im": args.eps_im,
            "active_ac": active_ac,
            "probe_b": probe_b,
            "h_src": args.h_src,
            **extra,
        }
        write_preset_files(args.out_dir, p, re_ent, im_ent, meta)
        print(
            f"[{p}] real_nz={meta['real_total_nz']} imag_nz={meta['imag_nz']} "
            f"bg_norm={meta['bg_norm']} re_norm={meta['real_total_norm']} im_norm={meta['imag_norm']}",
            flush=True,
        )

    print(f"Done in {time.time() - t0:.2f}s -> {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
