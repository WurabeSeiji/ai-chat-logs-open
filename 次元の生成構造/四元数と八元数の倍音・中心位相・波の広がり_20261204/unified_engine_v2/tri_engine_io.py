#!/usr/bin/env python3
"""
Python I/O & Two-Precision Verification Utility for tri_unified_mp_engine (v2.0).

Provides:
  - write_tri_state_dec(path, N, entries, E=0, tau=0):
      Export any arbitrary tensor (e.g. J3(O), Lie algebra structure constants,
      probed states) into a .tri file readable by the C++ engine without float64 loss.
  - load_tri_state_mpmath(path, prec_bits=None):
      Load a .tri HEX/DEC snapshot losslessly into mpmath.mpf sparse dict + exact Python int E.
  - load_trajectory(path):
      Load trajectory.tsv and reconstruct exact E(tau) from k_tri for pure-Tri runs.
  - compare_runs(dir_a, dir_b, prec_bits=512):
      Perform two-precision verification (Hexagon standard) between two engine output dirs.
"""

from __future__ import annotations
import json
import os
import sys
from fractions import Fraction
import mpmath


def hex_token_to_mpf(tok: str) -> mpmath.mpf:
    """Convert GMP HEX token '[-][0.]<hex>@<exp16_dec>' to exact mpmath.mpf."""
    if tok == "0":
        return mpmath.mpf(0)
    sign = -1 if tok.startswith("-") else 1
    body = tok[1:] if sign < 0 else tok
    mant_str, exp_str = body.split("@")
    exp16 = int(exp_str)
    if mant_str.startswith("0."):
        digits = mant_str[2:]
    else:
        digits = mant_str.replace(".", "")
    # Value = sign * int(digits, 16) * 16^(exp16 - len(digits))
    int_val = int(digits, 16)
    pow2 = 4 * (exp16 - len(digits))
    val = mpmath.ldexp(mpmath.mpf(int_val), pow2)
    return -val if sign < 0 else val


def write_tri_state_dec(path: str, N: int, entries: dict, E: int = 0, tau: int = 0, prec_bits: int = 256) -> None:
    """
    Write sparse dict {(i, j, k): val_str_or_Fraction_or_int} to .tri (FORMAT DEC).
    """
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    items = sorted(entries.items())
    with open(path, "w", encoding="utf-8") as f:
        f.write("# TRI_STATE_V2\n")
        f.write(f"N {N}\n")
        f.write(f"PREC_BITS {prec_bits}\n")
        f.write(f"TAU {tau}\n")
        f.write(f"E_DEC {int(E)}\n")
        f.write(f"NZ {len(items)}\n")
        f.write("FORMAT DEC\n")
        for (i, j, k), v in items:
            if isinstance(v, Fraction):
                vs = f"{v.numerator}/{v.denominator}" if v.denominator != 1 else str(v.numerator)
            else:
                vs = str(v)
            f.write(f"{i} {j} {k} {vs}\n")


def load_tri_state_mpmath(path: str, prec_bits: int | None = None) -> dict:
    """
    Load a .tri file into {'N', 'prec_bits', 'tau', 'E', 'entries': {(i,j,k): mpf}}.
    """
    header = {}
    entries = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            key = parts[0]
            if key in ("N", "PREC_BITS", "TAU", "NZ"):
                header[key] = int(parts[1])
            elif key == "E_DEC":
                header["E"] = int(parts[1])
            elif key == "FORMAT":
                header["FORMAT"] = parts[1]
                break

        use_prec = prec_bits if prec_bits is not None else max(header.get("PREC_BITS", 256), 256)
        fmt = header.get("FORMAT", "HEX")
        with mpmath.workprec(use_prec):
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                i_s, j_s, k_s, val_s = line.split()
                idx = (int(i_s), int(j_s), int(k_s))
                if fmt == "HEX":
                    entries[idx] = hex_token_to_mpf(val_s)
                else:
                    if "/" in val_s:
                        num_s, den_s = val_s.split("/")
                        entries[idx] = mpmath.mpf(num_s) / mpmath.mpf(den_s)
                    else:
                        entries[idx] = mpmath.mpf(val_s)

    return {
        "N": header["N"],
        "prec_bits": header.get("PREC_BITS", 256),
        "tau": header.get("TAU", 0),
        "E": header.get("E", 0),
        "entries": entries,
    }


def load_trajectory(traj_path: str) -> list[dict]:
    rows = []
    with open(traj_path, "r", encoding="utf-8") as f:
        header = f.readline().strip().split("\t")
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) != len(header):
                continue
            rows.append({
                "tau": int(parts[0]),
                "k_tri": int(parts[1]),
                "k_mix": int(parts[2]),
                "E_bitlen": int(parts[3]),
                "nz": int(parts[4]),
                "max_abs_log2": float(parts[5]),
                "min_nz_abs_log2": float(parts[6]),
                "norm_log2": float(parts[7]),
            })
    return rows


def reconstruct_exact_E(rows: list[dict], is_pure_tri: bool = True, E0: int = 0) -> list[int]:
    """Reconstruct exact Python int E(tau) from trajectory rows."""
    E_list = [E0]
    E = E0
    for row in rows[1:]:
        if is_pure_tri:
            E = 3 * E + row["k_tri"]
        else:
            E = E + row["k_mix"]
        E_list.append(E)
    return E_list


def compare_runs(dir_a: str, dir_b: str, eval_prec_bits: int = 512) -> dict:
    """Compare two engine runs (e.g. prec=256 vs prec=512) for two-precision verification."""
    with open(os.path.join(dir_a, "run_meta.json"), "r", encoding="utf-8") as f:
        meta_a = json.load(f)
    with open(os.path.join(dir_b, "run_meta.json"), "r", encoding="utf-8") as f:
        meta_b = json.load(f)

    traj_a = load_trajectory(os.path.join(dir_a, "trajectory.tsv"))
    traj_b = load_trajectory(os.path.join(dir_b, "trajectory.tsv"))
    n_common = min(len(traj_a), len(traj_b))

    first_k_diff = None
    first_nz_diff = None
    for idx in range(n_common):
        ra, rb = traj_a[idx], traj_b[idx]
        if first_k_diff is None and (ra["k_tri"] != rb["k_tri"] or ra["k_mix"] != rb["k_mix"]):
            first_k_diff = ra["tau"]
        if first_nz_diff is None and ra["nz"] != rb["nz"]:
            first_nz_diff = ra["tau"]

    # Compare common snapshots
    st_dir_a = os.path.join(dir_a, "states")
    st_dir_b = os.path.join(dir_b, "states")
    files_a = set(os.listdir(st_dir_a)) if os.path.isdir(st_dir_a) else set()
    files_b = set(os.listdir(st_dir_b)) if os.path.isdir(st_dir_b) else set()
    common_snaps = sorted(f for f in (files_a & files_b) if f.endswith(".tri"))

    snap_reports = []
    with mpmath.workprec(eval_prec_bits):
        for fn in common_snaps:
            sa = load_tri_state_mpmath(os.path.join(st_dir_a, fn), eval_prec_bits)
            sb = load_tri_state_mpmath(os.path.join(st_dir_b, fn), eval_prec_bits)
            all_keys = set(sa["entries"].keys()) | set(sb["entries"].keys())
            dE = sa["E"] - sb["E"]
            max_rel = mpmath.mpf(0)
            for key in all_keys:
                va = sa["entries"].get(key, mpmath.mpf(0))
                vb = sb["entries"].get(key, mpmath.mpf(0))
                if dE != 0:
                    va = mpmath.ldexp(va, dE)
                denom = max(abs(va), abs(vb))
                if denom > 0:
                    rel = abs(va - vb) / denom
                    if rel > max_rel:
                        max_rel = rel
            snap_reports.append({
                "file": fn,
                "tau": sa["tau"],
                "E_equal": (sa["E"] == sb["E"]),
                "nz_a": len(sa["entries"]),
                "nz_b": len(sb["entries"]),
                "max_rel_diff": mpmath.nstr(max_rel, 12),
            })

    return {
        "prec_a": meta_a["prec_bits_actual"],
        "prec_b": meta_b["prec_bits_actual"],
        "common_steps": n_common,
        "first_k_diff_tau": first_k_diff,
        "first_nz_diff_tau": first_nz_diff,
        "snapshots": snap_reports,
    }


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "compare":
        rep = compare_runs(sys.argv[2], sys.argv[3])
        print(json.dumps(rep, indent=2, ensure_ascii=False))
    else:
        print("Usage: python3 tri_engine_io.py compare <dir_a> <dir_b>")
