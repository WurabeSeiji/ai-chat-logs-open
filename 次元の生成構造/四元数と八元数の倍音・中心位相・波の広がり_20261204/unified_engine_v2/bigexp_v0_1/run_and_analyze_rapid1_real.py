#!/usr/bin/env python3
"""
Stage 1: Rapid 1 (Real / Small-N / O8 Real 512 Defects / Two-Block N=16)
on Unlimited-Exponent Multiprecision Engine (bigexp_v0_1).

Experiments:
  (1-A) Crystal selection: C2 (N=2), H4 (N=4), O8 (N=8), S16 (N=16, 100 steps, 256 & 512 bit)
  (1-B) O8 real 1-cell defects (all 512 cells, +1/10000, 150 steps, 256 & 512 bit)
        + representative non-zero cell 2000-step check
  (1-C) Independent 2-block O8 (N=16, equal defect vs 1% diff defect, 150 steps, 256 & 512 bit)

Saves all raw runs under runs/stage1_rapid1_real/ and summary JSON/TXT.
"""

from __future__ import annotations
import concurrent.futures
import json
import os
import subprocess
import sys
import time
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PARENT_DIR = os.path.dirname(SCRIPT_DIR)
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, PARENT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "stage1_rapid1_real")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def run_1a_crystals() -> dict:
    """(1-A) C2, H4, O8 (10 steps) and S16 (100 steps) at 256 and 512 bit."""
    base = os.path.join(OUT_BASE, "1A_crystals")
    os.makedirs(base, exist_ok=True)
    results = {}

    for name, steps, snaps in [
        ("C2", 10, "0,1,2,10"),
        ("H4", 10, "0,1,2,10"),
        ("O8", 10, "0,1,2,10"),
        ("S16", 100, "0,1,2,10,36,50,100"),
    ]:
        results[name] = {}
        for prec in (256, 512):
            odir = os.path.join(base, f"{name}_prec{prec}")
            rc, out, err = run_engine([
                "--init", name, "--prec", str(prec), "--steps", str(steps),
                "--threads", "8", "--save-steps", snaps, "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(f"Failed {name} prec={prec}: {err}")
            with open(os.path.join(odir, "run_meta.json")) as f:
                meta = json.load(f)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            last_row = traj[-1]

            # Check dominant support at final saved step
            st_dir = os.path.join(odir, "states")
            snaps_saved = sorted(fn for fn in os.listdir(st_dir) if fn.endswith(".tri2"))
            final_snap = tbio.load_bigexp_state_mpmath(os.path.join(st_dir, snaps_saved[-1]), prec + 64)
            entries = final_snap["entries"]
            dom_nz = 0
            dom_keys = []
            if entries:
                e_max = max(e for (_, e) in entries.values())
                dom_keys = sorted(k for k, (_, e) in entries.items() if e >= e_max - 20)
                dom_nz = len(dom_keys)

            results[name][f"prec{prec}"] = {
                "stopped_reason": meta["stopped_reason"],
                "final_tau": meta["final_tau"],
                "elapsed_sec": meta["elapsed_sec"],
                "nz_tau0": traj[0]["nz"],
                "nz_tau1": traj[1]["nz"] if len(traj) > 1 else 0,
                "nz_tau2": traj[2]["nz"] if len(traj) > 2 else 0,
                "nz_final": last_row["nz"],
                "dom_nz_final": dom_nz,
                "dom_keys_sample": dom_keys[:8],
                "min_e_bitlen_final": last_row["min_e_bitlen"],
                "k_tri_first5": [r["k_tri"] for r in traj[1:6]],
            }
        # Compare 256 vs 512 for S16
        if name == "S16":
            cmp = tbio.compare_runs(
                os.path.join(base, "S16_prec256"),
                os.path.join(base, "S16_prec512"),
                600,
            )
            results["S16_two_prec"] = cmp
    return results


def _run_one_o8_defect(task: tuple[int, int, int, int, str]) -> dict:
    i, j, k, prec, base = task
    odir = os.path.join(base, f"p{prec}", f"c_{i}_{j}_{k}")
    rc, _, err = run_engine([
        "--init", "O8",
        "--seed", f"{i},{j},{k},1/10000",
        "--prec", str(prec),
        "--steps", "150",
        "--threads", "1",
        "--save-steps", "150",
        "--out-dir", odir,
    ])
    if rc != 0:
        raise RuntimeError(f"Defect ({i},{j},{k}) prec={prec} failed: {err}")
    with open(os.path.join(odir, "run_meta.json")) as f:
        meta = json.load(f)
    traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
    last = traj[-1]

    st = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000150.tri2"), prec + 64)
    entries = st["entries"]
    e_max = max(e for (_, e) in entries.values()) if entries else 0
    dom_keys = sorted(key for key, (_, e) in entries.items() if e >= e_max - 20)
    dom_nz = len(dom_keys)

    # Measure j-slice ratio if dom_nz == 8
    ratio_str = None
    if dom_nz == 8:
        with mpmath.workprec(prec + 64):
            j_sq = {}
            for key in dom_keys:
                m, e = entries[key]
                v = mpmath.ldexp(m, e - e_max)
                j_sq[key[1]] = j_sq.get(key[1], mpmath.mpf(0)) + v * v
            js = sorted(j_sq.keys())
            if len(js) == 2 and j_sq[js[0]] > 0:
                ratio_str = mpmath.nstr(mpmath.sqrt(j_sq[js[1]] / j_sq[js[0]]), 12)

    return {
        "cell": [i, j, k],
        "prec": prec,
        "stopped_reason": meta["stopped_reason"],
        "nz_150": last["nz"],
        "dom_nz_150": dom_nz,
        "dom_keys": dom_keys if dom_nz <= 64 else dom_keys[:16],
        "min_e_bitlen_150": last["min_e_bitlen"],
        "k_tri_tail5": [r["k_tri"] for r in traj[-5:]],
        "ratio_8cell": ratio_str,
    }


def run_1b_o8_512_defects() -> dict:
    """(1-B) All 512 real 1-cell defects of O8 at 256 and 512 bit (150 steps)."""
    base = os.path.join(OUT_BASE, "1B_o8_real_512")
    os.makedirs(base, exist_ok=True)
    O8 = make_mult_table(8)

    tasks = []
    for prec in (256, 512):
        for i in range(8):
            for j in range(8):
                for k in range(8):
                    tasks.append((i, j, k, prec, base))

    t0 = time.time()
    by_prec = {256: {}, 512: {}}
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for res in ex.map(_run_one_o8_defect, tasks):
            key = tuple(res["cell"])
            by_prec[res["prec"]][key] = res
    elapsed = time.time() - t0

    # Aggregate statistics
    nz_orig_cells = [(i, j, k) for i in range(8) for j in range(8) for k in range(8) if O8[i][j][k] != 0]
    zero_orig_cells = [(i, j, k) for i in range(8) for j in range(8) for k in range(8) if O8[i][j][k] == 0]

    summary = {
        "total_runs": len(tasks),
        "elapsed_sec": round(elapsed, 3),
        "zero_annihilation_count": {
            "prec256": sum(1 for r in by_prec[256].values() if r["stopped_reason"] != "completed"),
            "prec512": sum(1 for r in by_prec[512].values() if r["stopped_reason"] != "completed"),
        },
        "orig_nonzero_64": {},
        "orig_zero_448": {},
    }

    for group_name, cells in [("orig_nonzero_64", nz_orig_cells), ("orig_zero_448", zero_orig_cells)]:
        dom_hist_256 = {}
        dom_hist_512 = {}
        nz_hist_256 = {}
        nz_hist_512 = {}
        same_dom_support = 0
        same_dom_count = 0
        diff_examples = []

        for c in cells:
            r256 = by_prec[256][c]
            r512 = by_prec[512][c]
            d256, d512 = r256["dom_nz_150"], r512["dom_nz_150"]
            dom_hist_256[str(d256)] = dom_hist_256.get(str(d256), 0) + 1
            dom_hist_512[str(d512)] = dom_hist_512.get(str(d512), 0) + 1
            nz_hist_256[str(r256["nz_150"])] = nz_hist_256.get(str(r256["nz_150"]), 0) + 1
            nz_hist_512[str(r512["nz_150"])] = nz_hist_512.get(str(r512["nz_150"]), 0) + 1
            if d256 == d512:
                same_dom_count += 1
            if d256 == d512 and r256["dom_keys"] == r512["dom_keys"]:
                same_dom_support += 1
            elif len(diff_examples) < 10:
                diff_examples.append({
                    "cell": list(c),
                    "dom_nz_256": d256,
                    "dom_nz_512": d512,
                    "nz_256": r256["nz_150"],
                    "nz_512": r512["nz_150"],
                    "ratio_256": r256["ratio_8cell"],
                    "ratio_512": r512["ratio_8cell"],
                })

        # Also check ratio agreement among cells where both 256 and 512 have dom_nz == 8 and same support
        ratio_match_6dig = 0
        both_8_same_sup = 0
        for c in cells:
            r256, r512 = by_prec[256][c], by_prec[512][c]
            if r256["dom_nz_150"] == 8 and r512["dom_nz_150"] == 8 and r256["dom_keys"] == r512["dom_keys"]:
                both_8_same_sup += 1
                if r256["ratio_8cell"] and r512["ratio_8cell"] and r256["ratio_8cell"][:8] == r512["ratio_8cell"][:8]:
                    ratio_match_6dig += 1

        summary[group_name] = {
            "count": len(cells),
            "dom_nz_hist_256": dom_hist_256,
            "dom_nz_hist_512": dom_hist_512,
            "exact_nz_hist_256": nz_hist_256,
            "exact_nz_hist_512": nz_hist_512,
            "same_dom_count_256_vs_512": same_dom_count,
            "same_dom_support_256_vs_512": same_dom_support,
            "both_8_same_support": both_8_same_sup,
            "ratio_match_6dig_among_both_8_same_sup": ratio_match_6dig,
            "diff_examples": diff_examples,
        }

    # Long run (2000 steps) on representative orig-nonzero cell (0,0,0)
    nz_long = {}
    for prec in (256, 512):
        odir = os.path.join(base, f"orig_nz_000_2000_prec{prec}")
        rc, _, err = run_engine([
            "--init", "O8", "--seed", "0,0,0,1/10000",
            "--prec", str(prec), "--steps", "2000", "--threads", "4",
            "--save-steps", "0,10,150,2000", "--out-dir", odir
        ])
        if rc != 0:
            raise RuntimeError(err)
        traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
        nz_long[f"prec{prec}"] = {
            "nz_final": traj[-1]["nz"],
            "min_e_bitlen_final": traj[-1]["min_e_bitlen"],
        }
    nz_long["two_prec"] = tbio.compare_runs(
        os.path.join(base, "orig_nz_000_2000_prec256"),
        os.path.join(base, "orig_nz_000_2000_prec512"),
        600,
    )
    summary["orig_nonzero_000_2000steps"] = nz_long
    return summary


def run_1c_two_block_n16() -> dict:
    """(1-C) Independent 2-block O8 (N=16): equal defect vs 1% diff defect (150 steps)."""
    base = os.path.join(OUT_BASE, "1C_two_block_n16")
    os.makedirs(base, exist_ok=True)
    O8 = make_mult_table(8)

    # Build direct sum O8 (+) O8 in N=16
    base_entries = {}
    for i in range(8):
        for j in range(8):
            for k in range(8):
                if O8[i][j][k] != 0:
                    base_entries[(i, j, k)] = O8[i][j][k]
                    base_entries[(i + 8, j + 8, k + 8)] = O8[i][j][k]

    init_path = os.path.join(base, "init_two_block_o8.tri2")
    tbio.write_bigexp_state_dec(init_path, 16, base_entries, E=0, tau=0, prec_bits=256)

    cases = {
        "equal_defects": ["--seed", "0,1,0,1/10000", "--seed", "8,9,8,1/10000"],
        "diff_1pct_defects": ["--seed", "0,1,0,100/1000000", "--seed", "8,9,8,101/1000000"],
    }
    res = {}
    for cname, seed_args in cases.items():
        res[cname] = {}
        for prec in (256, 512):
            odir = os.path.join(base, f"{cname}_prec{prec}")
            rc, _, err = run_engine([
                "--init-file", init_path, *seed_args,
                "--prec", str(prec), "--steps", "150", "--threads", "8",
                "--save-steps", "0,50,100,150", "--out-dir", odir
            ])
            if rc != 0:
                raise RuntimeError(err)
            st = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", "state_tau_000150.tri2"), prec + 64)
            entries = st["entries"]
            e_max = max(e for (_, e) in entries.values())
            b0_e_max = max((e for (i, j, k), (_, e) in entries.items() if i < 8), default=-999999)
            b1_e_max = max((e for (i, j, k), (_, e) in entries.items() if i >= 8), default=-999999)
            b0_dom = sum(1 for (i, j, k), (_, e) in entries.items() if i < 8 and e >= e_max - 20)
            b1_dom = sum(1 for (i, j, k), (_, e) in entries.items() if i >= 8 and e >= e_max - 20)
            b0_nz = sum(1 for (i, j, k) in entries if i < 8)
            b1_nz = sum(1 for (i, j, k) in entries if i >= 8)
            res[cname][f"prec{prec}"] = {
                "nz_total": len(entries),
                "b0_nz": b0_nz,
                "b1_nz": b1_nz,
                "b0_dom": b0_dom,
                "b1_dom": b1_dom,
                "b0_max_e_minus_emax": b0_e_max - e_max,
                "b1_max_e_minus_emax": b1_e_max - e_max,
            }
    return res


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t_all = time.time()
    print("=== Running (1-A) Crystals: C2, H4, O8, S16 ===")
    r1a = run_1a_crystals()
    print("=== Running (1-B) O8 Real 1-Cell Defects (All 512 x 2 prec = 1024 runs) ===")
    r1b = run_1b_o8_512_defects()
    print("=== Running (1-C) Independent 2-Block O8 (N=16) ===")
    r1c = run_1c_two_block_n16()

    full = {
        "total_elapsed_sec": round(time.time() - t_all, 3),
        "1A_crystals": r1a,
        "1B_o8_real_512": r1b,
        "1C_two_block_n16": r1c,
    }
    out_json = os.path.join(OUT_BASE, "stage1_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(full, f, indent=2, ensure_ascii=False)
    print(f"=== Stage 1 Complete in {full['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(full, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
