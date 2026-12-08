#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 非直積パターンの τ = 100 連続走行・途中打ち切り監視スクリプト（2026-12-09）。

既存の疎表現エンジン（tri_bigexp_sparse_engine、無改変）を連続走行（--steps 100）させ、
τ = 0,10,20,30,40,50,60,70,80,90,100 のスナップショットを監視する。
シンプルな 2 指標（内側 C^3 の生存、外側・中間の 64 辺参加率）で途中打ち切りを判定する：
  - 打ち切り条件 1（τ = 40, 50）：dom_C3 == 0（C^3 成分が最大の 2^-20 以下へ脱落）
  - 打ち切り条件 2（τ = 60..90）：outer_dom_edges < 64 または mid_dom_edges < 64
                                  または outer_pr < 60.0 または mid_pr < 60.0

対象パターン（すべて解析的・乱数なし）:
  N1: P6 型（外側一様 1/1000 ＋ 1マス欠陥 1/10000、比 1 : 0.1）
  N2: 外側一様 1/1000 ＋ 1マス欠陥 1/1000（比 1 : 1）
  N3: 外側一様 1/1000 ＋ 1マス欠陥 1/100（比 1 : 10）
  N4: P7 型（O8 ⊗ (O8⊗O8 + 1/100·E_{(0,0,0),(0,1,0)})）＋ 1マス欠陥 1/1000

出力: runs/n512_nonproduct_tau100_20261209/
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import platform
import subprocess
import sys
import time
from fractions import Fraction

import mpmath

sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
OLD_DIR = HERE.parent / "bigexp_v0_1"
REF_DIR = HERE.parents[2] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(REF_DIR))
sys.path.insert(0, str(OLD_DIR))

from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
import tri_bigexp_io as tbio  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n512_nonproduct_tau100_20261209"

STEPS = 100
THREADS = 10
SAVE_STEPS = "0,10,20,30,40,50,60,70,80,90,100"
SNAP_LIST = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]

O8_TABLE = make_mult_table(8)
O8_DICT = {
    (a, b, c): int(O8_TABLE[a][b][c])
    for a in range(8)
    for b in range(8)
    for c in range(8)
    if O8_TABLE[a][b][c] != 0
}


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def idx512(A: int, P: int, a: int) -> int:
    return 64 * A + 8 * P + a


def format_exact_decimal(v: Fraction) -> str:
    sign = "-" if v < 0 else ""
    av = abs(v)
    num, den = av.numerator, av.denominator
    c2 = c5 = 0
    d = den
    while d % 2 == 0:
        d //= 2
        c2 += 1
    while d % 5 == 0:
        d //= 5
        c5 += 1
    if d != 1:
        raise ValueError(f"Non-terminating decimal: {v}")
    p10 = max(c2, c5)
    scaled = num * (5 ** (p10 - c5)) * (2 ** (p10 - c2))
    s = str(scaled).rjust(p10 + 1, "0")
    int_part = s[:-p10] if p10 > 0 else s
    frac_part = s[-p10:].rstrip("0") if p10 > 0 else ""
    return f"{sign}{int_part}.{frac_part}" if frac_part else f"{sign}{int_part}"


def build_base_o512() -> dict[tuple[int, int, int], Fraction]:
    d: dict[tuple[int, int, int], Fraction] = {}
    for (A1, A2, A3), vA in O8_DICT.items():
        for (P1, P2, P3), vP in O8_DICT.items():
            vAP = vA * vP
            for (a1, a2, a3), va in O8_DICT.items():
                d[(idx512(A1, P1, a1), idx512(A2, P2, a2), idx512(A3, P3, a3))] = Fraction(vAP * va, 1)
    return d


def write_tri2_dec(path: pathlib.Path, entries: dict[tuple[int, int, int], Fraction], prec_bits: int) -> None:
    items = sorted((k, v) for k, v in entries.items() if v != 0)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("# TRI_BIGEXP_STATE_V1\n")
        f.write("N 512\n")
        f.write(f"PREC_BITS {prec_bits}\n")
        f.write("TAU 0\n")
        f.write("E_DEC 0\n")
        f.write(f"NZ {len(items)}\n")
        f.write("FORMAT DEC\n")
        for (i, j, k), v in items:
            if v.denominator == 1:
                f.write(f"{i} {j} {k} {v.numerator}\n")
            else:
                f.write(f"{i} {j} {k} {format_exact_decimal(v)}\n")


def make_init(pattern_id: str, init_dir: pathlib.Path, prec_bits: int) -> tuple[pathlib.Path, dict]:
    init_dir.mkdir(parents=True, exist_ok=True)
    p = init_dir / f"init_{pattern_id}.tri2"

    specs = {
        "N1": ("P6型: 外側一様 1/1000 + 1マス局所欠陥 1/10000 (比 1:0.1)", "uniform", Fraction(1, 1000), Fraction(1, 10000)),
        "N2": ("外側一様 1/1000 + 1マス局所欠陥 1/1000 (比 1:1)", "uniform", Fraction(1, 1000), Fraction(1, 1000)),
        "N3": ("外側一様 1/1000 + 1マス局所欠陥 1/100 (比 1:10)", "uniform", Fraction(1, 1000), Fraction(1, 100)),
        "N4": ("P7型 + 1マス局所欠陥: O8⊗(O8⊗O8 + 1/100·E_{(0,0,0),(0,1,0)}) + 1/1000·E_{(0,1,0)}", "n64lift", Fraction(1, 100), Fraction(1, 1000)),
    }
    if pattern_id not in specs:
        raise ValueError(f"Unknown pattern_id: {pattern_id}")
    desc, kind, eps_bg, eps_def = specs[pattern_id]

    if not p.exists():
        entries = build_base_o512()
        if kind == "uniform":
            for (A1, A2, A3), vA in O8_DICT.items():
                for (P1, P2, P3), vP in O8_DICT.items():
                    key = (idx512(A1, P1, 0), idx512(A2, P2, 1), idx512(A3, P3, 0))
                    entries[key] = entries.get(key, Fraction(0)) + eps_bg * (vA * vP)
        else:
            for (A1, A2, A3), vA in O8_DICT.items():
                key = (idx512(A1, 0, 0), idx512(A2, 0, 1), idx512(A3, 0, 0))
                entries[key] = entries.get(key, Fraction(0)) + eps_bg * vA
        entries[(0, 1, 0)] = entries.get((0, 1, 0), Fraction(0)) + eps_def
        write_tri2_dec(p, entries, prec_bits)

    return p, {
        "id": pattern_id,
        "desc": desc,
        "kind": kind,
        "eps_bg": str(eps_bg),
        "eps_defect": str(eps_def),
    }


def analyze_snapshot_simple(path: pathlib.Path) -> dict:
    """Simple 2-metric audit: inner C vs C^3 survival + outer/middle 64-edge participation ratio."""
    emax = -10**30
    nz = 0
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        in_body = False
        for line in f:
            if not in_body:
                if line.startswith("FORMAT"):
                    in_body = True
                continue
            parts = line.split()
            if len(parts) < 5:
                continue
            i, j, k = int(parts[0]), int(parts[1]), int(parts[2])
            e = int(parts[4])
            nz += 1
            if e > emax:
                emax = e
            rows.append((i, j, k, parts[3], e))

    dom_nz = 0
    dom_C = 0
    dom_C3 = 0
    max_de_C = -10**30
    max_de_C3 = -10**30
    outer_e: dict[tuple[int, int, int], float] = {}
    mid_e: dict[tuple[int, int, int], float] = {}
    inner_pair_e = {"(0,1)": 0.0, "(2,3)": 0.0, "(4,5)": 0.0, "(6,7)": 0.0}
    outer_dom_edges = set()
    mid_dom_edges = set()

    with mpmath.workprec(64):
        for i, j, k, ms, e in rows:
            de = e - emax
            ai, aj, ak = i % 8, j % 8, k % 8
            pureC = (ai < 2 and aj < 2 and ak < 2)
            if pureC:
                if de > max_de_C:
                    max_de_C = de
            else:
                if de > max_de_C3:
                    max_de_C3 = de

            if de >= -20:
                dom_nz += 1
                if pureC:
                    dom_C += 1
                else:
                    dom_C3 += 1
                oe = (i // 64, j // 64, k // 64)
                me = ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8)
                outer_dom_edges.add(oe)
                mid_dom_edges.add(me)

            if de >= -100:
                val = float(mpmath.ldexp(tbio.hex_mant_to_mpf(ms), de))
                v2 = val * val
                oe = (i // 64, j // 64, k // 64)
                me = ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8)
                outer_e[oe] = outer_e.get(oe, 0.0) + v2
                mid_e[me] = mid_e.get(me, 0.0) + v2
                pidx = ai // 2
                pkey = ["(0,1)", "(2,3)", "(4,5)", "(6,7)"][pidx]
                inner_pair_e[pkey] += v2

    def pr(d: dict) -> float:
        s1 = sum(d.values())
        s2 = sum(v * v for v in d.values())
        return (s1 * s1 / s2) if s2 > 0 else 0.0

    tot_in = sum(inner_pair_e.values())
    pair_fracs = {k: (v / tot_in if tot_in > 0 else 0.0) for k, v in inner_pair_e.items()}

    return {
        "nz": nz,
        "dom_nz": dom_nz,
        "dom_C": dom_C,
        "dom_C3": dom_C3,
        "max_de_C": max_de_C if max_de_C > -10**29 else None,
        "max_de_C3": max_de_C3 if max_de_C3 > -10**29 else None,
        "outer_dom_edges": len(outer_dom_edges),
        "mid_dom_edges": len(mid_dom_edges),
        "outer_pr": round(pr(outer_e), 6),
        "mid_pr": round(pr(mid_e), 6),
        "inner_pair_fracs": {k: round(v, 6) for k, v in pair_fracs.items()},
    }


def latest_logged_tau(traj_path: pathlib.Path) -> int:
    if not traj_path.exists():
        return -1
    lines = traj_path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        return -1
    try:
        return int(lines[-1].split("\t")[0])
    except Exception:
        return -1


def check_early_stop(tau: int, metrics: dict) -> str | None:
    if tau in (40, 50):
        if metrics["dom_C3"] == 0:
            return f"stopped_early_C_won_at_tau{tau}"
    if tau >= 60:
        if (
            metrics["outer_dom_edges"] < 64
            or metrics["mid_dom_edges"] < 64
            or metrics["outer_pr"] < 60.0
            or metrics["mid_pr"] < 60.0
        ):
            return f"stopped_early_outer_collapsed_at_tau{tau}"
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--patterns", nargs="+", default=["N1"])
    ap.add_argument("--prec", type=int, default=256)
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    init_dir = OUT / "inits"
    sum_path = OUT / "summary.json"
    if sum_path.exists():
        summary = json.loads(sum_path.read_text(encoding="utf-8"))
    else:
        summary = {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "engine": str(ENGINE.relative_to(HERE)),
            "engine_sha256": sha256(ENGINE),
            "script": pathlib.Path(__file__).name,
            "steps_target": STEPS,
            "threads": THREADS,
            "save_steps": SAVE_STEPS,
            "runs": {},
        }
    summary["script_sha256"] = sha256(pathlib.Path(__file__))

    for pid in args.patterns:
        run_key = f"{pid}_p{args.prec}"
        print(f"\n=== Running {run_key} (target tau={STEPS}, prec={args.prec}) ===", flush=True)
        init_path, meta = make_init(pid, init_dir, args.prec)
        od = OUT / run_key
        od.mkdir(parents=True, exist_ok=True)
        cmd = [
            str(ENGINE),
            "--init-file", str(init_path),
            "--prec", str(args.prec),
            "--steps", str(STEPS),
            "--threads", str(THREADS),
            "--save-steps", SAVE_STEPS,
            "--out-dir", str(od),
        ]
        (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")

        t0 = time.time()
        stdout_f = open(od / "stdout.txt", "w", encoding="utf-8")
        stderr_f = open(od / "stderr.txt", "w", encoding="utf-8")
        proc = subprocess.Popen(cmd, stdout=stdout_f, stderr=stderr_f)

        snaps: dict[str, dict] = {}
        checked_taus: set[int] = set()
        stop_reason: str | None = None
        traj_path = od / "trajectory.tsv"

        while proc.poll() is None:
            cur_tau = latest_logged_tau(traj_path)
            for tau in SNAP_LIST:
                if tau in checked_taus or tau == 100:
                    continue
                if cur_tau >= tau + 1:
                    sp = od / "states" / f"state_tau_{tau:06d}.tri2"
                    if sp.exists():
                        m = analyze_snapshot_simple(sp)
                        snaps[str(tau)] = m
                        checked_taus.add(tau)
                        print(
                            f"  [tau={tau:3d}] dom={m['dom_nz']:6d} (C={m['dom_C']:5d}, C3={m['dom_C3']:6d}) "
                            f"out={m['outer_dom_edges']:2d}(pr={m['outer_pr']:.2f}) "
                            f"mid={m['mid_dom_edges']:2d}(pr={m['mid_pr']:.2f}) "
                            f"pairs={m['inner_pair_fracs']}",
                            flush=True,
                        )
                        reason = check_early_stop(tau, m)
                        if reason is not None:
                            print(f"  [EARLY STOP] {reason} -> terminating engine", flush=True)
                            stop_reason = reason
                            proc.terminate()
                            try:
                                proc.wait(timeout=15)
                            except subprocess.TimeoutExpired:
                                proc.kill()
                            break
            if stop_reason is not None:
                break
            time.sleep(5)

        stdout_f.close()
        stderr_f.close()
        wall = time.time() - t0

        # Analyze any remaining snapshots written before exit
        for tau in SNAP_LIST:
            if tau in checked_taus:
                continue
            sp = od / "states" / f"state_tau_{tau:06d}.tri2"
            if sp.exists():
                m = analyze_snapshot_simple(sp)
                snaps[str(tau)] = m
                checked_taus.add(tau)
                print(
                    f"  [tau={tau:3d}] dom={m['dom_nz']:6d} (C={m['dom_C']:5d}, C3={m['dom_C3']:6d}) "
                    f"out={m['outer_dom_edges']:2d}(pr={m['outer_pr']:.2f}) "
                    f"mid={m['mid_dom_edges']:2d}(pr={m['mid_pr']:.2f}) "
                    f"pairs={m['inner_pair_fracs']}",
                    flush=True,
                )

        if stop_reason is None:
            if proc.returncode != 0:
                stop_reason = f"error_rc_{proc.returncode}"
            else:
                m100 = snaps.get("100", {})
                if (
                    m100.get("dom_C3", 0) > 0
                    and m100.get("outer_dom_edges") == 64
                    and m100.get("mid_dom_edges") == 64
                ):
                    stop_reason = "completed_survived_tau100"
                else:
                    stop_reason = "completed_degraded_at_tau100"

        summary["runs"][run_key] = {
            "meta": meta,
            "prec_bits": args.prec,
            "init_file": str(init_path.relative_to(HERE)),
            "init_sha256": sha256(init_path),
            "wall_sec": round(wall, 2),
            "status": stop_reason,
            "snapshots": snaps,
        }
        sum_path.write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"=== {run_key} DONE: status={stop_reason}, wall={wall:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
