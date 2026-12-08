#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 初期値パターンの τ = 20 比較検証（256 ビット、疎表現エンジン v0_2、2026-12-09）。

既存の走行系（tri_bigexp_sparse_engine、変更なし）を使い、N = 512（O8⊗O8⊗O8 ベース）の
複数初期値パターンを τ = 20（256 ビット、10 スレッド）まで走らせ、τ = 0,1,2,3,5,10,15,20 の
挙動（種由来成分の成長率、背景ズレ (|000|-|022|)/|022| と (|011|-|022|)/|022| の符号、
on/off 別の C vs C^3 最大指数、外側・中間の一様性）を厳密に記録・比較する。

初期値はすべて解析的（乱数なし・隠れた正規化なし）に FORMAT DEC の .tri2 として保存し、
全走行の引数・sha256・軌跡・解析結果を runs/n512_init_patterns_tau20_20261209/ に保存する。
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
BASE_INIT = HERE / "runs" / "init_O8xO8xO8_N512_20261208" / "init_O8xO8xO8_N512.tri2"
BASE_INIT_SHA256 = "00d8ea15a88b6403147c3ff483b576e08581ae4a55d380cfc7b07083a922928c"
OUT = HERE / "runs" / "n512_init_patterns_tau20_20261209"

STEPS = 20
PREC = 256
THREADS = 10
SAVE_STEPS = "0,1,2,3,5,10,15,20"
SNAP_LIST = [0, 1, 2, 3, 5, 10, 15, 20]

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


def is_on_o512(i: int, j: int, k: int) -> bool:
    return (
        O8_TABLE[i // 64][j // 64][k // 64] != 0
        and O8_TABLE[(i // 8) % 8][(j // 8) % 8][(k // 8) % 8] != 0
        and O8_TABLE[i % 8][j % 8][k % 8] != 0
    )


def idx512(A: int, P: int, a: int) -> int:
    return 64 * A + 8 * P + a


def build_base_o512() -> dict[tuple[int, int, int], Fraction]:
    d: dict[tuple[int, int, int], Fraction] = {}
    for (A1, A2, A3), vA in O8_DICT.items():
        for (P1, P2, P3), vP in O8_DICT.items():
            vAP = vA * vP
            for (a1, a2, a3), va in O8_DICT.items():
                d[(idx512(A1, P1, a1), idx512(A2, P2, a2), idx512(A3, P3, a3))] = Fraction(vAP * va, 1)
    return d


def write_tri2_dec(path: pathlib.Path, entries: dict[tuple[int, int, int], Fraction], prec_bits: int = 256) -> None:
    """Write exact rational/decimal entries in FORMAT DEC (engine parses exact rationals or decimals)."""
    # Engine FORMAT DEC parses mpf_set_str (decimal), so write exact decimal strings (terminating for /10000).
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
                # Exact terminating decimal for powers of 10 denominators
                dec_s = format_exact_decimal(v)
                f.write(f"{i} {j} {k} {dec_s}\n")


def format_exact_decimal(v: Fraction) -> str:
    sign = "-" if v < 0 else ""
    av = abs(v)
    num, den = av.numerator, av.denominator
    # Factor out 2 and 5
    c2 = c5 = 0
    d = den
    while d % 2 == 0:
        d //= 2
        c2 += 1
    while d % 5 == 0:
        d //= 5
        c5 += 1
    if d != 1:
        raise ValueError(f"Non-terminating decimal fraction not supported in FORMAT DEC: {v}")
    p10 = max(c2, c5)
    scaled = num * (5 ** (p10 - c5)) * (2 ** (p10 - c2))
    s = str(scaled).rjust(p10 + 1, "0")
    int_part = s[:-p10] if p10 > 0 else s
    frac_part = s[-p10:].rstrip("0") if p10 > 0 else ""
    return f"{sign}{int_part}.{frac_part}" if frac_part else f"{sign}{int_part}"


def make_pattern_init(pattern_id: str, init_dir: pathlib.Path) -> tuple[pathlib.Path, list[str], dict]:
    """Return (init_file_path, extra_engine_args, metadata_dict)."""
    init_dir.mkdir(parents=True, exist_ok=True)

    if pattern_id == "P0_baseline_1cell_1e-4":
        return (
            BASE_INIT,
            ["--seed", "0,1,0,1/10000"],
            {
                "id": pattern_id,
                "desc": "既存 N=512 基準（ダメだったパターン）: O8⊗O8⊗O8 + 1マス種 (0,1,0)=1/10000",
                "seed_cells": 1,
                "seed_amp": "1/10000",
                "seed_type": "single_cell_inner",
            },
        )

    if pattern_id == "P1_1cell_64e-4":
        return (
            BASE_INIT,
            ["--seed", "0,1,0,64/10000"],
            {
                "id": pattern_id,
                "desc": "1マス種の強度を64倍（N=64と1マス対背景比を揃える）: O8⊗O8⊗O8 + (0,1,0)=64/10000",
                "seed_cells": 1,
                "seed_amp": "64/10000",
                "seed_type": "single_cell_inner_64x",
            },
        )

    if pattern_id == "P2_outer64x64_uniform_seed":
        p = init_dir / f"init_{pattern_id}.tri2"
        if not p.exists():
            entries = build_base_o512()
            eps = Fraction(1, 10000)
            for (A1, A2, A3), vA in O8_DICT.items():
                for (P1, P2, P3), vP in O8_DICT.items():
                    key = (idx512(A1, P1, 0), idx512(A2, P2, 1), idx512(A3, P3, 0))
                    entries[key] = entries.get(key, Fraction(0)) + eps * (vA * vP)
            write_tri2_dec(p, entries, PREC)
        return (
            p,
            [],
            {
                "id": pattern_id,
                "desc": "外側2段一様直積: (O8⊗O8) ⊗ (O8 + 1/10000·E_{0,1,0})（4,096マス種）",
                "seed_cells": 4096,
                "seed_amp": "1/10000 per outer-mid edge",
                "seed_type": "product_O8xO8_x_seededO8",
            },
        )

    if pattern_id == "P3_kron_O8_x_N64seed":
        p = init_dir / f"init_{pattern_id}.tri2"
        if not p.exists():
            entries = build_base_o512()
            eps = Fraction(1, 10000)
            for (A1, A2, A3), vA in O8_DICT.items():
                key = (idx512(A1, 0, 0), idx512(A2, 0, 1), idx512(A3, 0, 0))
                entries[key] = entries.get(key, Fraction(0)) + eps * vA
            write_tri2_dec(p, entries, PREC)
        return (
            p,
            [],
            {
                "id": pattern_id,
                "desc": "N=64初期値の直積持ち上げ: O8 ⊗ (O8⊗O8 + 1/10000·E_{(0,0,0),(0,1,0)})（64マス種）",
                "seed_cells": 64,
                "seed_amp": "1/10000 per outer edge",
                "seed_type": "product_O8_x_N64_I1",
            },
        )

    if pattern_id == "P4_1cell_1e-1":
        return (
            BASE_INIT,
            ["--seed", "0,1,0,1/10"],
            {
                "id": pattern_id,
                "desc": "1マス種を非線形領域へ加速（1/10）: O8⊗O8⊗O8 + (0,1,0)=1/10",
                "seed_cells": 1,
                "seed_amp": "1/10",
                "seed_type": "single_cell_inner_nonlinear",
            },
        )

    if pattern_id == "P5_outer64x64_uniform_1e-3":
        p = init_dir / f"init_{pattern_id}.tri2"
        if not p.exists():
            entries = build_base_o512()
            eps = Fraction(1, 1000)
            for (A1, A2, A3), vA in O8_DICT.items():
                for (P1, P2, P3), vP in O8_DICT.items():
                    key = (idx512(A1, P1, 0), idx512(A2, P2, 1), idx512(A3, P3, 0))
                    entries[key] = entries.get(key, Fraction(0)) + eps * (vA * vP)
            write_tri2_dec(p, entries, PREC)
        return (
            p,
            [],
            {
                "id": pattern_id,
                "desc": "外側2段一様直積を非線形領域へ加速: (O8⊗O8) ⊗ (O8 + 1/1000·E_{0,1,0})（4,096マス種）",
                "seed_cells": 4096,
                "seed_amp": "1/1000 per outer-mid edge",
                "seed_type": "product_O8xO8_x_seededO8_nonlinear",
            },
        )

    if pattern_id == "P6_outer64x64_uniform_plus_1cell_defect":
        p = init_dir / f"init_{pattern_id}.tri2"
        if not p.exists():
            entries = build_base_o512()
            eps_u = Fraction(1, 1000)
            for (A1, A2, A3), vA in O8_DICT.items():
                for (P1, P2, P3), vP in O8_DICT.items():
                    key = (idx512(A1, P1, 0), idx512(A2, P2, 1), idx512(A3, P3, 0))
                    entries[key] = entries.get(key, Fraction(0)) + eps_u * (vA * vP)
            # Add non-product localized 1-cell defect (1/10000) at (0,0,0)x(0,0,0)x(0,1,0)
            entries[(0, 1, 0)] = entries.get((0, 1, 0), Fraction(0)) + Fraction(1, 10000)
            write_tri2_dec(p, entries, PREC)
        return (
            p,
            [],
            {
                "id": pattern_id,
                "desc": "非直積安定性試験: P5（外側2段一様1/1000）＋ 1マス局所欠陥 (0,1,0)=1/10000",
                "seed_cells": 4096,
                "seed_amp": "1/1000 uniform + 1/10000 at (0,1,0)",
                "seed_type": "nonproduct_uniform_plus_1cell_defect",
            },
        )

    if pattern_id == "P7_kron_O8_x_N64seed_1e-2":
        p = init_dir / f"init_{pattern_id}.tri2"
        if not p.exists():
            entries = build_base_o512()
            eps = Fraction(1, 100)
            for (A1, A2, A3), vA in O8_DICT.items():
                key = (idx512(A1, 0, 0), idx512(A2, 0, 1), idx512(A3, 0, 0))
                entries[key] = entries.get(key, Fraction(0)) + eps * vA
            write_tri2_dec(p, entries, PREC)
        return (
            p,
            [],
            {
                "id": pattern_id,
                "desc": "N=64初期値の直積持ち上げを非線形領域へ加速: O8 ⊗ (O8⊗O8 + 1/100·E_{(0,0,0),(0,1,0)})（64マス種）",
                "seed_cells": 64,
                "seed_amp": "1/100 per outer edge",
                "seed_type": "product_O8_x_N64_I1_nonlinear",
            },
        )

    if pattern_id == "P8_1cell_1e0":
        return (
            BASE_INIT,
            ["--seed", "0,1,0,1"],
            {
                "id": pattern_id,
                "desc": "1マス種を強非線形領域へ（振幅1）: O8⊗O8⊗O8 + (0,1,0)=1",
                "seed_cells": 1,
                "seed_amp": "1",
                "seed_type": "single_cell_inner_strong_nonlinear",
            },
        )

    if pattern_id == "P9_outer64x64_uniform_1e-2":
        p = init_dir / f"init_{pattern_id}.tri2"
        if not p.exists():
            entries = build_base_o512()
            eps = Fraction(1, 100)
            for (A1, A2, A3), vA in O8_DICT.items():
                for (P1, P2, P3), vP in O8_DICT.items():
                    key = (idx512(A1, P1, 0), idx512(A2, P2, 1), idx512(A3, P3, 0))
                    entries[key] = entries.get(key, Fraction(0)) + eps * (vA * vP)
            write_tri2_dec(p, entries, PREC)
        return (
            p,
            [],
            {
                "id": pattern_id,
                "desc": "外側2段一様直積を非線形選別完了領域へ（1/100）: (O8⊗O8) ⊗ (O8 + 1/100·E_{0,1,0})（4,096マス種）",
                "seed_cells": 4096,
                "seed_amp": "1/100 per outer-mid edge",
                "seed_type": "product_O8xO8_x_seededO8_post_transition",
            },
        )

    raise ValueError(f"Unknown pattern_id: {pattern_id}")


def analyze_snapshot(path: pathlib.Path) -> dict:
    """Analyze a single N=512 .tri2 snapshot (fast exponent scan + exact key cells)."""
    emax = -10**30
    nz = 0
    cats = {
        "on_C": [0, -10**30],
        "on_C3": [0, -10**30],
        "off_C_id": [0, -10**30],
        "off_C_nid": [0, -10**30],
        "off_C3_id": [0, -10**30],
        "off_C3_nid": [0, -10**30],
    }
    target_keys = {(0, 0, 0), (0, 1, 1), (0, 2, 2), (0, 1, 0), (0, 2, 3)}
    found_raw = {}
    rows_e = []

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
            rows_e.append((i, j, k, e))
            key = (i, j, k)
            if key in target_keys:
                found_raw[key] = (parts[3], e)

    dom_nz = 0
    dom_C = 0
    dom_C3 = 0
    outer_dom_sites = set()
    mid_dom_sites = set()

    for i, j, k, e in rows_e:
        de = e - emax
        pureC = (i % 8 < 2) and (j % 8 < 2) and (k % 8 < 2)
        if de >= -20:
            dom_nz += 1
            if pureC:
                dom_C += 1
            else:
                dom_C3 += 1
            outer_dom_sites.add((i // 64, j // 64, k // 64))
            mid_dom_sites.add(((i // 8) % 8, (j // 8) % 8, (k // 8) % 8))

        on = is_on_o512(i, j, k)
        if on:
            cat = "on_C" if pureC else "on_C3"
        else:
            is_id = (i // 8 == 0) and (j // 8 == 0) and (k // 8 == 0)
            if pureC:
                cat = "off_C_id" if is_id else "off_C_nid"
            else:
                cat = "off_C3_id" if is_id else "off_C3_nid"
        c = cats[cat]
        c[0] += 1
        if de > c[1]:
            c[1] = de

    with mpmath.workprec(128):
        vals = {}
        for key, (ms, e) in found_raw.items():
            vals[key] = mpmath.ldexp(tbio.hex_mant_to_mpf(ms), e - emax)
        ref = abs(vals.get((0, 2, 2), mpmath.mpf(0)))
        if ref > 0:
            d000 = float((abs(vals.get((0, 0, 0), mpmath.mpf(0))) - ref) / ref)
            d011 = float((abs(vals.get((0, 1, 1), mpmath.mpf(0))) - ref) / ref)
            r010 = float(vals.get((0, 1, 0), mpmath.mpf(0)) / ref)
            r023 = float(vals.get((0, 2, 3), mpmath.mpf(0)) / ref)
        else:
            d000 = d011 = r010 = r023 = None

    return {
        "nz": nz,
        "dom_nz": dom_nz,
        "dom_C": dom_C,
        "dom_C3": dom_C3,
        "outer_dom_edges": len(outer_dom_sites),
        "mid_dom_edges": len(mid_dom_sites),
        "on_C_max_de": cats["on_C"][1] if cats["on_C"][0] > 0 else None,
        "on_C3_max_de": cats["on_C3"][1] if cats["on_C3"][0] > 0 else None,
        "off_C_id_max_de": cats["off_C_id"][1] if cats["off_C_id"][0] > 0 else None,
        "off_C_nid_max_de": cats["off_C_nid"][1] if cats["off_C_nid"][0] > 0 else None,
        "off_C3_id_max_de": cats["off_C3_id"][1] if cats["off_C3_id"][0] > 0 else None,
        "off_C3_nid_max_de": cats["off_C3_nid"][1] if cats["off_C3_nid"][0] > 0 else None,
        "d000_rel": d000,
        "d011_rel": d011,
        "r010_rel": r010,
        "r023_rel": r023,
    }


def write_comparison_tsv(summary: dict, path: pathlib.Path) -> None:
    hdr = [
        "pattern",
        "elapsed_sec",
        "nz_tau20",
        "dom_tau20",
        "outer_edges_tau20",
        "mid_edges_tau20",
        "d000_tau10",
        "d011_tau10",
        "r010_tau2",
        "r010_tau10",
        "r010_tau20",
        "growth_2_to_10",
        "growth_10_to_20",
        "d000_tau20",
        "d011_tau20",
        "sign_class_tau20",
    ]
    lines = ["\t".join(hdr)]
    for pid, pdata in summary["patterns"].items():
        snaps = pdata["snapshots"]
        s2 = snaps.get("2", {})
        s10 = snaps.get("10", {})
        s20 = snaps.get("20", {})
        r2 = s2.get("r010_rel")
        r10 = s10.get("r010_rel")
        r20 = s20.get("r010_rel")
        g2_10 = (abs(r10) / abs(r2)) if (r2 and r10) else None
        g10_20 = (abs(r20) / abs(r10)) if (r10 and r20) else None
        d000_20 = s20.get("d000_rel")
        d011_20 = s20.get("d011_rel")
        if d000_20 is not None and d011_20 is not None:
            if d000_20 > 0 and d011_20 < 0:
                scls = "N64_like(000>022>011)"
            elif d000_20 < 0 and d011_20 > 0:
                scls = "N512_flip(000<022<011)"
            else:
                scls = "other"
        else:
            scls = "na"
        def fval(x):
            return "" if x is None else f"{x:.6e}"
        row = [
            pid,
            f"{pdata['elapsed_sec']:.1f}",
            str(s20.get("nz", "")),
            str(s20.get("dom_nz", "")),
            str(s20.get("outer_dom_edges", "")),
            str(s20.get("mid_dom_edges", "")),
            fval(s10.get("d000_rel")),
            fval(s10.get("d011_rel")),
            fval(r2),
            fval(r10),
            fval(r20),
            f"{g2_10:.4f}" if g2_10 is not None else "",
            f"{g10_20:.4f}" if g10_20 is not None else "",
            fval(d000_20),
            fval(d011_20),
            scls,
        ]
        lines.append("\t".join(row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--patterns",
        nargs="+",
        default=[
            "P0_baseline_1cell_1e-4",
            "P1_1cell_64e-4",
            "P2_outer64x64_uniform_seed",
            "P3_kron_O8_x_N64seed",
        ],
    )
    args = ap.parse_args()

    assert sha256(BASE_INIT) == BASE_INIT_SHA256, "BASE_INIT sha256 mismatch"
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
            "prec_bits": PREC,
            "steps": STEPS,
            "threads": THREADS,
            "save_steps": SAVE_STEPS,
            "patterns": {},
        }
    summary["script_sha256"] = sha256(pathlib.Path(__file__))

    for pid in args.patterns:
        print(f"\n=== Pattern: {pid} ===", flush=True)
        init_path, extra_args, meta = make_pattern_init(pid, init_dir)
        od = OUT / pid
        cmd = [
            str(ENGINE),
            "--init-file",
            str(init_path),
            "--prec",
            str(PREC),
            "--steps",
            str(STEPS),
            "--threads",
            str(THREADS),
            "--save-steps",
            SAVE_STEPS,
            "--out-dir",
            str(od),
        ] + extra_args
        done_file = od / "run_args.json"
        meta_file = od / "run_meta.json"
        if (
            done_file.exists()
            and meta_file.exists()
            and json.loads(done_file.read_text(encoding="utf-8")) == cmd
            and json.loads(meta_file.read_text(encoding="utf-8")).get("stopped_reason") == "completed"
        ):
            print(f"  [skip] already completed: {od}", flush=True)
        else:
            od.mkdir(parents=True, exist_ok=True)
            t0 = time.time()
            p = subprocess.run(cmd, capture_output=True, text=True)
            wall = time.time() - t0
            (od / "stdout.txt").write_text(p.stdout, encoding="utf-8")
            (od / "stderr.txt").write_text(p.stderr, encoding="utf-8")
            if p.returncode != 0:
                raise RuntimeError(f"{pid} failed: {p.stderr}")
            done_file.write_text(json.dumps(cmd, ensure_ascii=False, indent=1), encoding="utf-8")
            print(f"  [done] {p.stdout.strip()} (wall {wall:.1f}s)", flush=True)

        rmeta = json.loads(meta_file.read_text(encoding="utf-8"))
        snaps = {}
        for tau in SNAP_LIST:
            sp = od / "states" / f"state_tau_{tau:06d}.tri2"
            if sp.exists():
                snaps[str(tau)] = analyze_snapshot(sp)
        summary["patterns"][pid] = {
            "meta": meta,
            "init_file": str(init_path.relative_to(HERE)),
            "init_sha256": sha256(init_path),
            "args": cmd,
            "elapsed_sec": rmeta.get("elapsed_sec"),
            "E_final": (od / "E_final.txt").read_text(encoding="utf-8").strip(),
            "snapshots": snaps,
        }
        sum_path.write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
        write_comparison_tsv(summary, OUT / "comparison.tsv")

        s10 = snaps.get("10", {})
        s20 = snaps.get("20", {})
        print(
            f"  tau=10: d000={s10.get('d000_rel')} d011={s10.get('d011_rel')} r010={s10.get('r010_rel')}",
            flush=True,
        )
        print(
            f"  tau=20: nz={s20.get('nz')} dom={s20.get('dom_nz')} d000={s20.get('d000_rel')} d011={s20.get('d011_rel')} r010={s20.get('r010_rel')}",
            flush=True,
        )

    print("\nALL_PATTERNS_DONE", flush=True)


if __name__ == "__main__":
    main()
