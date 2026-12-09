#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の作り込んだ背景 O8 ⊗ H に局在した波を置く試験（2 件目、512 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - 背景: 1 件目と同じ O8 ⊗ H（run_n512_built_background_O8xH_baseline_20261209.make_init をそのまま使う）。
  - 波: 外側 (0,0,0) × 中段 (0,0,0) のブロックの 8 マス（内側 a,c ∈ {2,3}、b ∈ {0,1}）を、いまの値の (1 + 2^-20) 倍にする。
        2^-20 = 0.00000095367431640625 は有限小数なので、H の 10 進の値との積は 10 進で厳密に書ける（decimal、丸めなし）。
        変わるのは初期値ファイルの 8 行だけ（assert で確かめる）。
  - エンジン（無改変）で 512 bit、100 歩、10 スレッド。乱れなし（基準）と乱れありを順に、毎歩の状態を出して走らせる。
  - 読出しだけの割り算（申告）: 差を読むとき、両方の状態をそれぞれ自分の二乗和の平方根で割ってから引く。状態ファイルには触らない。
        計算は整数で行う（仮数の上位 256 bit、最大から 2^-300 未満のマスは落とす）。差は 2^-20 程度から始まるので倍精度では読まない。
毎歩の記録（per_step.tsv）:
  乱れありの状態そのもの: nz、主成分の数、外側・中段の参加率、色の対の重み（1 件目と同じ指標）
  diff_norm            : 差（そろえた後）の二乗和の平方根
  growth               : diff_norm の前の歩との比
  pr_outer / pr_mid / pr_all : 差の二乗和の参加率（外側 64 ブロック / 中段 64 ブロック / 4096 ブロック）
  f_origin / f_outer_only / f_mid_only / f_both : 差の二乗和の 4 区分
        （原点ブロック / 外側だけ原点でない / 中段だけ原点でない / 両方とも原点でない）
  f_shape              : 差のうち、各ブロックの中で背景のそのブロックに比例しない部分（形の乱れ）の割合
  f_outside_8cells     : 差のうち、内側の 8 マス（色 {2,3}）の外にある部分の割合
20 歩ごと（blocks.tsv）: 差の二乗和が大きいブロックの上位 10 個。
状態ファイルは 20 歩ごとのものだけ残す（git の対象外）。
出力: runs/n512_O8xH_local_wave_case2_20261209/
"""
from __future__ import annotations

import decimal
import json
import math
import pathlib
import platform
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import run_n512_nonproduct_tau100_20261209 as anti  # noqa: E402
import run_n512_built_background_O8xH_baseline_20261209 as base  # noqa: E402

ENGINE = base.ENGINE
OUT = HERE / "runs" / "n512_O8xH_local_wave_case2_20261209"
STEPS, PREC, THREADS, KEEP_EVERY = 100, 512, 10, 20
EPS_SHIFT = 20            # ε = 2^-20
MBITS, CUT = 256, 300     # 読出し: 仮数の上位 256 bit、最大から 2^-300 未満は落とす
QBITS = 400               # 差を倍精度に直す前の固定小数の桁


def make_perturbed(src: pathlib.Path, dst: pathlib.Path) -> list:
    decimal.getcontext().prec = 600
    fac = 1 + decimal.Decimal(1) / (decimal.Decimal(2) ** EPS_SHIFT)
    changed = []
    with open(src, "r", encoding="utf-8") as f, open(dst, "w", encoding="utf-8", newline="\n") as g:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                g.write(line)
                continue
            p = line.split()
            i, j, k = int(p[0]), int(p[1]), int(p[2])
            if i < 8 and j < 8 and k < 8:
                old = decimal.Decimal(p[3])
                new = old * fac
                s = format(new, "f")
                changed.append((i, j, k, p[3], s))
                g.write(f"{i} {j} {k} {s}\n")
            else:
                g.write(line)
    assert not decimal.getcontext().flags[decimal.Inexact], "積が丸められた"
    assert len(changed) == 8, len(changed)
    return changed


def load_int(path: pathlib.Path) -> dict:
    """(i,j,k) -> 整数。値 = 整数 × 2^(emax - CUT - MBITS)。共通の倍率は後で二乗和の平方根で割るので効かない。"""
    raw = []
    emax = None
    with open(path, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                assert not body or line.split()[1] == "BIGEXP_HEX"
                continue
            p = line.split()
            if len(p) < 5 or p[3] in ("0", "-0"):
                continue
            tok = p[3]
            neg = tok.startswith("-")
            h = tok.lstrip("-")
            assert h.startswith("0."), tok
            h = h[2:]
            if "@" in h:
                h, tail = h.split("@")
                assert int(tail) == 0, tok
            nd = MBITS // 4
            h = (h + "0" * nd)[:nd]
            m = int(h, 16)
            if m == 0:
                continue
            e = int(p[4])
            raw.append((int(p[0]), int(p[1]), int(p[2]), -m if neg else m, e))
            emax = e if emax is None or e > emax else emax
    out = {}
    for i, j, k, m, e in raw:
        sh = e - emax + CUT
        if sh < 0:
            continue
        out[(i, j, k)] = m << sh
    return out


def pr(ws) -> float:
    s = sum(ws)
    s2 = sum(w * w for w in ws)
    return (s * s / s2) if s2 > 0 else float("nan")


def diff_metrics(bg: dict, pt: dict) -> tuple:
    nb = math.isqrt(sum(v * v for v in bg.values()))
    np_ = math.isqrt(sum(v * v for v in pt.values()))
    den = nb * np_
    blocks = {}
    for key in set(bg) | set(pt):
        num = pt.get(key, 0) * nb - bg.get(key, 0) * np_
        d = math.ldexp(float((num << QBITS) // den), -QBITS) if num >= 0 else -math.ldexp(float(((-num) << QBITS) // den), -QBITS)
        b = math.ldexp(float((abs(bg.get(key, 0)) << QBITS) // nb), -QBITS) * (1 if bg.get(key, 0) >= 0 else -1)
        i, j, k = key
        blk = ((i // 64, j // 64, k // 64), ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8))
        blocks.setdefault(blk, []).append((d, b, (i % 8, j % 8, k % 8)))
    e_blk, e_shape, e_out8 = {}, 0.0, 0.0
    for blk, cells in blocks.items():
        dd = sum(d * d for d, _, _ in cells)
        bb = sum(b * b for _, b, _ in cells)
        db = sum(d * b for d, b, _ in cells)
        e_blk[blk] = dd
        e_shape += dd - (db * db / bb if bb > 0 else 0.0)
        e_out8 += sum(d * d for d, _, (a, b_, c) in cells if not (a in (2, 3) and b_ in (0, 1) and c in (2, 3)))
    tot = sum(e_blk.values())
    z = (0, 0, 0)
    e_outer, e_mid = {}, {}
    f = {"origin": 0.0, "outer_only": 0.0, "mid_only": 0.0, "both": 0.0}
    for (o, m), e in e_blk.items():
        e_outer[o] = e_outer.get(o, 0.0) + e
        e_mid[m] = e_mid.get(m, 0.0) + e
        f["origin" if (o == z and m == z) else "outer_only" if m == z else "mid_only" if o == z else "both"] += e
    res = {"diff_norm": math.sqrt(tot), "pr_outer": pr(list(e_outer.values())), "pr_mid": pr(list(e_mid.values())),
           "pr_all": pr(list(e_blk.values())), "f_shape": max(e_shape, 0.0) / tot, "f_outside_8cells": e_out8 / tot}
    res.update({"f_" + k: v / tot for k, v in f.items()})
    top = sorted(e_blk.items(), key=lambda kv: -kv[1])[:10]
    return res, [(o, m, e / tot) for (o, m), e in top]


def run_engine(init: pathlib.Path, od: pathlib.Path) -> float:
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(STEPS), "--threads", str(THREADS),
           "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(od / "stdout.txt", "w", encoding="utf-8") as so, open(od / "stderr.txt", "w", encoding="utf-8") as se:
        rc = subprocess.run(cmd, stdout=so, stderr=se).returncode
    assert rc == 0, rc
    return round(time.time() - t0, 1)


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init_bg = OUT / "inits" / "init_O8xH.tri2"
    init_pt = OUT / "inits" / "init_O8xH_wave_eps2m20.tri2"
    nz0 = base.make_init(init_bg)
    changed = make_perturbed(init_bg, init_pt)
    with open(OUT / "changed_cells.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("i\tj\tk\told\tnew\n")
        for c in changed:
            f.write("\t".join(str(x) for x in c) + "\n")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "h_file_sha256": anti.sha256(base.H_FILE), "init_bg_sha256": anti.sha256(init_bg), "init_pt_sha256": anti.sha256(init_pt),
               "init_nz": nz0, "prec_bits": PREC, "steps": STEPS, "eps": f"2^-{EPS_SHIFT}", "n_changed_cells": len(changed),
               "readout": {"mant_bits": MBITS, "cut_log2": -CUT, "normalization": "each state divided by its own sqrt(sum of squares), readout only"}}
    t0 = time.time()
    summary["wall_sec_bg"] = run_engine(init_bg, OUT / "bg_p512")
    print(f"bg done {summary['wall_sec_bg']}s", flush=True)
    summary["wall_sec_pt"] = run_engine(init_pt, OUT / "wave_p512")
    print(f"wave done {summary['wall_sec_pt']}s", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    cols = ["diff_norm", "growth", "pr_outer", "pr_mid", "pr_all", "f_origin", "f_outer_only", "f_mid_only", "f_both", "f_shape", "f_outside_8cells"]
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(cols) + "\n")
    bl = open(OUT / "blocks.tsv", "w", encoding="utf-8", newline="\n")
    bl.write("tau\trank\touter\tmid\tfraction_of_diff\n")
    prev = None
    for t in range(STEPS + 1):
        sb = OUT / "bg_p512" / "states" / f"state_tau_{t:06d}.tri2"
        sp = OUT / "wave_p512" / "states" / f"state_tau_{t:06d}.tri2"
        m = anti.analyze_snapshot_simple(sp)
        res, top = diff_metrics(load_int(sb), load_int(sp))
        res["growth"] = (res["diff_norm"] / prev) if prev else float("nan")
        prev = res["diff_norm"]
        fr = m["inner_pair_fracs"]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t"
                 + "\t".join(f"{res[c]:.9e}" for c in cols) + "\n")
        ps.flush()
        if t % KEEP_EVERY == 0:
            for r, (o, mm, fr_) in enumerate(top, 1):
                bl.write(f"{t}\t{r}\t{o}\t{mm}\t{fr_:.9e}\n")
            bl.flush()
        if t % 10 == 0:
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} mid_pr={m['mid_pr']} c23={fr['(2,3)']} "
                  + " ".join(f"{c}={res[c]:.4e}" for c in cols) + f" t={time.time() - t0:.0f}s", flush=True)
        if t % KEEP_EVERY != 0:
            sb.unlink()
            sp.unlink()
    ps.close()
    bl.close()
    summary.update({"status": "completed", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
