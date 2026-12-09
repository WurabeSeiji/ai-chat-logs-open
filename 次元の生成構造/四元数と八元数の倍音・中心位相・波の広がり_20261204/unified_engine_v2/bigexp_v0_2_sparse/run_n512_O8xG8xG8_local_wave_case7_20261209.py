#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: O8 ⊗ G8 ⊗ G8 に、最外と中段の両方で局在した小さな波を置く試験（7 件目、512 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。2 件目（O8 ⊗ H に同じ大きさの波、τ ≈ 88 で崩壊）の対照。
  - 背景: 6 件目と同じ O8 ⊗ G8 ⊗ G8（非ゼロ 4096 個）。
  - 波: 最外 (A,B,C) = (0,0,0) かつ中段 (a,b,c) = (2,0,2) の内側 8 マスの値を (1 + 2^-20) 倍にする。10 進で厳密（丸めなしを確かめる）。
        初期値ファイルで変わるのは 8 行だけ。非ゼロは 4096 個のまま。
  - エンジン（無改変）で 512 bit、100 歩、10 スレッド。乱れなし（基準）と波ありを順に走らせる。
  - 読出しだけの割り算（申告）: 重みの比、参加率、ばらつき、二乗和の平方根でそろえること、64 ブロックの平均を取ること。全桁の整数で計算する。
毎歩の記録（per_step.tsv、断りのないものは波ありの状態）:
  nz, dom_nz, outer_pr, mid_pr, pair01..pair67, pr_mid_blocks, pr_inner_cells, n_mid_blocks, n_inner_cells, w_mid_bg, w_inner_bg : 6 件目と同じ指標
  log2_dB, dB_growth : 状態自身から取った最外で非一様な成分 ΔB の大きさ（状態全体の二乗和の平方根に対する比の log2）と 1 歩の比。
        作り方: 最外 64 ブロックそれぞれに、その歩のブロックの符号（基準の状態から取る。O8 と Õ8 の交代を含む）を掛けて向きをそろえ、
        64 ブロックの平均を引く。基準の状態は符号を取るためだけに使い、値は使わない。
  dB_pr_outer, dB_origin : ΔB の二乗和の、最外 64 ブロックでの参加率と、最外 (0,0,0) ブロックの割合
  dB_mid202, dB_origin_mid202 : ΔB の二乗和のうち、中段 (2,0,2) にある割合（全最外ブロック）と、最外 (0,0,0) × 中段 (2,0,2) にある割合
  dB_pr_mid : ΔB の二乗和の、中段のブロックでの参加率
  log2_spread_dom : 最外 64 ブロック間のばらつき（1 件目と同じ定義）
  log2_diff_bg, diff_bg_growth, log2_diff_bg_uniform, log2_diff_bg_nonuniform : 基準（乱れなし 512 bit）との全状態の差（それぞれ二乗和の平方根でそろえて引く）と、
        その最外で一様な部分・非一様な部分
出力: runs/n512_O8xG8xG8_local_wave_case7_20261209/
"""
from __future__ import annotations

import decimal
import json
import math
import pathlib
import platform
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import run_n512_nonproduct_tau100_20261209 as anti  # noqa: E402
import run_n512_O8xH_local_wave_case2_20261209 as c2  # noqa: E402
import run_n512_O8x_paper1_eps010_uniform_product_case4_20261209 as c4  # noqa: E402
import run_n512_O8xG8xG8_baseline_case6_20261209 as c6  # noqa: E402

OUT = HERE / "runs" / "n512_O8xG8xG8_local_wave_case7_20261209"
STEPS, KEEP_EVERY, PREC = 100, 20, 512
EPS_SHIFT = 20
MID = (2, 0, 2)


def make_perturbed(src: pathlib.Path, dst: pathlib.Path) -> list:
    decimal.getcontext().prec = 900
    decimal.getcontext().clear_flags()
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
            if max(i, j, k) < 64 and (i // 8, j // 8, k // 8) == MID:
                s = format(decimal.Decimal(p[3]) * fac, "f")
                changed.append((i, j, k, p[3], s))
                g.write(f"{i} {j} {k} {s}\n")
            else:
                g.write(line)
    assert not decimal.getcontext().flags[decimal.Inexact], "積が丸められた"
    assert len(changed) == 8, len(changed)
    return changed


def delta_b(pt: dict, bg: dict) -> dict:
    """状態 pt 自身の最外で非一様な成分。bg はブロックの符号を取るためだけに使う。"""
    # ブロックの符号: 基準の状態で、同じ内側のマスの最外 (0,0,0) ブロックとの符号の積。内側のマスによらないことを確かめる。
    bsign = {}
    for (i, j, k), v in bg.items():
        v0 = bg.get((i % 64, j % 64, k % 64))
        if v0 is None:
            continue
        s = (1 if v > 0 else -1) * (1 if v0 > 0 else -1)
        o = (i // 64, j // 64, k // 64)
        assert bsign.setdefault(o, s) == s, (o, i, j, k)
    assert len(bsign) == 64, len(bsign)
    tot = sum(v * v for v in pt.values())
    groups = {}
    for (i, j, k), v in pt.items():
        o = (i // 64, j // 64, k // 64)
        groups.setdefault((i % 64, j % 64, k % 64), {})[o] = v * bsign[o]
    e_outer, e_mid = {}, {}
    e_o202 = 0
    for inner, d in groups.items():
        assert len(d) == 64, (inner, len(d))
        ssum = sum(d.values())
        mk = (inner[0] // 8, inner[1] // 8, inner[2] // 8)
        for o, v in d.items():
            e = (64 * v - ssum) ** 2          # (64 ΔB)^2
            e_outer[o] = e_outer.get(o, 0) + e
            e_mid[mk] = e_mid.get(mk, 0) + e
            if o == (0, 0, 0) and mk == MID:
                e_o202 += e
    et = sum(e_outer.values())
    if et == 0:
        return {"log2_dB": float("nan"), "dB_pr_outer": float("nan"), "dB_origin": float("nan"), "dB_mid202": float("nan"),
                "dB_origin_mid202": float("nan"), "dB_pr_mid": float("nan")}
    from run_n512_O8xH_orthogonal_wave_case3_20261209 import to_f
    return {"log2_dB": c6.log2_int_sqrt(et, math.isqrt(tot)) - 6.0,
            "dB_pr_outer": c2.pr([to_f(e, et) for e in e_outer.values()]), "dB_origin": to_f(e_outer.get((0, 0, 0), 0), et),
            "dB_mid202": to_f(e_mid.get(MID, 0), et), "dB_origin_mid202": to_f(e_o202, et),
            "dB_pr_mid": c2.pr([to_f(e, et) for e in e_mid.values()])}


COLS = ["pr_mid_blocks", "pr_inner_cells", "n_mid_blocks", "n_inner_cells", "w_mid_bg", "w_inner_bg",
        "log2_dB", "dB_growth", "dB_pr_outer", "dB_origin", "dB_mid202", "dB_origin_mid202", "dB_pr_mid", "log2_spread_dom",
        "log2_diff_bg", "diff_bg_growth", "log2_diff_bg_uniform", "log2_diff_bg_nonuniform"]


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init_bg = OUT / "inits" / "init_O8xG8xG8.tri2"
    init_pt = OUT / "inits" / "init_O8xG8xG8_wave_eps2m20.tri2"
    nz0, g8 = c6.make_init(init_bg)
    changed = make_perturbed(init_bg, init_pt)
    with open(OUT / "changed_cells.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("i\tj\tk\told\tnew\n")
        for c in changed:
            f.write("\t".join(str(x) for x in c) + "\n")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "init_bg_sha256": anti.sha256(init_bg), "init_pt_sha256": anti.sha256(init_pt), "init_nz": nz0,
               "prec_bits": PREC, "steps": STEPS, "eps": f"2^-{EPS_SHIFT}", "outer": [0, 0, 0], "mid": list(MID), "n_changed_cells": len(changed)}
    t0 = time.time()
    summary["wall_sec_bg"] = c6.run_engine(init_bg, OUT / "bg_p512", PREC)
    summary["wall_sec_wave"] = c6.run_engine(init_pt, OUT / "wave_p512", PREC)
    print(f"engines done bg {summary['wall_sec_bg']}s wave {summary['wall_sec_wave']}s", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(COLS) + "\n")
    prev = {}
    for t in range(STEPS + 1):
        sb = OUT / "bg_p512" / "states" / f"state_tau_{t:06d}.tri2"
        sp = OUT / "wave_p512" / "states" / f"state_tau_{t:06d}.tri2"
        m = anti.analyze_snapshot_simple(sp)
        pt, bg = c6.load_signed(sp), c6.load_signed(sb)
        res, _, _ = c6.level_weights(pt)
        res.update(delta_b(pt, bg))
        res["log2_spread_dom"] = c4.outer_spread(c4.load_full(sp))["log2_spread_dom"]
        d = c6.precision_diff(pt, bg)
        res.update({"log2_diff_bg": d["log2_diff_p512_p1024"], "log2_diff_bg_uniform": d["log2_diff_uniform"],
                    "log2_diff_bg_nonuniform": d["log2_diff_nonuniform"]})
        for name, src in (("dB_growth", "log2_dB"), ("diff_bg_growth", "log2_diff_bg")):
            ok = prev.get(src) is not None and not math.isnan(res[src])
            res[name] = 2.0 ** (res[src] - prev[src]) if ok else float("nan")
            prev[src] = None if math.isnan(res[src]) else res[src]
        fr = m["inner_pair_fracs"]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t"
                 + "\t".join(f"{res[c]:.9e}" if isinstance(res[c], float) else str(res[c]) for c in COLS) + "\n")
        ps.flush()
        if t % 10 == 0:
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} mid_pr={m['mid_pr']} "
                  + " ".join(f"{c}={res[c]:.4e}" if isinstance(res[c], float) else f"{c}={res[c]}" for c in COLS) + f" t={time.time() - t0:.0f}s", flush=True)
        if t % KEEP_EVERY != 0:
            sb.unlink()
            sp.unlink()
    ps.close()
    summary.update({"status": "completed", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
