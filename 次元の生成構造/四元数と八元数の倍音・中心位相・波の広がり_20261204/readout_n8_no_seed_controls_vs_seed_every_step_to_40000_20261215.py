#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 8 の種なしの対照走行（40000 歩）と、毎歩の種の走行（＋ε、交互）を同じ量で並べる。2026-12-15

対象:
  種なし   unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/runs/n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215/
  毎歩の種 unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/runs/check_n8_v0_4_vs_v0_3_stepwise_runs_20261215/
          （v0_4 の走行。v0_3 の 1 歩ずつの走行と全歩・全状態が一致することを確かめてあるもの。＋ε と交互）
  どれも 512 ビット、同じ出発点の状態ファイル、同じ 40000 歩。

読む量（どの走行も trajectory.tsv ＝ 種を足す前の状態を測った記録から、同じ式で）:
  c(s) = 2·(k_tri + norm_log2(s) − 3·norm_log2(s−1))   s = 1 … 40000
    種なしでは Tri 1 回ぶん。毎歩の種の走行では、norm_log2(s−1) が種を足す前の値なので、種を足した分も含む。
  1 歩で |Δc| > 0.3 の歩の数（s ≥ 2）、c の最小・最大、最後の 1000 歩の c の最小・最大。
  nz（0 でないマスの数）の最小・最大。
  保存した歩ごとの「いちばん大きいマスから 8 ビット以内のマスの数」（状態ファイルから。log2|x| = e2 + 4·e16 + log2(仮数)。
    指数部 e2 は何千ビットにもなる整数なので、整数のまま差を取ってから端数を足す）。
割り算: log2 を取る以外に、状態どうしの割り算・正規化はしない。乱数なし。

出力: results/readout_n8_no_seed_controls_vs_seed_every_step_to_40000_20261215.{txt,json}
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.set_int_max_str_digits(0)   # 指数部の 10 進表記が 4300 桁を超えるマスがある（上限のない整数）
HERE = pathlib.Path(__file__).resolve().parent
V04 = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
NOSEED = V04 / "n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215"
SEEDED = V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215"
OUT = HERE / "results" / "readout_n8_no_seed_controls_vs_seed_every_step_to_40000_20261215"
STARTS = ["tau0_table", "tau5000_bg_seed1", "tau5000_bg_seed2"]
EPS = ["1over10000", "1over640000", "1over40960000"]
JUMP = 0.3
TOP_BITS = 8
LINES = []


def P(s=""):
    print(s)
    LINES.append(s)


def read_traj(d):
    rows = []
    with open(d / "trajectory.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            r = dict(zip(head, ln.rstrip("\n").split("\t")))
            rows.append((int(r["tau"]), int(r["k_tri"]), int(r["nz"]), float(r["norm_log2"])))
    return rows


def cell_log2(m, e2):
    neg = m.startswith("-")
    body = m[1:] if neg else m
    digits, e16 = body.split("@")
    digits = digits[2:]                      # "0." を外す
    v = int(digits[:16], 16) / 16 ** len(digits[:16])
    return 4 * int(e16) + int(e2), math.log2(v)     # (整数の部分, 端数)。指数部は何千ビットにもなるので整数のまま持つ


def top_cells(path):
    mags = []
    with open(path, encoding="utf-8") as f:
        for ln in f:
            if ln and ln[0].isdigit():
                i, j, k, m, e2 = ln.split()
                mags.append(cell_log2(m, e2))
    e_max = max(e for e, _ in mags)
    near = [float(e - e_max) + f for e, f in mags if e_max - e <= 64]   # 64 ビットより下のマスは 8 ビット以内に入らない
    mx = max(near)
    return sum(1 for x in near if mx - x <= TOP_BITS), len(mags)


def readout(d):
    rows = read_traj(d)
    tau0 = rows[0][0]
    cs = [2.0 * (rows[i][1] + rows[i][3] - 3.0 * rows[i - 1][3]) for i in range(1, len(rows))]   # cs[i-1] = c(s = i)
    jumps = [i + 1 for i in range(1, len(cs)) if abs(cs[i] - cs[i - 1]) > JUMP]
    nzs = [r[2] for r in rows]
    tops = {}
    for p in sorted((d / "states").glob("state_tau_*.tri2")):
        s = int(p.stem.split("_")[-1]) - tau0
        tops[s] = top_cells(p)
    last_s = max(tops)
    return {"tau0": tau0, "steps": len(cs), "c_first": cs[0], "c_min": min(cs), "c_max": max(cs),
            "c_last1000_min": min(cs[-1000:]), "c_last1000_max": max(cs[-1000:]), "c_final": cs[-1],
            "steps_with_jump": len(jumps), "first_jump_s": jumps[0] if jumps else None,
            "nz_min": min(nzs), "nz_max": max(nzs), "nz_final": nzs[-1],
            "top_cells_at_s0": tops[0][0], "top_cells_final": tops[last_s][0], "top_cells_final_s": last_s,
            "top_cells_min_over_saved": min(v[0] for v in tops.values()),
            "top_cells_max_over_saved": max(v[0] for v in tops.values()), "saved_states": len(tops)}


def line(label, r):
    return (f"{label:<34} 跳び {r['steps_with_jump']:>5} 回（最初 s={r['first_jump_s']}）  "
            f"c: 最初 {r['c_first']:.9f}  最小 {r['c_min']:.6f}  最大 {r['c_max']:.6f}  "
            f"最後の1000歩 [{r['c_last1000_min']:.9f}, {r['c_last1000_max']:.9f}]  "
            f"大きいマス: s=0 で {r['top_cells_at_s0']} → s={r['top_cells_final_s']} で {r['top_cells_final']}"
            f"（保存した歩での範囲 {r['top_cells_min_over_saved']}〜{r['top_cells_max_over_saved']}）  nz {r['nz_min']}〜{r['nz_max']}")


def main():
    P("N = 8、512 ビット、40000 歩：種なしの対照と、毎歩の種（＋ε、交互）を同じ量で並べる")
    P(f"目安: 跳び = 1 歩で |Δc| > {JUMP}。大きいマス = いちばん大きいマスから {TOP_BITS} ビット以内。")
    out = {"jump_threshold": JUMP, "top_bits": TOP_BITS, "runs": {}}
    for sn in STARTS:
        P()
        P(f"== 出発点 {sn}")
        r = readout(NOSEED / f"{sn}__no_seed")
        out["runs"][f"{sn}__no_seed"] = r
        P(line("種なし", r))
        for sign in ("plus", "alternating"):
            for en in EPS:
                name = f"{sign}__{sn}__eps_{en}"
                r = readout(SEEDED / name)
                out["runs"][name] = r
                P(line(f"{sign} eps={en}", r))
    OUT.parent.mkdir(exist_ok=True)
    OUT.with_suffix(".txt").write_text("\n".join(LINES) + "\n", encoding="utf-8")
    OUT.with_suffix(".json").write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
