#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の枠に置いた H4 ⊗ H の無摂動基準走行（5 件目、512 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - 初期値: T(64A+i, 64B+j, 64C+k) = H4(A,B,C) · H(i,j,k)。
        H4 は O8 の構造定数を A,B,C ∈ {0,1,2,3} に制限したもの（±1、非ゼロ 16 個。anti.O8_DICT からそのまま取る）。
        H は 1 件目と同じ（論文 1 の系列 1B の init_eps000.tri2、非ゼロ 512 個）。新しい割り算・正規化なし。非ゼロ 16 × 512 = 8192 個。
        外側の添字が 4 以上のマスは厳密に 0 なので、中身は N = 256 の配列と同じである（N = 512 の枠に入れてあるだけ）。
  - エンジン（無改変）で 512 bit、100 歩、10 スレッド。波は置かない。
  - 読出しだけの割り算（申告）: 重みの比、参加率、ばらつき（最大/最小の比）。
毎歩の記録（per_step.tsv）:
  nz, dom_nz, outer_pr, mid_pr, pair01..pair67 : 状態全体（1〜4 件目と同じ指標）
  n_leak               : 外側の添字に 4 以上を含む非ゼロのマスの数（{0,1,2,3}^3 の外への漏れ）
  n_outer_blocks       : 値のある最外ブロックの数
  spread_dom, log2_spread_dom, growth_dom, n_cells_dom : 最外 16 ブロック間のばらつき（4 件目と同じ定義で、64 個を 16 個に変えたもの）。
        対象は最大成分から 2^-20 以内の内側のマス。spread_all は 2^-200 以内まで。
  n_incomplete         : 16 個の最外ブロックの一部にしか値が無い内側のマスの数
  w_bg, w_wave, w_other : b ∈ {0,1} / b ∈ {4,5} / その他の b の重み
  bg_pr_outer, bg_pr_mid : 背景チャネルの参加率
出力: runs/n512_H4xH_baseline_case5_20261209/
"""
from __future__ import annotations

import json
import pathlib
import platform
import sys
import time

import mpmath

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import run_n512_nonproduct_tau100_20261209 as anti  # noqa: E402
import run_n512_built_background_O8xH_baseline_20261209 as base  # noqa: E402
import run_n512_O8xH_local_wave_case2_20261209 as c2  # noqa: E402
import run_n512_O8x_paper1_eps010_uniform_product_case4_20261209 as c4  # noqa: E402

OUT = HERE / "runs" / "n512_H4xH_baseline_case5_20261209"
STEPS, KEEP_EVERY, N_OUTER = c2.STEPS, c2.KEEP_EVERY, 16


def make_init(path: pathlib.Path) -> tuple:
    h = []
    with open(base.H_FILE, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                continue
            p = line.split()
            if len(p) == 4:
                h.append((int(p[0]), int(p[1]), int(p[2]), p[3]))
    assert len(h) == 512
    h4 = {k: v for k, v in anti.O8_DICT.items() if max(k) <= 3}
    assert len(h4) == N_OUTER, len(h4)
    rows = []
    for (A, B, C), vA in h4.items():
        for i, j, k, s in h:
            val = s if int(vA) > 0 else (s[1:] if s.startswith("-") else "-" + s)
            rows.append((64 * A + i, 64 * B + j, 64 * C + k, val))
    rows.sort()
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# TRI_BIGEXP_STATE_V1\nN 512\nPREC_BITS {c2.PREC}\nTAU 0\nE_DEC 0\nNZ {len(rows)}\nFORMAT DEC\n")
        for i, j, k, v in rows:
            f.write(f"{i} {j} {k} {v}\n")
    return len(rows), {str(k): int(v) for k, v in sorted(h4.items())}


def outer_spread(full: dict) -> dict:
    groups, outer = {}, set()
    leak = 0
    for (i, j, k), (m, x) in full.items():
        o = (i // 64, j // 64, k // 64)
        outer.add(o)
        leak += 1 if max(o) >= 4 else 0
        groups.setdefault((i % 64, j % 64, k % 64), []).append((m, x))
    lg = {key: max(m.bit_length() + x for m, x in v) for key, v in groups.items()}
    gmax = max(lg.values())
    res = {"n_leak": leak, "n_outer_blocks": len(outer), "n_incomplete": sum(1 for v in groups.values() if len(v) != N_OUTER)}
    with mpmath.workprec(700):
        for name, thr in (("dom", -20), ("all", -200)):
            best, n = mpmath.mpf(0), 0
            for key, v in groups.items():
                if lg[key] - gmax < thr or len(v) != N_OUTER:
                    continue
                n += 1
                xmin = min(x for _, x in v)
                vals = [m << (x - xmin) for m, x in v]
                mx, mn = max(vals), min(vals)
                if mx != mn:
                    s = mpmath.log(mpmath.mpf(mx) / mpmath.mpf(mn), 2)
                    best = s if s > best else best
            res["spread_" + name] = float(best)
            res["log2_spread_" + name] = float(mpmath.log(best, 2)) if best > 0 else float("nan")
            res["n_cells_" + name] = n
    return res


COLS = ["n_leak", "n_outer_blocks", "spread_dom", "log2_spread_dom", "growth_dom", "n_cells_dom", "spread_all", "log2_spread_all", "growth_all",
        "n_cells_all", "n_incomplete", "w_bg", "w_wave", "w_other", "bg_pr_outer", "bg_pr_mid"]


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init = OUT / "inits" / "init_H4xH.tri2"
    nz0, h4 = make_init(init)
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "h_file_sha256": anti.sha256(base.H_FILE), "init_sha256": anti.sha256(init), "init_nz": nz0, "h4_entries": h4,
               "prec_bits": c2.PREC, "steps": STEPS}
    t0 = time.time()
    summary["wall_sec_engine"] = c2.run_engine(init, OUT / "run_p512")
    print(f"engine done {summary['wall_sec_engine']}s", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(COLS) + "\n")
    prev = {}
    for t in range(STEPS + 1):
        sp = OUT / "run_p512" / "states" / f"state_tau_{t:06d}.tri2"
        m = anti.analyze_snapshot_simple(sp)
        res = outer_spread(c4.load_full(sp))
        ch, _ = c4.channels(c2.load_int(sp))
        res.update(ch)
        for name, src in (("growth_dom", "spread_dom"), ("growth_all", "spread_all")):
            res[name] = (res[src] / prev[src]) if prev.get(src) else float("nan")
            prev[src] = res[src]
        fr = m["inner_pair_fracs"]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t"
                 + "\t".join(f"{res[c]:.9e}" if isinstance(res[c], float) else str(res[c]) for c in COLS) + "\n")
        ps.flush()
        if t % 10 == 0:
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} mid_pr={m['mid_pr']} "
                  + " ".join(f"{c}={res[c]:.4e}" if isinstance(res[c], float) else f"{c}={res[c]}" for c in COLS) + f" t={time.time() - t0:.0f}s", flush=True)
        if t % KEEP_EVERY != 0:
            sp.unlink()
    ps.close()
    summary.update({"status": "completed", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
