#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: O8 を 1 段だけにした背景 O8 ⊗ G8 ⊗ G8 の無摂動基準走行（6 件目、512 bit と 1024 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - G8: 1 件目で使った H のファイル（論文 1 の系列 1B の init_eps000.tri2、N = 64）の、添字 i,j,k < 8 のブロックの 8 マス
        （a,c ∈ {2,3}、b ∈ {0,1}、絶対値は 4 種類）をそのまま取り出したもの。
  - 初期値: T(64A+8a+p, 64B+8b+q, 64C+8c+r) = O8(A,B,C) · G8(a,b,c) · G8(p,q,r)。
        G8 どうしの積は 10 進で厳密に計算する（decimal、丸めなしを確かめる。340 桁になる）。O8 の ±1 は符号。新しい割り算・正規化なし。
        非ゼロ 64 × 8 × 8 = 4096 個。同じ初期値ファイルを 512 bit と 1024 bit の両方に渡す（エンジンが読み込むときにそれぞれの精度に丸める）。
  - エンジン（無改変）で 512 bit と 1024 bit、各 100 歩、10 スレッド。波は置かない。
  - 読出しだけの割り算（申告）: 重みの比、参加率、ばらつき（最大/最小の比）、二つの精度の状態を二乗和の平方根でそろえて引くこと。
毎歩の記録（per_step.tsv、断りのないものは 512 bit の状態）:
  nz, dom_nz, outer_pr, mid_pr, pair01..pair67 : 1〜5 件目と同じ指標（pair は内側の a,c の対）
  pr_mid_blocks, pr_inner_cells : 中段のブロック (a,b,c) ごと・内側のマス (p,q,r) ごとの二乗和の参加率
  n_mid_blocks, n_inner_cells   : 値のある中段のブロックの数・内側のマスの数
  w_mid_bg, w_inner_bg          : 中段の b ∈ {0,1} かつ a,c ∈ {2,3} の重み・内側の同じ条件の重み（G8 の 8 マスの外に出ていないか）
  spread_dom, log2_spread_dom, growth_dom, n_cells_dom, spread_all, ..., n_incomplete : 最外 64 ブロック間のばらつき（4 件目と同じ関数）
  log2_diff_p512_p1024, diff_growth : 512 bit と 1024 bit の同じ歩の状態を、それぞれ二乗和の平方根でそろえて引いた差の大きさ（log2）と 1 歩の比。
        全桁の整数で計算する（最外で一様に育つ向きもここには出る）。
  log2_diff_uniform, log2_diff_nonuniform : その差を、最外 64 ブロックで同じ部分（符号をそろえて 64 ブロックで平均したもの）とそれ以外に分けた大きさ（log2）。
        符号は、その歩の 1024 bit の状態の各マスの符号から取る（最外ブロック (0,0,0) の同じ内側のマスと同じ向きにそろえる）。
        訂正（2026-12-09）: 最初の版は固定の O8 の表の符号を使っていて、奇数歩（符号が Õ8 に反転する歩）の分け方が誤っていた。偶数歩の値は変わらない。
20 歩ごと（cells.tsv）: 中段のブロックごと・内側のマスごとの重み。
出力: runs/n512_O8xG8xG8_baseline_case6_20261209/
"""
from __future__ import annotations

import decimal
import json
import math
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

OUT = HERE / "runs" / "n512_O8xG8xG8_baseline_case6_20261209"
STEPS, KEEP_EVERY, THREADS = 100, 20, 10
PRECS = (512, 1024)
GUARD = 700  # 差を取る前に整数を左へずらす桁（平方根の切り捨てを差より十分小さくする）


def read_g8() -> dict:
    g = {}
    with open(base.H_FILE, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                continue
            p = line.split()
            if len(p) == 4 and max(int(p[0]), int(p[1]), int(p[2])) < 8:
                g[(int(p[0]), int(p[1]), int(p[2]))] = decimal.Decimal(p[3])
    assert len(g) == 8 and all(a in (2, 3) and b in (0, 1) and c in (2, 3) for a, b, c in g), sorted(g)
    return g


def make_init(path: pathlib.Path) -> tuple:
    decimal.getcontext().prec = 800
    decimal.getcontext().clear_flags()
    g = read_g8()
    rows = []
    for (A, B, C), vA in anti.O8_DICT.items():
        for (a, b, c), g1 in g.items():
            for (p, q, r), g2 in g.items():
                v = g1 * g2 * (1 if int(vA) > 0 else -1)
                rows.append((64 * A + 8 * a + p, 64 * B + 8 * b + q, 64 * C + 8 * c + r, format(v, "f")))
    assert not decimal.getcontext().flags[decimal.Inexact], "積が丸められた"
    rows.sort()
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# TRI_BIGEXP_STATE_V1\nN 512\nPREC_BITS 1024\nTAU 0\nE_DEC 0\nNZ {len(rows)}\nFORMAT DEC\n")
        for i, j, k, v in rows:
            f.write(f"{i} {j} {k} {v}\n")
    return len(rows), {str(k): format(v, "f") for k, v in sorted(g.items())}


def run_engine(init: pathlib.Path, od: pathlib.Path, prec: int) -> float:
    import subprocess
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(c2.ENGINE), "--init-file", str(init), "--prec", str(prec), "--steps", str(STEPS), "--threads", str(THREADS),
           "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(od / "stdout.txt", "w", encoding="utf-8") as so, open(od / "stderr.txt", "w", encoding="utf-8") as se:
        rc = subprocess.run(cmd, stdout=so, stderr=se).returncode
    assert rc == 0, rc
    return round(time.time() - t0, 1)


def load_signed(path: pathlib.Path) -> dict:
    """(i,j,k) -> 符号つきの整数。値 = 整数 × 2^(共通の指数)。全桁を使い、さらに GUARD bit 左へずらす。"""
    raw, xmin = [], None
    with open(path, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                continue
            p = line.split()
            if len(p) < 5 or p[3] in ("0", "-0"):
                continue
            neg = p[3].startswith("-")
            h = p[3].lstrip("-")
            assert h.startswith("0."), p[3]
            h = h[2:]
            if "@" in h:
                h, tail = h.split("@")
                assert int(tail) == 0
            m = int(h, 16)
            if m == 0:
                continue
            x = int(p[4]) - 4 * len(h)
            raw.append(((int(p[0]), int(p[1]), int(p[2])), -m if neg else m, x))
            xmin = x if xmin is None or x < xmin else xmin
    return {key: m << (x - xmin + GUARD) for key, m, x in raw}


def log2_int_sqrt(sumsq: int, den: int) -> float:
    if sumsq == 0:
        return float("nan")
    with mpmath.workprec(200):
        return float(mpmath.log(mpmath.mpf(sumsq), 2) / 2 - mpmath.log(mpmath.mpf(den), 2))


def precision_diff(a: dict, b: dict) -> dict:
    na = math.isqrt(sum(v * v for v in a.values()))
    nb = math.isqrt(sum(v * v for v in b.values()))
    den = na * nb
    num = {key: a.get(key, 0) * nb - b.get(key, 0) * na for key in set(a) | set(b)}
    tot = sum(v * v for v in num.values())
    # 最外 64 ブロックで同じ部分: O8 の符号を掛けて平均
    groups = {}
    for (i, j, k), v in num.items():
        # 符号は固定の O8 の表でなく、その歩の基準の状態 b から取る（Tri(O8) = 6·Õ8 で奇数歩は j = 0 面の符号が反転するため）。
        # 最外ブロック (0,0,0) の同じ内側のマスと同じ符号にそろえる。
        ref, ref0 = b.get((i, j, k), 0), b.get((i % 64, j % 64, k % 64), 0)
        sgn = (1 if ref > 0 else -1) * (1 if ref0 > 0 else -1) if ref and ref0 else 0
        groups.setdefault((i % 64, j % 64, k % 64), []).append(v * sgn if sgn else None)
    uni = non = 0
    for vals in groups.values():
        if any(v is None for v in vals) or len(vals) != 64:
            non += sum((v or 0) ** 2 for v in vals)
            continue
        s = sum(vals)
        # Σ v² = (Σ v)²/64 + Σ (v - 平均)²。64 倍して整数のまま持つ
        uni += s * s
        non += 64 * sum(v * v for v in vals) - s * s
    r = {"log2_diff_p512_p1024": log2_int_sqrt(tot, den),
         "log2_diff_uniform": log2_int_sqrt(uni, den) - 3.0 if uni else float("nan"),
         "log2_diff_nonuniform": log2_int_sqrt(non, den) - 3.0 if non else float("nan")}
    return r


def level_weights(pt: dict) -> tuple:
    tot = sum(v * v for v in pt.values())
    mid, inn = {}, {}
    for (i, j, k), v in pt.items():
        mk = ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8)
        ik = (i % 8, j % 8, k % 8)
        mid[mk] = mid.get(mk, 0) + v * v
        inn[ik] = inn.get(ik, 0) + v * v
    from run_n512_O8xH_orthogonal_wave_case3_20261209 import to_f
    midf = {k: to_f(e, tot) for k, e in mid.items()}
    innf = {k: to_f(e, tot) for k, e in inn.items()}
    ok = lambda t: t[0] in (2, 3) and t[1] in (0, 1) and t[2] in (2, 3)  # noqa: E731
    res = {"pr_mid_blocks": c2.pr(list(midf.values())), "pr_inner_cells": c2.pr(list(innf.values())),
           "n_mid_blocks": len(midf), "n_inner_cells": len(innf),
           "w_mid_bg": sum(e for k, e in midf.items() if ok(k)), "w_inner_bg": sum(e for k, e in innf.items() if ok(k))}
    return res, midf, innf


COLS = ["pr_mid_blocks", "pr_inner_cells", "n_mid_blocks", "n_inner_cells", "w_mid_bg", "w_inner_bg",
        "spread_dom", "log2_spread_dom", "growth_dom", "n_cells_dom", "spread_all", "log2_spread_all", "n_cells_all", "n_incomplete",
        "log2_diff_p512_p1024", "diff_growth", "log2_diff_uniform", "log2_diff_nonuniform"]


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init = OUT / "inits" / "init_O8xG8xG8.tri2"
    nz0, g8 = make_init(init)
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "h_file_sha256": anti.sha256(base.H_FILE), "init_sha256": anti.sha256(init), "init_nz": nz0, "g8": g8,
               "precs": list(PRECS), "steps": STEPS, "guard_bits": GUARD}
    t0 = time.time()
    for prec in PRECS:
        summary[f"wall_sec_p{prec}"] = run_engine(init, OUT / f"run_p{prec}", prec)
        print(f"engine p{prec} done {summary[f'wall_sec_p{prec}']}s", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(COLS) + "\n")
    ce = open(OUT / "cells.tsv", "w", encoding="utf-8", newline="\n")
    ce.write("tau\tlevel\tcell\tweight\n")
    prev = {}
    for t in range(STEPS + 1):
        s5 = OUT / "run_p512" / "states" / f"state_tau_{t:06d}.tri2"
        s10 = OUT / "run_p1024" / "states" / f"state_tau_{t:06d}.tri2"
        m = anti.analyze_snapshot_simple(s5)
        res = c4.outer_spread(c4.load_full(s5))
        a = load_signed(s5)
        lw, midf, innf = level_weights(a)
        res.update(lw)
        res.update(precision_diff(a, load_signed(s10)))
        res["growth_dom"] = (res["spread_dom"] / prev["spread_dom"]) if prev.get("spread_dom") else float("nan")
        res["diff_growth"] = (2.0 ** (res["log2_diff_p512_p1024"] - prev["d"])) if prev.get("d") is not None and not math.isnan(res["log2_diff_p512_p1024"]) else float("nan")
        prev["spread_dom"] = res["spread_dom"]
        prev["d"] = None if math.isnan(res["log2_diff_p512_p1024"]) else res["log2_diff_p512_p1024"]
        fr = m["inner_pair_fracs"]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t"
                 + "\t".join(f"{res[c]:.9e}" if isinstance(res[c], float) else str(res[c]) for c in COLS) + "\n")
        ps.flush()
        if t % KEEP_EVERY == 0:
            for level, d in (("mid", midf), ("inner", innf)):
                for k, e in sorted(d.items()):
                    ce.write(f"{t}\t{level}\t{k}\t{e:.12e}\n")
            ce.flush()
        if t % 10 == 0:
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} mid_pr={m['mid_pr']} "
                  + " ".join(f"{c}={res[c]:.4e}" if isinstance(res[c], float) else f"{c}={res[c]}" for c in COLS) + f" t={time.time() - t0:.0f}s", flush=True)
        if t % KEEP_EVERY != 0:
            s5.unlink()
            s10.unlink()
    ps.close()
    ce.close()
    summary.update({"status": "completed", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
