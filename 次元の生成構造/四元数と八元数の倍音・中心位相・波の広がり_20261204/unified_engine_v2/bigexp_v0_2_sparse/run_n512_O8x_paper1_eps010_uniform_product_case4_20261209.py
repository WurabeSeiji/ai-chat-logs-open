#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: 外側について一様な積の形 O8 ⊗ (H + εP) の走行（4 件目、512 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - 初期値: T(64A+i, 64B+j, 64C+k) = O8(A,B,C) · X(i,j,k)。
        X は論文 1 の系列 1B の初期値ファイル init_eps010.tri2（N = 64、H + εP、ε = 0.10、非ゼロ 640 個、10 進）をそのまま読む。
        波 P は H4 の 16 ブロックに乗り、内側は b ∈ {4,5}。O8 の ±1 は符号として付けるだけ。新しい割り算・正規化なし。非ゼロ 64 × 640 = 40960 個。
  - エンジン（無改変）で 512 bit、100 歩、10 スレッド。毎歩の状態を出し、20 歩ごとのものだけ残す。
  - 読出しだけの割り算（申告）: 重みの比、参加率、ばらつき（最大/最小の比）。状態ファイルには触らない。
毎歩の記録（per_step.tsv）:
  nz, dom_nz, outer_pr, mid_pr, pair01..pair67 : 状態全体（1〜3 件目と同じ指標）
  spread_dom, log2_spread_dom, growth_dom : 最外 64 ブロック間のばらつき。内側 64×64×64 の各マスについて 64 個の最外ブロックでの |値| の
        log2(最大/最小) を取り、その最大。対象は最大成分から 2^-20 以内のマス（1 件目と同じ定義）。値は仮数の全桁を整数で読み、比の log2 だけ 700 bit で計算。
        growth_dom は前の歩との比。
  spread_all, log2_spread_all, growth_all : 同じものを、最大成分から 2^-200 以内のマスまで広げて取ったもの。n_cells_dom, n_cells_all はマスの数。
  n_incomplete : 64 個の最外ブロックのうち一部にしか値が無い内側のマスの数（厳密な積なら 0）。
  w_bg, w_wave, w_other : 二乗和の割合。背景チャネル b ∈ {0,1} / 波のチャネル b ∈ {4,5} / その他の b
  wave_amp, wave_growth : 波のチャネルの二乗和の平方根 ÷ 状態全体の二乗和の平方根、その 1 歩の比
  wv_pr_outer, wv_pr_mid, wv_pr_all : 波のチャネルの参加率（外側 64 / 中段 64 / 4096 ブロック）
  bg_pr_outer, bg_pr_mid : 背景チャネルの参加率
20 歩ごと（blocks.tsv）: 波のチャネルの、中段ブロックごとの重み（外側で足したもの）の上位 16 個。
N = 64 との照合（n64_compare.tsv）: 論文 1 の同じ初期値の N = 64 走行（512 bit）の τ = 40, 100 の状態と、w_bg・w_wave・w_other・中段の参加率を比べる。
出力: runs/n512_O8x_paper1_eps010_uniform_product_case4_20261209/
"""
from __future__ import annotations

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
import run_n512_O8xH_local_wave_case2_20261209 as c2  # noqa: E402
import run_n512_O8xH_orthogonal_wave_case3_20261209 as c3  # noqa: E402

P1 = HERE.parent / "bigexp_v0_1" / "runs" / "paper1_s3_precision_v2" / "series_1B_strong_coupling"
X_FILE = P1 / "init_eps010.tri2"
OUT = HERE / "runs" / "n512_O8x_paper1_eps010_uniform_product_case4_20261209"
STEPS, KEEP_EVERY = c2.STEPS, c2.KEEP_EVERY


def make_init(path: pathlib.Path) -> int:
    x = []
    with open(X_FILE, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                assert not body or line.split()[1] == "DEC"
                continue
            p = line.split()
            if len(p) == 4:
                x.append((int(p[0]), int(p[1]), int(p[2]), p[3]))
    assert len(x) == 640, len(x)
    rows = []
    for (A, B, C), vA in anti.O8_DICT.items():
        for i, j, k, s in x:
            val = s if int(vA) > 0 else (s[1:] if s.startswith("-") else "-" + s)
            rows.append((64 * A + i, 64 * B + j, 64 * C + k, val))
    rows.sort()
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# TRI_BIGEXP_STATE_V1\nN 512\nPREC_BITS {c2.PREC}\nTAU 0\nE_DEC 0\nNZ {len(rows)}\nFORMAT DEC\n")
        for i, j, k, v in rows:
            f.write(f"{i} {j} {k} {v}\n")
    return len(rows)


def load_full(path: pathlib.Path) -> dict:
    """(i,j,k) -> (|仮数| の整数（全桁）, 2 の指数)。|値| = 整数 × 2^指数。"""
    out = {}
    with open(path, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                continue
            p = line.split()
            if len(p) < 5 or p[3] in ("0", "-0"):
                continue
            h = p[3].lstrip("-")
            assert h.startswith("0."), p[3]
            h = h[2:]
            if "@" in h:
                h, tail = h.split("@")
                assert int(tail) == 0
            m = int(h, 16)
            if m:
                out[(int(p[0]), int(p[1]), int(p[2]))] = (m, int(p[4]) - 4 * len(h))
    return out


def outer_spread(full: dict) -> dict:
    groups = {}
    for (i, j, k), (m, x) in full.items():
        groups.setdefault((i % 64, j % 64, k % 64), []).append((m, x))
    lg = {key: max(m.bit_length() + x for m, x in v) for key, v in groups.items()}
    gmax = max(lg.values())
    res = {"n_incomplete": sum(1 for v in groups.values() if len(v) != 64)}
    with mpmath.workprec(700):
        for name, thr in (("dom", -20), ("all", -200)):
            best, n = mpmath.mpf(0), 0
            for key, v in groups.items():
                if lg[key] - gmax < thr or len(v) != 64:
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


def channels(pt: dict) -> tuple:
    """pt: c2.load_int の整数の辞書。チャネルの重みと参加率。N = 64 の状態にも使える（そのときは外側が 1 ブロック）。"""
    tot2 = sum(v * v for v in pt.values())
    e2 = {"bg": 0, "wave": 0, "other": 0}
    eb = {"bg": {}, "wave": {}}
    for key, v in pt.items():
        b = key[1] % 8
        name = "bg" if b in (0, 1) else "wave" if b in (4, 5) else "other"
        e2[name] += v * v
        if name != "other":
            blk = c3.blk_of(key)
            eb[name][blk] = eb[name].get(blk, 0) + v * v
    res = {"w_" + n: c3.to_f(e, tot2) for n, e in e2.items()}
    res["wave_amp"] = math.sqrt(res["w_wave"])
    mid_w = {}
    for name in ("bg", "wave"):
        if e2[name] > 0:
            ef = {k: c3.to_f(e, e2[name]) for k, e in eb[name].items()}
            s = c3.spread(ef)
            if name == "wave":
                for (o, m), e in ef.items():
                    mid_w[m] = mid_w.get(m, 0.0) + e
        else:
            s = {"pr_outer": float("nan"), "pr_mid": float("nan"), "pr_all": float("nan")}
        pre = "wv_" if name == "wave" else "bg_"
        res[pre + "pr_outer"], res[pre + "pr_mid"], res[pre + "pr_all"] = s["pr_outer"], s["pr_mid"], s["pr_all"]
    return res, sorted(mid_w.items(), key=lambda kv: -kv[1])[:16]


COLS = ["spread_dom", "log2_spread_dom", "growth_dom", "n_cells_dom", "spread_all", "log2_spread_all", "growth_all", "n_cells_all", "n_incomplete",
        "w_bg", "w_wave", "w_other", "wave_amp", "wave_growth", "wv_pr_outer", "wv_pr_mid", "wv_pr_all", "bg_pr_outer", "bg_pr_mid"]


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init = OUT / "inits" / "init_O8x_paper1_eps010.tri2"
    nz0 = make_init(init)
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "x_file": str(X_FILE.relative_to(HERE.parent)), "x_file_sha256": anti.sha256(X_FILE), "init_sha256": anti.sha256(init),
               "init_nz": nz0, "prec_bits": c2.PREC, "steps": STEPS}
    t0 = time.time()
    summary["wall_sec_engine"] = c2.run_engine(init, OUT / "run_p512")
    print(f"engine done {summary['wall_sec_engine']}s", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(COLS) + "\n")
    bl = open(OUT / "blocks.tsv", "w", encoding="utf-8", newline="\n")
    bl.write("tau\trank\tmid\tfraction_of_wave_channel\n")
    prev = {}
    keep = {}
    for t in range(STEPS + 1):
        sp = OUT / "run_p512" / "states" / f"state_tau_{t:06d}.tri2"
        m = anti.analyze_snapshot_simple(sp)
        res = outer_spread(load_full(sp))
        ch, top = channels(c2.load_int(sp))
        res.update(ch)
        for name, src in (("growth_dom", "spread_dom"), ("growth_all", "spread_all"), ("wave_growth", "wave_amp")):
            res[name] = (res[src] / prev[src]) if prev.get(src) else float("nan")
            prev[src] = res[src]
        fr = m["inner_pair_fracs"]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t"
                 + "\t".join(f"{res[c]:.9e}" if isinstance(res[c], float) else str(res[c]) for c in COLS) + "\n")
        ps.flush()
        if t in (40, 100):
            keep[t] = (ch, m["mid_pr"])
        if t % KEEP_EVERY == 0:
            for r, (mm, fr_) in enumerate(top, 1):
                bl.write(f"{t}\t{r}\t{mm}\t{fr_:.9e}\n")
            bl.flush()
        if t % 10 == 0:
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} mid_pr={m['mid_pr']} "
                  + " ".join(f"{c}={res[c]:.4e}" if isinstance(res[c], float) else f"{c}={res[c]}" for c in COLS) + f" t={time.time() - t0:.0f}s", flush=True)
        if t % KEEP_EVERY != 0:
            sp.unlink()
    ps.close()
    bl.close()
    # N = 64（論文 1 の同じ初期値、512 bit）との照合
    with open(OUT / "n64_compare.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\tquantity\tn512_case4\tn64_paper1\tdifference\n")
        for t in (40, 100):
            s64 = P1 / "eps010_p512" / "states" / f"state_tau_{t:06d}.tri2"
            if not s64.exists():
                f.write(f"{t}\t(N=64 の状態ファイルなし)\t\t\t\n")
                continue
            ch64, _ = channels(c2.load_int(s64))
            ch512 = keep[t][0]
            for q in ("w_bg", "w_wave", "w_other", "wave_amp", "wv_pr_mid", "bg_pr_mid"):
                f.write(f"{t}\t{q}\t{ch512[q]:.12e}\t{ch64[q]:.12e}\t{ch512[q] - ch64[q]:.3e}\n")
    summary.update({"status": "completed", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
