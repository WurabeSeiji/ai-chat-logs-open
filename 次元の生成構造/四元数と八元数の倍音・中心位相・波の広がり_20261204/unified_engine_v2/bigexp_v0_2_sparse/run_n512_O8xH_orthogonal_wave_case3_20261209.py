#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の作り込んだ背景 O8 ⊗ H に、論文 1 型（背景と直交する内側の型）の波を 1 ブロックに置く試験（3 件目、512 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - 背景: 1・2 件目と同じ O8 ⊗ H（非ゼロ 32768 個、内側は a,c ∈ {2,3}、b ∈ {0,1} の 8 マス）。
  - 波: 外側 (0,0,0) × 中段 (0,0,0) のブロックの背景の 8 マス (a,b,c) の値に 2^-2 = 0.25 を掛けたものを、マス (a,b+4,c) に足す。
        論文 1 の波（同じ 8 マスの値を b → b+4 にずらしたもの）と同じ内側の型。0.25 倍は 10 進で厳密（decimal、丸めなしを確かめる）。
        初期値ファイルには 8 行が増える（32768 → 32776）。ブロックの中で、波の二乗和の平方根 ÷ 背景の二乗和の平方根 = 0.25。
        論文 1 との違い: 論文 1 は波を外側 16 ブロック（H4）に広げて置いた。ここでは N = 512 の 4096 ブロック中 1 ブロックだけに置く。
  - エンジン（無改変）で 512 bit、100 歩、10 スレッド。乱れなし（基準）と波ありを順に、毎歩の状態を出して走らせる。
  - 読出しだけの割り算（申告）: 重みの比、参加率、差を読むときの「二乗和の平方根でそろえる」。状態ファイルには触らない。
        値は整数で読む（仮数の上位 256 bit、その状態の最大から 2^-300 未満のマスは落とす）。
毎歩の記録（per_step.tsv）:
  nz, dom_nz, outer_pr, mid_pr, pair01..pair67 : 波ありの状態全体（1・2 件目と同じ指標。pair は a,c の対の重み）
  w_bg, w_wave, w_other   : 二乗和の割合。背景チャネル b ∈ {0,1} / 波のチャネル b ∈ {4,5} / その他の b
  bg_pr_outer, bg_pr_mid  : 背景チャネルの成分だけの、外側 64・中段 64 ブロックでの参加率
  bg_diff, bg_growth      : 背景チャネルの成分（自分の二乗和の平方根でそろえる）と無摂動基準（同じくそろえる）の差の大きさ、その 1 歩の比
  bgd_pr_all, bgd_origin, bgd_outer_only, bgd_mid_only, bgd_both : その差の 4096 ブロックでの参加率と 4 区分
  wave_amp, wave_growth   : 波のチャネルの二乗和の平方根 ÷ 状態全体の二乗和の平方根、その 1 歩の比
  wv_pr_outer, wv_pr_mid, wv_pr_all, wv_origin, wv_outer_only, wv_mid_only, wv_both : 波のチャネルの参加率と 4 区分
20 歩ごと（blocks.tsv）: 波のチャネルと状態全体について、二乗和の大きいブロックの上位 8 個。
出力: runs/n512_O8xH_orthogonal_wave_case3_20261209/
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
import run_n512_built_background_O8xH_baseline_20261209 as base  # noqa: E402
import run_n512_O8xH_local_wave_case2_20261209 as c2  # noqa: E402

OUT = HERE / "runs" / "n512_O8xH_orthogonal_wave_case3_20261209"
STEPS, KEEP_EVERY = c2.STEPS, c2.KEEP_EVERY
RATIO = decimal.Decimal("0.25")
Q = c2.QBITS
Z = (0, 0, 0)


def make_wave_init(src: pathlib.Path, dst: pathlib.Path) -> list:
    decimal.getcontext().prec = 600
    decimal.getcontext().clear_flags()
    head, rows, added = [], [], []
    with open(src, "r", encoding="utf-8") as f:
        body = False
        for line in f:
            if not body:
                body = line.startswith("FORMAT")
                head.append(line)
                continue
            p = line.split()
            i, j, k = int(p[0]), int(p[1]), int(p[2])
            rows.append((i, j, k, p[3]))
            if i < 8 and j < 8 and k < 8:
                assert i in (2, 3) and j in (0, 1) and k in (2, 3), (i, j, k)
                s = format(decimal.Decimal(p[3]) * RATIO, "f")
                added.append((i, j + 4, k, p[3], s))
    assert not decimal.getcontext().flags[decimal.Inexact], "積が丸められた"
    assert len(added) == 8, len(added)
    have = {(i, j, k) for i, j, k, _ in rows}
    for i, j, k, _, s in added:
        assert (i, j, k) not in have
        rows.append((i, j, k, s))
    rows.sort(key=lambda r: r[:3])
    with open(dst, "w", encoding="utf-8", newline="\n") as g:
        for line in head:
            g.write(f"NZ {len(rows)}\n" if line.startswith("NZ ") else line)
        for i, j, k, v in rows:
            g.write(f"{i} {j} {k} {v}\n")
    return added


def blk_of(key):
    i, j, k = key
    return ((i // 64, j // 64, k // 64), ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8))


def spread(e_blk: dict) -> dict:
    """e_blk: ブロック -> 二乗和（倍精度、合計で割る前でよい）。参加率と 4 区分。"""
    tot = sum(e_blk.values())
    if not tot > 0:
        return {k: float("nan") for k in ("pr_outer", "pr_mid", "pr_all", "origin", "outer_only", "mid_only", "both")}
    eo, em = {}, {}
    f = {"origin": 0.0, "outer_only": 0.0, "mid_only": 0.0, "both": 0.0}
    for (o, m), e in e_blk.items():
        eo[o] = eo.get(o, 0.0) + e
        em[m] = em.get(m, 0.0) + e
        f["origin" if (o == Z and m == Z) else "outer_only" if m == Z else "mid_only" if o == Z else "both"] += e
    r = {"pr_outer": c2.pr(list(eo.values())), "pr_mid": c2.pr(list(em.values())), "pr_all": c2.pr(list(e_blk.values()))}
    r.update({k: v / tot for k, v in f.items()})
    return r


def to_f(num: int, den: int) -> float:
    return math.ldexp(float((num << Q) // den), -Q) if num >= 0 else -math.ldexp(float(((-num) << Q) // den), -Q)


def metrics(bg: dict, pt: dict) -> tuple:
    tot2 = sum(v * v for v in pt.values())
    ch = {"bg": {}, "wave": {}, "other": {}}
    for key, v in pt.items():
        b = key[1] % 8
        ch["bg" if b in (0, 1) else "wave" if b in (4, 5) else "other"][key] = v
    e2 = {name: sum(v * v for v in d.values()) for name, d in ch.items()}
    res = {"w_" + name: to_f(e, tot2) for name, e in e2.items()}
    # 背景チャネル: 参加率と、無摂動基準との差
    eb = {}
    for key, v in ch["bg"].items():
        eb[blk_of(key)] = eb.get(blk_of(key), 0) + v * v
    sb = spread({k: to_f(e, e2["bg"]) for k, e in eb.items()})
    res["bg_pr_outer"], res["bg_pr_mid"] = sb["pr_outer"], sb["pr_mid"]
    nb = math.isqrt(sum(v * v for v in bg.values()))
    np_ = math.isqrt(e2["bg"])
    ed = {}
    for key in set(bg) | set(ch["bg"]):
        d = to_f(ch["bg"].get(key, 0) * nb - bg.get(key, 0) * np_, nb * np_)
        ed[blk_of(key)] = ed.get(blk_of(key), 0.0) + d * d
    res["bg_diff"] = math.sqrt(sum(ed.values()))
    sd = spread(ed)
    res.update({"bgd_pr_all": sd["pr_all"], "bgd_origin": sd["origin"], "bgd_outer_only": sd["outer_only"],
                "bgd_mid_only": sd["mid_only"], "bgd_both": sd["both"]})
    # 波のチャネル
    res["wave_amp"] = math.sqrt(res["w_wave"])
    ew = {}
    for key, v in ch["wave"].items():
        ew[blk_of(key)] = ew.get(blk_of(key), 0) + v * v
    ewf = {k: to_f(e, e2["wave"]) for k, e in ew.items()} if e2["wave"] > 0 else {}
    sw = spread(ewf)
    res.update({"wv_" + k: v for k, v in sw.items()})
    # 上位ブロック
    ea = {}
    for key, v in pt.items():
        ea[blk_of(key)] = ea.get(blk_of(key), 0) + v * v
    top_w = sorted(ewf.items(), key=lambda kv: -kv[1])[:8]
    top_a = sorted(((k, to_f(e, tot2)) for k, e in ea.items()), key=lambda kv: -kv[1])[:8]
    return res, top_w, top_a


COLS = ["w_bg", "w_wave", "w_other", "bg_pr_outer", "bg_pr_mid", "bg_diff", "bg_growth", "bgd_pr_all", "bgd_origin", "bgd_outer_only",
        "bgd_mid_only", "bgd_both", "wave_amp", "wave_growth", "wv_pr_outer", "wv_pr_mid", "wv_pr_all", "wv_origin", "wv_outer_only",
        "wv_mid_only", "wv_both"]


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init_bg = OUT / "inits" / "init_O8xH.tri2"
    init_pt = OUT / "inits" / "init_O8xH_orthwave_ratio2m2.tri2"
    nz0 = base.make_init(init_bg)
    added = make_wave_init(init_bg, init_pt)
    with open(OUT / "added_cells.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("i\tj\tk\tbackground_value_at_(i,j-4,k)\tadded_value\n")
        for c in added:
            f.write("\t".join(str(x) for x in c) + "\n")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "h_file_sha256": anti.sha256(base.H_FILE), "init_bg_sha256": anti.sha256(init_bg), "init_pt_sha256": anti.sha256(init_pt),
               "init_nz_bg": nz0, "init_nz_wave": nz0 + len(added), "prec_bits": c2.PREC, "steps": STEPS, "block_ratio": str(RATIO),
               "readout": {"mant_bits": c2.MBITS, "cut_log2": -c2.CUT, "normalization": "readout only"}}
    t0 = time.time()
    summary["wall_sec_bg"] = c2.run_engine(init_bg, OUT / "bg_p512")
    print(f"bg done {summary['wall_sec_bg']}s", flush=True)
    summary["wall_sec_wave"] = c2.run_engine(init_pt, OUT / "wave_p512")
    print(f"wave done {summary['wall_sec_wave']}s", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(COLS) + "\n")
    bl = open(OUT / "blocks.tsv", "w", encoding="utf-8", newline="\n")
    bl.write("tau\twhat\trank\touter\tmid\tfraction\n")
    prev_d = prev_w = None
    for t in range(STEPS + 1):
        sb = OUT / "bg_p512" / "states" / f"state_tau_{t:06d}.tri2"
        sp = OUT / "wave_p512" / "states" / f"state_tau_{t:06d}.tri2"
        m = anti.analyze_snapshot_simple(sp)
        res, top_w, top_a = metrics(c2.load_int(sb), c2.load_int(sp))
        res["bg_growth"] = (res["bg_diff"] / prev_d) if prev_d else float("nan")
        res["wave_growth"] = (res["wave_amp"] / prev_w) if prev_w else float("nan")
        prev_d, prev_w = res["bg_diff"], res["wave_amp"]
        fr = m["inner_pair_fracs"]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t"
                 + "\t".join(f"{res[c]:.9e}" for c in COLS) + "\n")
        ps.flush()
        if t % KEEP_EVERY == 0:
            for what, top in (("wave_channel", top_w), ("whole_state", top_a)):
                for r, ((o, mm), fr_) in enumerate(top, 1):
                    bl.write(f"{t}\t{what}\t{r}\t{o}\t{mm}\t{fr_:.9e}\n")
            bl.flush()
        if t % 10 == 0:
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} mid_pr={m['mid_pr']} "
                  + " ".join(f"{c}={res[c]:.4e}" for c in COLS) + f" t={time.time() - t0:.0f}s", flush=True)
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
