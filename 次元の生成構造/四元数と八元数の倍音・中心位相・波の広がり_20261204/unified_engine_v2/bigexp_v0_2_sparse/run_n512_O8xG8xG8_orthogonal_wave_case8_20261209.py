#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: O8 ⊗ G8 ⊗ G8 に、論文 1 型（背景と直交する内側の型）の波を 1 ブロックに置く試験（8 件目、512 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。3 件目（O8 ⊗ H に同じ比の波、τ ≈ 51 で崩壊）の対照。
  - 背景: 6 件目と同じ O8 ⊗ G8 ⊗ G8（非ゼロ 4096 個）。
  - 波: 最外 (0,0,0) × 中段 (2,0,2) の内側 8 マス (p,q,r)（p,r ∈ {2,3}、q ∈ {0,1}）の値に 0.25 を掛けたものを、マス (p,q+4,r) に足す。
        10 進で厳密（丸めなしを確かめる）。初期値ファイルに 8 行が増える（4096 → 4104）。
        そのブロックの中で、波の二乗和の平方根 ÷ 背景の二乗和の平方根 = 0.25（3 件目と同じ比）。
  - エンジン（無改変）で 512 bit、100 歩、10 スレッド。乱れなし（基準）と波ありを順に走らせる。エンジン 1 本が 110 秒を超えたら止めて報告する。
  - 読出しだけの割り算（申告）: 重みの比、参加率、64 ブロックの平均を取ること。全桁の整数で計算する。
毎歩の記録（per_step.tsv、波ありの状態）:
  nz, dom_nz, outer_pr, mid_pr, pair01..pair67 : 1〜7 件目と同じ指標（pair は内側の a,c の対）
  w_bg, w_wave, w_other : 内側の q ∈ {0,1} / q ∈ {4,5} / その他の q の重み
  bg_pr_outer, bg_pr_mid : 背景チャネル（内側 q ∈ {0,1}）の成分だけの、最外 64・中段のブロックでの参加率
  log2_dB_bg, dB_bg_growth, dB_bg_pr_outer, dB_bg_origin : 背景チャネルの成分から取った最外で非一様な成分 ΔB_bg
        （7 件目と同じ作り方: その歩のブロックの符号でそろえて 64 ブロックの平均を引く。大きさは状態全体の二乗和の平方根に対する比の log2）
  wave_amp, log2_wave_amp, wave_growth : 波のチャネルの二乗和の平方根 ÷ 状態全体の二乗和の平方根
  wv_pr_outer, wv_pr_mid, wv_pr_all, wv_origin : 波のチャネルの参加率（最外 64 / 中段 / 最外×中段）と、最外 (0,0,0) の割合
  n_wave_cells : 波のチャネルの非ゼロのマスの数
毎歩・最外ブロックごと（outer_blocks.tsv）: 波のチャネルの二乗和の割合（波のチャネルの中で）と、ΔB_bg の二乗和の割合。
出力: runs/n512_O8xG8xG8_orthogonal_wave_case8_20261209/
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
import run_n512_O8xH_local_wave_case2_20261209 as c2  # noqa: E402
import run_n512_O8xH_orthogonal_wave_case3_20261209 as c3  # noqa: E402
import run_n512_O8xG8xG8_baseline_case6_20261209 as c6  # noqa: E402

OUT = HERE / "runs" / "n512_O8xG8xG8_orthogonal_wave_case8_20261209"
STEPS, KEEP_EVERY, PREC, THREADS, LIMIT_SEC = 100, 20, 512, 10, 110
RATIO = decimal.Decimal("0.25")
MID = (2, 0, 2)
Z = (0, 0, 0)


def make_wave_init(src: pathlib.Path, dst: pathlib.Path) -> list:
    decimal.getcontext().prec = 900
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
            if max(i, j, k) < 64 and (i // 8, j // 8, k // 8) == MID:
                assert j % 8 in (0, 1)
                added.append((i, j + 4, k, p[3], format(decimal.Decimal(p[3]) * RATIO, "f")))
    assert not decimal.getcontext().flags[decimal.Inexact], "積が丸められた"
    assert len(added) == 8, len(added)
    have = {r[:3] for r in rows}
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


def run_engine(init: pathlib.Path, od: pathlib.Path) -> tuple:
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(c2.ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(STEPS), "--threads", str(THREADS),
           "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(od / "stdout.txt", "w", encoding="utf-8") as so, open(od / "stderr.txt", "w", encoding="utf-8") as se:
        try:
            rc = subprocess.run(cmd, stdout=so, stderr=se, timeout=LIMIT_SEC).returncode
        except subprocess.TimeoutExpired:
            rc = "timeout"
    return round(time.time() - t0, 1), rc


def block_signs(bg: dict) -> dict:
    bsign = {}
    for (i, j, k), v in bg.items():
        v0 = bg.get((i % 64, j % 64, k % 64))
        if v0 is None:
            continue
        s = (1 if v > 0 else -1) * (1 if v0 > 0 else -1)
        o = (i // 64, j // 64, k // 64)
        assert bsign.setdefault(o, s) == s, (o, i, j, k)
    assert len(bsign) == 64, len(bsign)
    return bsign


def analyze(pt: dict, bsign: dict) -> tuple:
    tot = sum(v * v for v in pt.values())
    ntot = math.isqrt(tot)
    ch = {"bg": {}, "wave": {}, "other": {}}
    for key, v in pt.items():
        q = key[1] % 8
        ch["bg" if q in (0, 1) else "wave" if q in (4, 5) else "other"][key] = v
    e2 = {n: sum(v * v for v in d.values()) for n, d in ch.items()}
    res = {"w_" + n: c3.to_f(e, tot) for n, e in e2.items()}
    # 背景チャネルの参加率
    eb = {}
    for key, v in ch["bg"].items():
        b = c3.blk_of(key)
        eb[b] = eb.get(b, 0) + v * v
    sb = c3.spread({k: c3.to_f(e, e2["bg"]) for k, e in eb.items()})
    res["bg_pr_outer"], res["bg_pr_mid"] = sb["pr_outer"], sb["pr_mid"]
    # ΔB_bg: 背景チャネルの成分を、ブロックの符号でそろえて 64 ブロックの平均を引く（値の無いブロックは 0 として数える）
    groups = {}
    for (i, j, k), v in ch["bg"].items():
        o = (i // 64, j // 64, k // 64)
        if o in bsign:
            groups.setdefault((i % 64, j % 64, k % 64), {})[o] = v * bsign[o]
    e_outer = {o: 0 for o in bsign}
    for d in groups.values():
        ssum = sum(d.values())
        for o in bsign:
            e_outer[o] += (64 * d.get(o, 0) - ssum) ** 2
    et = sum(e_outer.values())
    off = sum(v * v for (i, j, k), v in ch["bg"].items() if (i // 64, j // 64, k // 64) not in bsign)
    res["bg_off_o8_blocks"] = c3.to_f(off, tot)
    if et:
        res["log2_dB_bg"] = c6.log2_int_sqrt(et, ntot) - 6.0
        dbf = {o: c3.to_f(e, et) for o, e in e_outer.items()}
        res["dB_bg_pr_outer"], res["dB_bg_origin"] = c2.pr(list(dbf.values())), dbf[Z]
    else:
        res["log2_dB_bg"], res["dB_bg_pr_outer"], res["dB_bg_origin"], dbf = float("nan"), float("nan"), float("nan"), {}
    # 波のチャネル
    res["wave_amp"] = math.sqrt(res["w_wave"])
    res["log2_wave_amp"] = c6.log2_int_sqrt(e2["wave"], ntot) if e2["wave"] else float("nan")
    res["n_wave_cells"] = len(ch["wave"])
    ew, ewo = {}, {}
    for key, v in ch["wave"].items():
        b = c3.blk_of(key)
        ew[b] = ew.get(b, 0) + v * v
        ewo[b[0]] = ewo.get(b[0], 0) + v * v
    if e2["wave"]:
        sw = c3.spread({k: c3.to_f(e, e2["wave"]) for k, e in ew.items()})
        wof = {o: c3.to_f(e, e2["wave"]) for o, e in ewo.items()}
        res.update({"wv_pr_outer": sw["pr_outer"], "wv_pr_mid": sw["pr_mid"], "wv_pr_all": sw["pr_all"], "wv_origin": wof.get(Z, 0.0)})
    else:
        wof = {}
        res.update({"wv_pr_outer": float("nan"), "wv_pr_mid": float("nan"), "wv_pr_all": float("nan"), "wv_origin": float("nan")})
    return res, wof, dbf


COLS = ["w_bg", "w_wave", "w_other", "bg_pr_outer", "bg_pr_mid", "bg_off_o8_blocks", "log2_dB_bg", "dB_bg_growth", "dB_bg_pr_outer", "dB_bg_origin",
        "wave_amp", "log2_wave_amp", "wave_growth", "wv_pr_outer", "wv_pr_mid", "wv_pr_all", "wv_origin", "n_wave_cells"]


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    init_bg = OUT / "inits" / "init_O8xG8xG8.tri2"
    init_pt = OUT / "inits" / "init_O8xG8xG8_orthwave_ratio2m2.tri2"
    nz0, _ = c6.make_init(init_bg)
    added = make_wave_init(init_bg, init_pt)
    with open(OUT / "added_cells.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("i\tj\tk\tbackground_value_at_(i,j-4,k)\tadded_value\n")
        for c in added:
            f.write("\t".join(str(x) for x in c) + "\n")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "init_bg_sha256": anti.sha256(init_bg), "init_pt_sha256": anti.sha256(init_pt), "init_nz_bg": nz0, "init_nz_wave": nz0 + len(added),
               "prec_bits": PREC, "steps": STEPS, "block_ratio": str(RATIO), "outer": [0, 0, 0], "mid": list(MID)}
    t0 = time.time()
    summary["wall_sec_bg"], rc1 = run_engine(init_bg, OUT / "bg_p512")
    summary["wall_sec_wave"], rc2 = run_engine(init_pt, OUT / "wave_p512")
    summary["engine_rc"] = [rc1, rc2]
    print(f"engines done bg {summary['wall_sec_bg']}s rc={rc1} wave {summary['wall_sec_wave']}s rc={rc2}", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(COLS) + "\n")
    ob = open(OUT / "outer_blocks.tsv", "w", encoding="utf-8", newline="\n")
    ob.write("tau\touter\twave_channel_fraction\tdB_bg_fraction\n")
    prev = {}
    last = -1
    for t in range(STEPS + 1):
        sb = OUT / "bg_p512" / "states" / f"state_tau_{t:06d}.tri2"
        sp = OUT / "wave_p512" / "states" / f"state_tau_{t:06d}.tri2"
        if not (sb.exists() and sp.exists()):
            break
        m = anti.analyze_snapshot_simple(sp)
        bsign = block_signs(c6.load_signed(sb))
        res, wof, dbf = analyze(c6.load_signed(sp), bsign)
        for name, src in (("dB_bg_growth", "log2_dB_bg"), ("wave_growth", "log2_wave_amp")):
            ok = prev.get(src) is not None and not math.isnan(res[src])
            res[name] = 2.0 ** (res[src] - prev[src]) if ok else float("nan")
            prev[src] = None if math.isnan(res[src]) else res[src]
        fr = m["inner_pair_fracs"]
        ps.write(f"{t}\t{m['nz']}\t{m['dom_nz']}\t{m['outer_pr']}\t{m['mid_pr']}\t{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\t"
                 + "\t".join(f"{res[c]:.9e}" if isinstance(res[c], float) else str(res[c]) for c in COLS) + "\n")
        ps.flush()
        for o in sorted(bsign):
            ob.write(f"{t}\t{o}\t{wof.get(o, 0.0):.9e}\t{dbf.get(o, 0.0):.9e}\n")
        if t % 10 == 0:
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} mid_pr={m['mid_pr']} "
                  + " ".join(f"{c}={res[c]:.4e}" if isinstance(res[c], float) else f"{c}={res[c]}" for c in COLS) + f" t={time.time() - t0:.0f}s", flush=True)
        if t % KEEP_EVERY != 0:
            sb.unlink()
            sp.unlink()
        last = t
    ps.close()
    ob.close()
    summary.update({"status": "completed" if last == STEPS else f"stopped_last_tau{last}", "wall_sec": round(time.time() - t0, 1)})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"DONE status={summary['status']} wall={summary['wall_sec']}s", flush=True)


if __name__ == "__main__":
    main()
