#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: O8 ⊗ G8 ⊗ G8 に、論文 1 と同じ H4 の 16 ブロックへ直交する型の波を置く試験（9 件目、512 bit、τ = 0→100）（2026-12-09）。

設計: 主任代行（Web の Gemini 4 Neon、チャット「2件目の実験指示」）。実行: Claude Code（助手）。
  - 背景: 6 件目と同じ O8 ⊗ G8 ⊗ G8（非ゼロ 4096 個）。
  - 波: 最外 (A,B,C) が H4 の 16 ブロック（A,B,C ∈ {0,1,2,3} で O8 が非ゼロの位置）、中段 (2,0,2) の内側 8 マス (p,q,r) の値に 0.25 を掛けたものを、
        マス (p,q+4,r) に足す（計 128 マス、非ゼロ 4096 → 4224）。符号は背景と同じ（背景の値 × 0.25）。10 進で厳密。
        中段を 1 マスに限るので、積の形には分かれない（N = 64 の写しにはならない）。
  - 論文 1 の波の符号の確認: init_eps010.tri2 の波（b ∈ {4,5}）と背景（b ∈ {0,1}）の比をブロックごとに出して paper1_wave_sign_check.tsv に保存する。
  - エンジン（無改変）で 512 bit、100 歩、10 スレッド。乱れなし（基準）と波ありを順に走らせる。
  - 読出しだけの割り算（申告）: 重みの比、参加率、64 ブロックの平均、状態全体の二乗和の平方根で割ること。
毎歩の記録（per_step.tsv）: 8 件目と同じ列（run_n512_O8xG8xG8_orthogonal_wave_case8_20261209.analyze）に加えて
  dB_bg_h4      : ΔB_bg の二乗和のうち、H4 の 16 ブロックにある割合
  wv_B0..wv_B7  : 波のチャネルの二乗和の、最外の第 2 添字 B ごとの割合
  qre_B, qim_B, qabs_B (B = 0..3) : 論文 1 の q_B に当たる量。定義:
        ref_B  = 初期値の波（足した 128 マス）のうち最外の第 2 添字が B の 32 マスを、二乗和の平方根 1 にそろえたもの（固定、τ によらない）。
        Jref_B = ref_B の内側の第 1 添字 p ∈ {2,3} に J = [[0,1],[-1,0]] を掛けたもの（論文 1 の inner_rot90 と同じ: 出力[p=2] = 入力[p=3]、出力[p=3] = −入力[p=2]）。
        W(τ)   = 波のチャネルの成分 ÷ 状態全体の二乗和の平方根。
        qre_B = <ref_B, W>、qim_B = <Jref_B, W>、qabs_B = sqrt(qre² + qim²)。
        注意: 最外の符号は毎歩 O8 ↔ Õ8 で入れ替わる（B = 0 のブロックの符号が奇数歩で反転）。ref_B は固定なので、その反転は qre・qim の符号にそのまま出る。
        qsre_B, qsim_B はブロックの符号（その歩の基準の状態から取る）を W に掛けてから同じ射影を取ったもの（初期のブロックの符号を基準にそろえる）。
  cov_B (B = 0..3) : スライス B の波のうち、ref_B と Jref_B の張る 2 次元に入っている割合（qabs_B² ÷ スライス B の波の二乗和（全体比））
出力: runs/n512_O8xG8xG8_h4_slices_wave_case9_20261209/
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
import run_n512_O8xH_orthogonal_wave_case3_20261209 as c3  # noqa: E402
import run_n512_O8x_paper1_eps010_uniform_product_case4_20261209 as c4  # noqa: E402
import run_n512_O8xG8xG8_baseline_case6_20261209 as c6  # noqa: E402
import run_n512_O8xG8xG8_orthogonal_wave_case8_20261209 as c8  # noqa: E402

OUT = HERE / "runs" / "n512_O8xG8xG8_h4_slices_wave_case9_20261209"
STEPS, KEEP_EVERY = 100, 20
RATIO = decimal.Decimal("0.25")
MID = (2, 0, 2)
H4 = sorted(k for k in anti.O8_DICT if max(k) <= 3)


def paper1_sign_check(path: pathlib.Path) -> bool:
    rows = {}
    with open(c4.X_FILE, "r", encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if len(p) == 4 and p[0].isdigit():
                rows[(int(p[0]), int(p[1]), int(p[2]))] = decimal.Decimal(p[3])
    ratios = {}
    for (i, j, k), v in rows.items():
        if j % 8 in (4, 5):
            ratios.setdefault((i // 8, j // 8, k // 8), set()).add(str((v / rows[(i, j - 4, k)]).quantize(decimal.Decimal("0.0000000001"))))
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("block_of_paper1_N64\twave_over_background_ratios\n")
        for k in sorted(ratios):
            f.write(f"{k}\t{sorted(ratios[k])}\n")
    return len(ratios) == 16 and all(len(v) == 1 and not next(iter(v)).startswith("-") for v in ratios.values())


def make_wave_init(src: pathlib.Path, dst: pathlib.Path) -> list:
    decimal.getcontext().prec = 900
    decimal.getcontext().clear_flags()
    head, rows, added = [], [], []
    h4 = set(H4)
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
            if (i // 64, j // 64, k // 64) in h4 and ((i % 64) // 8, (j % 64) // 8, (k % 64) // 8) == MID:
                assert j % 8 in (0, 1)
                added.append((i, j + 4, k, p[3], format(decimal.Decimal(p[3]) * RATIO, "f")))
    assert not decimal.getcontext().flags[decimal.Inexact], "積が丸められた"
    assert len(added) == 128, len(added)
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


def build_refs(added: list) -> tuple:
    """ref_B, Jref_B を (i,j,k) -> 倍精度 の辞書で返す。初期のブロックの符号（O8）も返す。"""
    ref, jref = {}, {}
    for B in range(4):
        cells = {(i, j, k): float(decimal.Decimal(s)) for i, j, k, _, s in added if j // 64 == B}
        assert len(cells) == 32, len(cells)
        n = math.sqrt(sum(v * v for v in cells.values()))
        r = {key: v / n for key, v in cells.items()}
        jr = {}
        for (i, j, k), v in r.items():
            p = i % 8
            base_i = i - p
            if p == 3:   # 出力[p=2] = 入力[p=3]
                jr[(base_i + 2, j, k)] = v
            else:        # 出力[p=3] = −入力[p=2]
                jr[(base_i + 3, j, k)] = -v
        ref[B], jref[B] = r, jr
    return ref, jref


def slice_readout(pt: dict, bsign: dict, ref: dict, jref: dict) -> dict:
    tot = sum(v * v for v in pt.values())
    ntot = math.isqrt(tot)
    w = {key: c3.to_f(v, ntot) for key, v in pt.items() if key[1] % 8 in (4, 5)}
    ew = sum(v * v for v in w.values())
    res = {}
    eB = [0.0] * 8
    for (i, j, k), v in w.items():
        eB[j // 64] += v * v
    for B in range(8):
        res[f"wv_B{B}"] = (eB[B] / ew) if ew > 0 else float("nan")
    for B in range(4):
        re = sum(v * w.get(key, 0.0) for key, v in ref[B].items())
        im = sum(v * w.get(key, 0.0) for key, v in jref[B].items())
        # ブロックの符号をそろえた版: 初期（τ = 0）の O8 の符号 × その歩のブロックの符号
        sre = sum(v * w.get(key, 0.0) * bsign[(key[0] // 64, key[1] // 64, key[2] // 64)] * int(anti.O8_DICT[(key[0] // 64, key[1] // 64, key[2] // 64)])
                  for key, v in ref[B].items())
        sim = sum(v * w.get(key, 0.0) * bsign[(key[0] // 64, key[1] // 64, key[2] // 64)] * int(anti.O8_DICT[(key[0] // 64, key[1] // 64, key[2] // 64)])
                  for key, v in jref[B].items())
        res[f"qre_{B}"], res[f"qim_{B}"], res[f"qabs_{B}"] = re, im, math.hypot(re, im)
        res[f"qsre_{B}"], res[f"qsim_{B}"] = sre, sim
        res[f"cov_{B}"] = ((re * re + im * im) / eB[B]) if eB[B] > 0 else float("nan")
    return res


EXTRA = ["dB_bg_h4"] + [f"wv_B{B}" for B in range(8)] + [f"{n}_{B}" for B in range(4) for n in ("qre", "qim", "qabs", "qsre", "qsim", "cov")]
COLS = c8.COLS + EXTRA


def main() -> None:
    (OUT / "inits").mkdir(parents=True, exist_ok=True)
    same_sign = paper1_sign_check(OUT / "paper1_wave_sign_check.tsv")
    assert same_sign, "論文 1 の波の符号が背景と同じでない。主任に報告する。"
    init_bg = OUT / "inits" / "init_O8xG8xG8.tri2"
    init_pt = OUT / "inits" / "init_O8xG8xG8_h4wave_ratio2m2.tri2"
    nz0, _ = c6.make_init(init_bg)
    added = make_wave_init(init_bg, init_pt)
    with open(OUT / "added_cells.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("i\tj\tk\tbackground_value_at_(i,j-4,k)\tadded_value\n")
        for c in added:
            f.write("\t".join(str(x) for x in c) + "\n")
    ref, jref = build_refs(added)
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(c2.ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)),
               "init_bg_sha256": anti.sha256(init_bg), "init_pt_sha256": anti.sha256(init_pt), "init_nz_bg": nz0, "init_nz_wave": nz0 + len(added),
               "prec_bits": c8.PREC, "steps": STEPS, "block_ratio": str(RATIO), "outer_blocks": [list(k) for k in H4], "mid": list(MID),
               "paper1_wave_same_sign_as_background": same_sign}
    t0 = time.time()
    summary["wall_sec_bg"], rc1 = c8.run_engine(init_bg, OUT / "bg_p512")
    summary["wall_sec_wave"], rc2 = c8.run_engine(init_pt, OUT / "wave_p512")
    summary["engine_rc"] = [rc1, rc2]
    print(f"engines done bg {summary['wall_sec_bg']}s rc={rc1} wave {summary['wall_sec_wave']}s rc={rc2}", flush=True)
    ps = open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\t" + "\t".join(COLS) + "\n")
    ob = open(OUT / "outer_blocks.tsv", "w", encoding="utf-8", newline="\n")
    ob.write("tau\touter\twave_channel_fraction\tdB_bg_fraction\n")
    prev = {}
    last = -1
    h4 = set(H4)
    for t in range(STEPS + 1):
        sb = OUT / "bg_p512" / "states" / f"state_tau_{t:06d}.tri2"
        sp = OUT / "wave_p512" / "states" / f"state_tau_{t:06d}.tri2"
        if not (sb.exists() and sp.exists()):
            break
        m = anti.analyze_snapshot_simple(sp)
        bsign = c8.block_signs(c6.load_signed(sb))
        pt = c6.load_signed(sp)
        res, wof, dbf = c8.analyze(pt, bsign)
        res["dB_bg_h4"] = sum(v for o, v in dbf.items() if o in h4) if dbf else float("nan")
        res.update(slice_readout(pt, bsign, ref, jref))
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
            keys = ["w_wave", "bg_pr_outer", "log2_dB_bg", "dB_bg_growth", "dB_bg_pr_outer", "dB_bg_h4", "log2_wave_amp", "wave_growth", "wv_pr_outer",
                    "wv_B0", "wv_B1", "wv_B2", "wv_B3", "qabs_0", "qabs_1", "qabs_2", "qabs_3", "cov_0", "cov_1"]
            print(f"[tau={t}] nz={m['nz']} dom={m['dom_nz']} out_pr={m['outer_pr']} " + " ".join(f"{c}={res[c]:.4e}" for c in keys)
                  + f" n_wave={res['n_wave_cells']} other={res['w_other']:.1e} t={time.time() - t0:.0f}s", flush=True)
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
