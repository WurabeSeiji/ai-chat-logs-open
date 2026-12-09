#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の延長走行（τ = 100 → 150）で、重みがどのブロックに落ち着いたかを読む（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (c-2)」の問い:
  外側・中間は (0,0,0) の 1 点に潰れるのか、8 マス (0,0,0)+(x,0,x) で止まるのか。内側の ℂ³ は生き残るのか。

入力: runs/n512_c3window_uniform_defect_tau100_20261209/B1_p256/states/state_tau_000100.tri2 と
      同 resume_100_150/B1_p256_resume/states/ の τ = 110,...,150。
読むもの（各 τ、|T| の log2 は analyze_n512_c3window_nonuniformity_20261209.log2_abs と同じ読み方）:
  - 外側のマス (A1,A2,A3)・中間のマス (P1,P2,P3) ごとの二乗和の割合（全成分）。上位 10 と参加率。
  - 外側×中間のブロック（4096 個）ごとの二乗和の割合。上位 12、参加率、
    主成分（最大から 20 以内）を持つブロックの個数、その外側マス・中間マスの種類の数。
  - 外側・中間のマスを型に分けた割合: A0 = (0,0,0)、B1 = (0,m,m)、B2 = (m,0,m)、B3 = (m,m,0)、Phi = 残り。
  - 内側: 主成分の個数、主成分が乗る内側のマスの種類の数、pureC の最大 de、色の組ごとの二乗和の割合。
出力: runs/n512_c3window_uniform_defect_tau100_20261209/resume_100_150/blocks/
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_n512_c3window_nonuniformity_20261209 as an  # noqa: E402

RUN = an.RUN
OUT = RUN / "resume_100_150" / "blocks"
FILES = {100: RUN / "B1_p256" / "states" / "state_tau_000100.tri2"}
for _t in (110, 120, 130, 140, 150):
    FILES[_t] = RUN / "resume_100_150" / "B1_p256_resume" / "states" / f"state_tau_{_t:06d}.tri2"


def typ(c):
    a, b, d = c
    if c == (0, 0, 0):
        return "A0"
    if a == 0:
        return "B1"
    if b == 0:
        return "B2"
    if d == 0:
        return "B3"
    return "Phi"


def pr(w):
    s1, s2 = w.sum(), (w * w).sum()
    return float(s1 * s1 / s2) if s2 > 0 else 0.0


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    o8 = sorted(an.runb.anti.O8_DICT.keys())
    oidx = {k: n for n, k in enumerate(o8)}
    f_top = open(OUT / "top_cells.tsv", "w", encoding="utf-8", newline="\n")
    f_top.write("tau\tlevel\trank\tcell\tfraction\n")
    f_sum = open(OUT / "summary.tsv", "w", encoding="utf-8", newline="\n")
    f_sum.write("tau\touter_pr\tmid_pr\tblock_pr\tn_blocks_with_dom\tn_outer_cells_with_dom\tn_mid_cells_with_dom\tn_dom\tn_inner_cells_with_dom\t"
                "outer_A0\touter_B1\touter_B2\touter_B3\touter_Phi\tmid_A0\tmid_B1\tmid_B2\tmid_B3\tmid_Phi\t"
                "pureC_de_max\tpair01\tpair23\tpair45\tpair67\tmixed_pairs\n")
    summary = {}
    for t, path in FILES.items():
        v = an.read_log2(path)
        g = max(v.values())
        w_out, w_mid, w_blk = np.zeros(64), np.zeros(64), np.zeros(4096)
        blocks_dom, out_dom, mid_dom, inner_dom = set(), set(), set(), set()
        n_dom = 0
        pure_max = -1e30
        pairs = np.zeros(5)
        for (i, j, k), lg in v.items():
            de = lg - g
            ok, mk, ik = (i // 64, j // 64, k // 64), ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8), (i % 8, j % 8, k % 8)
            if max(ik) < 2 and de > pure_max:
                pure_max = de
            if de >= -20:
                n_dom += 1
                blocks_dom.add((ok, mk))
                out_dom.add(ok)
                mid_dom.add(mk)
                inner_dom.add(ik)
            if de > -400:
                w = 2.0 ** (2 * de)
                w_out[oidx[ok]] += w
                w_mid[oidx[mk]] += w
                w_blk[oidx[ok] * 64 + oidx[mk]] += w
                ps = {ik[0] // 2, ik[1] // 2, ik[2] // 2}
                pairs[ps.pop() if len(ps) == 1 else 4] += w
        fo, fm, fb = w_out / w_out.sum(), w_mid / w_mid.sum(), w_blk / w_blk.sum()
        for name, fr in (("outer", fo), ("mid", fm)):
            for rank, n in enumerate(np.argsort(-fr)[:10], 1):
                f_top.write(f"{t}\t{name}\t{rank}\t{o8[n]}\t{fr[n]:.6g}\n")
        for rank, n in enumerate(np.argsort(-fb)[:12], 1):
            f_top.write(f"{t}\tblock\t{rank}\touter{o8[n // 64]} mid{o8[n % 64]}\t{fb[n]:.6g}\n")
        ty_o = {x: 0.0 for x in ("A0", "B1", "B2", "B3", "Phi")}
        ty_m = dict(ty_o)
        for n, c in enumerate(o8):
            ty_o[typ(c)] += fo[n]
            ty_m[typ(c)] += fm[n]
        pf = pairs / pairs.sum()
        rec = {"outer_pr": pr(w_out), "mid_pr": pr(w_mid), "block_pr": pr(w_blk), "n_blocks_with_dom": len(blocks_dom),
               "n_outer_cells_with_dom": len(out_dom), "n_mid_cells_with_dom": len(mid_dom), "n_dom": n_dom,
               "n_inner_cells_with_dom": len(inner_dom), "outer_types": ty_o, "mid_types": ty_m,
               "pureC_de_max": pure_max, "pair_fracs": pf.tolist()}
        summary[str(t)] = rec
        f_sum.write(f"{t}\t{rec['outer_pr']:.6f}\t{rec['mid_pr']:.6f}\t{rec['block_pr']:.6f}\t{len(blocks_dom)}\t{len(out_dom)}\t{len(mid_dom)}\t"
                    f"{n_dom}\t{len(inner_dom)}\t" + "\t".join(f"{ty_o[x]:.6f}" for x in ty_o) + "\t" +
                    "\t".join(f"{ty_m[x]:.6f}" for x in ty_m) + f"\t{pure_max:.1f}\t" + "\t".join(f"{x:.6f}" for x in pf) + "\n")
        print(f"tau={t} pr out={rec['outer_pr']:.3f} mid={rec['mid_pr']:.3f} block={rec['block_pr']:.3f} blocks_with_dom={len(blocks_dom)} "
              f"n_dom={n_dom} inner_cells={len(inner_dom)} outer_types={ {k: round(x, 4) for k, x in ty_o.items()} } pureC={pure_max:.0f}", flush=True)
    f_top.close()
    f_sum.close()
    (OUT / "summary.json").write_text(json.dumps({"script": pathlib.Path(__file__).name, "per_tau": summary}, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
