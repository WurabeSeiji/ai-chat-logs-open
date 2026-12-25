#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""段階 1〜4：ギチギチの段に回転を入れた状態を正式なエンジン v0_7（正規化なし）で走らせ、保存した全部の歩を読む。2026-12-25
計画: 実験計画_ギチギチの段に回転を入れた状態_角23over124_…_20261225.md（4 節の条件、5 節の読出し、7 節の段階）
使い方:
  python3 <このファイル> run  <段階> [n=4,8,16]     走らせる（終わっている分は走らせない）
  python3 <このファイル> read <段階> [n=4,8,16]     保存した状態を読んで、走行ごとの readout.tsv と、段階ごとの summary_stage_<段階>.tsv を書く
段階: 1 = 乱れなし（R0, RA, RB, RC × N = 4, 8, 16, 32。1,024 ビット。N ≤ 16 は 2,048 ビットも）
      2 = 乱れあり（同じ 4 状態 × c14, s16 × N = 8, 16, 32）   3 = 回転の段の数（N = 32、RA2, RA3, RA4 × 乱れなし, c14）
      4 = N = 64（RA の乱れなし、RA と R0 の c14。512 ビット、30 歩）
走行の名前: <状態>__n<N>__<乱れ>__<ビット>bit
readout.tsv の列（割り算は読出しの中だけ。log2 の列は、値が 0 なら -inf）:
  tau
  log2_difference_from_the_formula   式で進めた状態 Tf との差 |T − a Tf| / |a Tf|（a は内積で決めた倍率）
  angle_plate0, angle_plate1         回転の段（第 2 段）から読んだ角（1 周に対する割合。基底の取り替えで変わらない読み方）。読めなければ none
  angle_formula                      式の角
  log2_angle_minus_formula           読んだ角（板 0）と式の角の差の大きさ（1 周に対する割合）
  turns                              巻き数：前の歩で読んだ角の 3 倍が 1 周を越えた回数（0, 1, 2）の和
  log2_share_not_rotation            回転の段の (x² + y²) / (e² + b² + x² + y²)（板 2 枚の和）
  log2_one_minus_overlap_level1      第 1 段（配列 1）と、式の配列との向きの一致 c に対する 1 − |c|
  log2_one_minus_overlap_ones        「全部 1」の段の 1 − |c| の最大
  log2_share_outside_the_product     取り出した段の掛け算 P に対する |T − a P|² / |T|²
  log2_change_of_that_share_in_the_last_sweep   段の取り直しの 1 巡目と 2 巡目での、上の割合の差（取り直しが止まっているかの目安）
段の取り出しは第 2 版（levels_of の説明を参照。経過は計画の「変更の記録」）。第 1 版の読出しは各走行の readout_first_version_levels_taken_with_the_formula_as_reference/ に残してある。
回転の段が 2 つ以上の状態（RA2 など）では、角の列は第 2 段のもの。段ごとの角は angles_of_every_level.tsv に書く。
"""
import importlib, json, sys
from multiprocessing import Pool
import mpmath as mp
import numpy as np
P = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225")
ST = ("R0", "RA", "RB", "RC")
STAGES = {"1": [(s, N, "none", 1024, 240) for N in (4, 8, 16, 32) for s in ST] + [(s, N, "none", 2048, 240) for N in (4, 8, 16) for s in ST],
          "2": [(s, N, d, 1024, 240) for N in (8, 16, 32) for d in ("c14", "s16") for s in ST],
          "3": [(s, 32, d, 1024, 240) for s in ("RA2", "RA3", "RA4") for d in ("none", "c14")],
          "4": [("RA", 64, "none", 512, 30), ("RA", 64, "c14", 512, 30), ("R0", 64, "c14", 512, 30)]}
name = lambda c: f"{c[0]}__n{c[1]}__{c[2]}__{c[3]}bit"; lg = lambda x: "-inf" if x == 0 else mp.nstr(mp.log(abs(x), 2), 8)


def run(c):
    s, N, dist, prec, steps = c; L = N.bit_length() - 1; d = P.OUT / name(c); init = P.OUT / "init" / f"{name(c)}.tri2"
    if not (d / "done.json").exists():
        init.parent.mkdir(parents=True, exist_ok=True); P.write_state(init, P.disturb(P.product(P.factors(P.spec(s, L), 0, prec + 128)), dist, prec + 128), prec)
    r = P.run_engine(init, d, prec, steps); print(name(c), "final_tau", r["final_tau"], r["stopped"], f"{r['sec']:.1f} s", flush=True); return r


def residual(T, R):
    """|T − a R| / |a R| と |T − a R|² / |T|²。a = <T, R> / <R, R>"""
    t, r = list(T.flat), list(R.flat); a = mp.fsum(x * y for x, y in zip(t, r)) / mp.fsum(y * y for y in r); d2 = mp.fsum((x - a * y) ** 2 for x, y in zip(t, r))
    return mp.sqrt(d2 / mp.fsum((a * y) ** 2 for y in r)), d2 / mp.fsum(x * x for x in t)


def levels_of(T, F, rotl):
    """段の 2×2×2 を、状態自身から決める（読出しの第 2 版）。
    第 1 版は、ほかの段に式の配列 F を掛けて取り出していた。乱れで角が式から離れ、差が 1/4 周になる歩では、式の回転と実際の回転が直交して
    取り出しが 0 に近づき、「掛け算の外の割合」が見かけ上はね上がった（RA N = 8 s16 の 222 歩目：実際の角 0.98347、式の角 0.73387）。
    第 2 版：まず回転の段を取り出し（ほかの段は固い段なので式のままでよい）、そのあと全部の段を、いま持っている段で順に取り直すことを 2 巡する。
    戻り値：段（大きさ 1）、2 巡目のあとの掛け算の外の割合、1 巡目と 2 巡目の割合の差（取り直しが止まっているかの目安）"""
    unit = lambda X: X / mp.sqrt(mp.fsum(v * v for v in X.flat)); G = list(F); outs = []
    for l in rotl:
        G[l - 1] = unit(P.take_level(T, G, l))
    for sweep in range(2):
        for l in range(1, len(F) + 1):
            G[l - 1] = unit(P.take_level(T, G, l))
        outs.append(residual(T, P.product(G))[1])
    return G, outs[1], outs[1] - outs[0]


def read(c):
    s, N, dist, prec, steps = c; L = N.bit_length() - 1; d = P.OUT / name(c); S = P.spec(s, L); wp = prec + 128; mp.mp.prec = wp
    rotl = [l for l in range(1, L + 1) if S[l - 1] not in ("A1", "ONE")]; rows, every, turns, prev = [], [], 0, None
    for tau in range(steps + 1):
        T = P.read_state(d / "states" / f"state_tau_{tau:06d}.tri2", wp); F = P.factors(S, tau, wp); G, out, chg = levels_of(T, F, rotl)
        dif = residual(T, P.product(F))[0]; hard = 1 - abs(P.overlap(G[0], F[0])); ones = max([1 - abs(P.overlap(G[l - 1], F[l - 1])) for l in range(2, L + 1) if S[l - 1] == "ONE"], default=mp.mpf(0))
        ang = {}
        for l in rotl:
            pp = P.plate_parts(G[l - 1]); k = S[l - 1]; cf, sf = P.cs(k, tau, wp); mp.mp.prec = wp
            ang[l] = ([P.angle(*q) for q in pp], mp.atan2(sf, cf) / (2 * mp.pi) % 1, mp.fsum(q[2] ** 2 + q[3] ** 2 for q in pp) / mp.fsum(v * v for q in pp for v in q))
        a0 = a1 = af = dd = sh = None
        if rotl:
            (a0, a1), af, sh = ang[rotl[0]]
            if a0 is not None:
                dd = abs((a0 - af + mp.mpf(1) / 2) % 1 - mp.mpf(1) / 2)
            if tau:
                turns = None if (turns is None or prev is None) else turns + int(mp.floor(3 * prev))
            prev = a0
        f = lambda x: "none" if x is None else mp.nstr(x, 20)
        rows.append([tau, lg(dif), f(a0), f(a1), f(af), "none" if dd is None else lg(dd), "none" if (turns is None or not rotl) else turns, "none" if sh is None else lg(sh), lg(hard), lg(ones), lg(out), lg(chg)])
        every.append([tau] + [x for l in rotl for x in (f(ang[l][0][0]), f(ang[l][1]))])
    H = ["tau", "log2_difference_from_the_formula", "angle_plate0", "angle_plate1", "angle_formula", "log2_angle_minus_formula", "turns", "log2_share_not_rotation", "log2_one_minus_overlap_level1", "log2_one_minus_overlap_ones", "log2_share_outside_the_product", "log2_change_of_that_share_in_the_last_sweep"]
    (d / "readout.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    (d / "angles_of_every_level.tsv").write_text("\t".join(["tau"] + [x for l in rotl for x in (f"level{l}_read", f"level{l}_formula")]) + "\n" + "\n".join("\t".join(map(str, r)) for r in every) + "\n")
    num = lambda v: float("-inf") if v == "-inf" else float(v); col = lambda i: [num(r[i]) for r in rows if r[i] != "none"]; one_deg = float(mp.log(mp.mpf(1) / 360, 2))
    far = next((r[0] for r in rows if r[5] != "none" and num(r[5]) > one_deg), None); unread = next((r[0] for r in rows if rotl and r[2] == "none"), None)
    a_start = rows[0][2]; back = [r[0] for r in rows[1:] if rotl and r[2] != "none" and a_start != "none" and abs((mp.mpf(r[2]) - mp.mpf(a_start) + mp.mpf(1) / 2) % 1 - mp.mpf(1) / 2) < mp.mpf(2) ** -20]
    q = json.loads((d / "done.json").read_text())
    rec = dict(run=name(c), state=s, N=N, disturbance=dist, bits=prec, steps=steps, sec=round(q["sec"], 1), max_log2_difference_from_the_formula=max(col(1)), first_step_angle_more_than_1_deg_from_the_formula=far, first_step_angle_not_readable=unread,
               steps_where_the_angle_is_back_at_the_start_within_2p20=" ".join(map(str, back[:12])) + (" ..." if len(back) > 12 else ""), number_of_such_steps=len(back), turns_at_the_end=rows[-1][6], max_log2_share_not_rotation=max(col(7), default="none"),
               max_log2_one_minus_overlap_level1=max(col(8)), max_log2_one_minus_overlap_ones=max(col(9)), max_log2_share_outside_the_product=max(col(10)), log2_share_outside_the_product_at_the_end=rows[-1][10])
    (d / "readout_summary.json").write_text(json.dumps(rec, indent=1)); print("read", name(c), {k: rec[k] for k in ("max_log2_difference_from_the_formula", "first_step_angle_more_than_1_deg_from_the_formula", "number_of_such_steps", "max_log2_share_outside_the_product")}, flush=True); return rec


if __name__ == "__main__":
    what, stage = sys.argv[1], sys.argv[2]; ns = {int(x) for a in sys.argv[3:] if a.startswith("n=") for x in a[2:].split(",")}; C = [c for c in STAGES[stage] if not ns or c[1] in ns]; P.OUT.mkdir(parents=True, exist_ok=True)
    if what == "run":
        for c in C:
            run(c)
    else:
        assert what == "read"
        with Pool(min(8, len(C))) as pool:
            pool.map(read, C)
        R = [json.loads((P.OUT / name(c) / "readout_summary.json").read_text()) for c in STAGES[stage] if (P.OUT / name(c) / "readout_summary.json").exists()]
        (P.OUT / f"summary_stage_{stage}.tsv").write_text("\t".join(R[0]) + "\n" + "\n".join("\t".join(str(v) for v in r.values()) for r in R) + "\n"); print("ALL READ", len(R))
