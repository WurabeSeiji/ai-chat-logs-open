#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""段階 1〜3（四元数版）：四元数の段を入れた状態を正式なエンジン v0_7（正規化なし）で走らせ、保存した全部の歩を読む。2026-12-25
計画: 実験計画_四元数版_…_20261225.md（2.5 節の状態、4 節の条件、5 節の読出し、7 節の段階。読出し 4 の定義は「変更の記録」）
使い方:
  python3 <このファイル> check                 エンジンを使わない確認：状態を作り、定義どおりの Tri（packed_lib の tri）を 1 歩施し、読出しが式と合うかを見る（N = 4, 8）
  python3 <このファイル> run  <段階> [n=4,8]   走らせる（終わっている分は走らせない）
  python3 <このファイル> read <段階> [n=4,8]   保存した状態を読んで、走行ごとの readout.tsv と、段階ごとの summary_stage_<段階>.tsv を書く
段階: 1 = 乱れなし（HT, HC, HE, HS, HL × N = 4, 8, 16）   2 = 乱れ c14（HE, HS, HL × N = 8, 16）   3 = N = 32（HS の乱れなしと c14、HL の乱れなし）
条件: 1,024 ビット、240 歩、毎歩保存。走行の名前: <状態>__n<N>__<乱れ>__<ビット>bit
状態: N = 4 は四元数の段だけ。N ≥ 8 は第 1 段（最下位の桁）に配列 1、次に四元数の段（2 桁分）、残りは「全部 1」。段の掛け算で置く。
式の状態: 四元数の段は Q′ = (2 S − t) C Q を 2,048 ビットで進めたもの（毎歩 2 のべきで割る。quat_2 と同じ）。配列 1 は奇数歩で板が入れ替わる。「全部 1」はそのまま。
段の取り出し（複素数版の第 2 版と同じ考え）: まず四元数の段を取り出し（ほかの段は固い段なので式のまま）、そのあと全部の段を、いま持っている段で順に取り直すことを 2 巡。
readout.tsv の列（割り算・平方根は読出しの中だけ。log2 の列は、値が 0 なら -inf。対数の枝は使わない）:
  tau
  log2_difference_from_the_formula      式の状態 Tf との差 |T − a Tf| / |a Tf|（a は内積で決めた倍率）
  x1..x4                                取り出した四元数の段の板 M_j から作った G_ij = tr(M_i M_jᵀ)/4 の固有値の割合（大きい順）
  a1..a4                                実数の向きの位置 α_a² = (u_a・g)² / λ_a、g_j = tr(M_j)/4（固有値が最大の 2^-200 倍以下なら none）
  log2_x_minus_formula, log2_a_minus_formula   上の x、α² と、式の Q から作った値との差の最大（α² は両方にある所だけ）
  change_from_the_previous_step         G / tr G の、前の歩からの変化（成分の差の二乗和の平方根）
  log2_off_left_multiplication          左掛けの形からのずれ：D_ij = M_i M_jᵀ + M_j M_iᵀ − (tr(M_i M_jᵀ)/2)・1 の二乗和（i ≤ j）÷（板の成分の二乗和）²
  log2_one_minus_overlap_level1         第 1 段（配列 1）と式の配列との向きの一致 c に対する 1 − |c|（N = 4 では none）
  log2_one_minus_overlap_ones           「全部 1」の段の 1 − |c| の最大（無ければ none）
  log2_share_outside_the_product        取り出した段の掛け算 P に対する |T − a P|² / |T|²
  log2_change_of_that_share_in_the_last_sweep
注意: 固有値が近いとき、a は個別には意味を持たない。固有値の順番（大きい順）は読む側の選択。
"""
import importlib, json, sys
from multiprocessing import Pool
import mpmath as mp
import numpy as np
PK = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); QL = importlib.import_module("quat_lib_quaternion_level_plates_as_left_multiplication_states_and_the_step_of_four_plates_20261225"); OUT = QL.OUT
ST = ("HT", "HC", "HE", "HS", "HL")
STAGES = {"1": [(s, N, "none", 1024, 240) for N in (4, 8, 16) for s in ST], "2": [(s, N, "c14", 1024, 240) for N in (8, 16) for s in ("HE", "HS", "HL")], "3": [("HS", 32, "none", 1024, 240), ("HS", 32, "c14", 1024, 240), ("HL", 32, "none", 1024, 240)]}
name = lambda c: f"{c[0]}__n{c[1]}__{c[2]}__{c[3]}bit"; lg = lambda x: "-inf" if x == 0 else mp.nstr(mp.log(abs(x), 2), 8); kinds = lambda N: ["H"] if N == 4 else ["A1", "H"] + ["ONE"] * (N.bit_length() - 4)


def formula_Q(s, steps):
    """式で進めた四元数の段の板（2,048 ビット、毎歩 2 のべきで割る）。0 歩目から steps 歩目まで"""
    mp.mp.prec = 2048; Q = QL.plates(s, 2048); R = [Q]
    for _ in range(steps):
        Q = QL.step(Q); m = max(abs(v) for q in Q for v in q); k = int(mp.floor(mp.log(m, 2))); Q = [[mp.ldexp(v, -k) for v in q] for q in Q]; R.append(Q)
    return R


def qlevel(Q):
    """板 4 枚の四元数 → 4×4×4（T[i, j, k] = L(q_j)[i][k]）"""
    T = np.empty((4, 4, 4), dtype=object)
    for j in range(4):
        M = QL.L(Q[j])
        for i in range(4):
            for k in range(4):
                T[i, j, k] = M[i][k]
    return T


def factors(N, tau, Q, prec):
    mp.mp.prec = prec; one = mp.mpf(1)
    return [qlevel(Q) if k == "H" else (PK.swap(PK.level(PK.A1)) if tau % 2 else PK.level(PK.A1)) * one if k == "A1" else PK.level([one] * 8) for k in kinds(N)]


def product(F):
    """段の掛け算（段の大きさは 2 でも 4 でもよい）。第 1 段が最下位の桁"""
    T = F[0]
    for G in F[1:]:
        n = T.shape[0] * G.shape[0]; T = np.einsum("abc,ijk->aibjck", G, T).reshape(n, n, n)
    return T


def take_level(T, F, l):
    """状態 T から第 l 段（1 から数える）を取り出す：ほかの段の配列 F と掛けて和をとる"""
    Ln = len(F); d = [G.shape[0] for G in F]; B = T.reshape(tuple(d[::-1]) * 3); ax = {m: [Ln - m, 2 * Ln - m, 3 * Ln - m] for m in range(1, Ln + 1)}
    for m in sorted((m for m in range(1, Ln + 1) if m != l), reverse=True):
        left = sorted(x for mm in ax for x in ax[mm]); pos = [left.index(x) for x in ax[m]]; B = np.tensordot(B, F[m - 1], axes=(pos, [0, 1, 2])); del ax[m]
    return B


def residual(T, R):
    """|T − a R| / |a R| と |T − a R|² / |T|²。a = <T, R> / <R, R>"""
    t, r = list(T.flat), list(R.flat); a = mp.fsum(x * y for x, y in zip(t, r)) / mp.fsum(y * y for y in r); d2 = mp.fsum((x - a * y) ** 2 for x, y in zip(t, r))
    return mp.sqrt(d2 / mp.fsum((a * y) ** 2 for y in r)), d2 / mp.fsum(x * x for x in t)


def levels_of(T, F, hpos):
    unit = lambda X: X / mp.sqrt(mp.fsum(v * v for v in X.flat)); G = list(F); outs = []
    if len(F) == 1:
        return [unit(T)], mp.mpf(0), mp.mpf(0)
    G[hpos] = unit(take_level(T, G, hpos + 1))
    for sweep in range(2):
        for l in range(1, len(F) + 1):
            G[l - 1] = unit(take_level(T, G, l))
        outs.append(residual(T, product(G))[1])
    return G, outs[1], outs[1] - outs[0]


def level_readout(H):
    """四元数の段（4×4×4）→ 固有値の割合 x、α²、G / tr G、左掛けの形からのずれ"""
    M = [mp.matrix(H[:, j, :].tolist()) for j in range(4)]; G = mp.matrix(4, 4); off = mp.mpf(0); I = mp.eye(4)
    for i in range(4):
        for j in range(4):
            G[i, j] = mp.fsum(M[i][r, c] * M[j][r, c] for r in range(4) for c in range(4)) / 4
    for i in range(4):
        for j in range(i, 4):
            D = M[i] * M[j].T + M[j] * M[i].T - 2 * G[i, j] * I; off += mp.fsum(v * v for v in D)
    off = off / mp.fsum(v * v for m in M for v in m) ** 2; g = [mp.fsum(M[j][r, r] for r in range(4)) / 4 for j in range(4)]
    E, U = mp.eigsy(G); order = sorted(range(4), key=lambda a: -E[a]); tot = mp.fsum(E[a] for a in range(4)); big = E[order[0]]
    al = [None if E[a] <= big * mp.mpf(2) ** -200 else mp.fsum(U[j, a] * g[j] for j in range(4)) ** 2 / E[a] for a in order]
    return [E[a] / tot for a in order], al, [[G[i, j] / tot for j in range(4)] for i in range(4)], off


def read_one(T, N, tau, Q, wp, prev):
    """1 つの状態の読出し。戻り値：行（リスト）と、次の歩に渡す G / tr G"""
    mp.mp.prec = wp; K = kinds(N); hpos = K.index("H"); F = factors(N, tau, Q, wp); G, out, chg = levels_of(T, F, hpos); x, al, Gn, off = level_readout(G[hpos]); _, xf, af, _ = QL.gram_readout(Q, wp); mp.mp.prec = wp
    dif = residual(T, product(F))[0]; dx = max(abs(a - b) for a, b in zip(x, xf)); da = max([abs(a - b) for a, b in zip(al, af) if a is not None and b is not None], default=None)
    hard = None if "A1" not in K else 1 - abs(PK.overlap(G[0], F[0])); ones = max([1 - abs(PK.overlap(G[l], F[l])) for l in range(len(K)) if K[l] == "ONE"], default=None)
    ch = None if prev is None else mp.sqrt(mp.fsum((Gn[i][j] - prev[i][j]) ** 2 for i in range(4) for j in range(4))); f = lambda v: "none" if v is None else mp.nstr(v, 20); fl = lambda v: "none" if v is None else lg(v)
    return [tau, lg(dif)] + [f(v) for v in x] + [f(v) for v in al] + [lg(dx), fl(da), f(ch), lg(off), fl(hard), fl(ones), lg(out), lg(chg)], Gn


H = ["tau", "log2_difference_from_the_formula", "x1", "x2", "x3", "x4", "a1", "a2", "a3", "a4", "log2_x_minus_formula", "log2_a_minus_formula", "change_from_the_previous_step", "log2_off_left_multiplication", "log2_one_minus_overlap_level1", "log2_one_minus_overlap_ones", "log2_share_outside_the_product", "log2_change_of_that_share_in_the_last_sweep"]


def run(c):
    s, N, dist, prec, steps = c; d = OUT / name(c); init = OUT / "init" / f"{name(c)}.tri2"
    if not (d / "done.json").exists():
        init.parent.mkdir(parents=True, exist_ok=True); PK.write_state(init, PK.disturb(product(factors(N, 0, QL.plates(s, prec + 128), prec + 128)), dist, prec + 128), prec)
    r = PK.run_engine(init, d, prec, steps); print(name(c), "final_tau", r["final_tau"], r["stopped"], f"{r['sec']:.1f} s", flush=True); return r


def read(c):
    s, N, dist, prec, steps = c; d = OUT / name(c); wp = prec + 128; Qs = formula_Q(s, steps); rows = []; prev = None
    for tau in range(steps + 1):
        row, prev = read_one(PK.read_state(d / "states" / f"state_tau_{tau:06d}.tri2", wp), N, tau, Qs[tau], wp, prev); rows.append(row)
    (d / "readout.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n"); num = lambda v: float("-inf") if v == "-inf" else float(v); col = lambda i: [num(r[i]) for r in rows if r[i] != "none"]; q = json.loads((d / "done.json").read_text())
    rec = dict(run=name(c), state=s, N=N, disturbance=dist, bits=prec, steps=steps, sec=round(q["sec"], 1), max_log2_difference_from_the_formula=max(col(1)), x1_start=round(num(rows[0][2]), 6), x1_min=round(min(col(2)), 6), x1_max=round(max(col(2)), 6), x1_end=round(num(rows[-1][2]), 6),
               max_log2_x_minus_formula=max(col(10)), max_log2_a_minus_formula=max(col(11), default="none"), max_change=max(col(12)), max_change_in_the_last_40_steps=max(num(r[12]) for r in rows[-40:]), max_log2_off_left_multiplication=max(col(13)),
               max_log2_one_minus_overlap_level1=max(col(14), default="none"), max_log2_one_minus_overlap_ones=max(col(15), default="none"), max_log2_share_outside_the_product=max(col(16)), log2_share_outside_the_product_at_the_end=rows[-1][16])
    (d / "readout_summary.json").write_text(json.dumps(rec, indent=1)); print("read", name(c), {k: rec[k] for k in ("max_log2_difference_from_the_formula", "x1_start", "x1_end", "max_log2_x_minus_formula", "max_log2_off_left_multiplication", "max_log2_share_outside_the_product")}, flush=True); return rec


def check():
    """エンジンを使わない確認：定義どおりの Tri を 1 歩施した状態を、0 歩目と 1 歩目として読む"""
    D = OUT / "stage_1_preparation"; D.mkdir(parents=True, exist_ok=True); wp = 1024 + 128; txt = []; bad = 0
    for N in (4, 8):
        for s in ST:
            Qs = formula_Q(s, 1); mp.mp.prec = wp; T0 = product(factors(N, 0, QL.plates(s, wp), wp)); T1 = PK.tri(T0); r0, g0 = read_one(T0, N, 0, Qs[0], wp, None); r1, _ = read_one(T1, N, 1, Qs[1], wp, g0)
            for r in (r0, r1):
                ok = all(v in ("-inf", "none") or float(v) < -900 for v in (r[1], r[10], r[11], r[13], r[14], r[15], r[16])); bad += not ok; txt.append(f"{'OK ' if ok else 'NG '} {s} N = {N} tau {r[0]}: " + ", ".join(f"{h} {v if len(str(v)) < 12 else str(v)[:10]}" for h, v in zip(H[1:], r[1:])))
    txt.append("ALL PASSED (every log2 difference below -900 at 1,152 bit)" if not bad else f"FAILED: {bad}"); print("\n".join(txt)); (D / "check_one_step_by_the_definition_of_tri.txt").write_text("\n".join(txt) + "\n"); sys.exit(1 if bad else 0)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "check":
        check()
    stage = sys.argv[2]; ns = {int(x) for a in sys.argv[3:] if a.startswith("n=") for x in a[2:].split(",")}; C = [c for c in STAGES[stage] if not ns or c[1] in ns]; OUT.mkdir(parents=True, exist_ok=True)
    if what == "run":
        for c in C:
            run(c)
    else:
        assert what == "read"
        with Pool(min(8, len(C))) as pool:
            pool.map(read, C)
        R = [json.loads((OUT / name(c) / "readout_summary.json").read_text()) for c in STAGES[stage] if (OUT / name(c) / "readout_summary.json").exists()]
        (OUT / f"summary_stage_{stage}.tsv").write_text("\t".join(R[0]) + "\n" + "\n".join("\t".join(str(v) for v in r.values()) for r in R) + "\n"); print("ALL READ", len(R))
