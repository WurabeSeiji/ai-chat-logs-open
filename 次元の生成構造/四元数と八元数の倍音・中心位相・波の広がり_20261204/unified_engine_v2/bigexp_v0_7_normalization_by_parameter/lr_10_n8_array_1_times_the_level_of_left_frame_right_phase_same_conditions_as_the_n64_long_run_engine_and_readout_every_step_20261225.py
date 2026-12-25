#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 10：N = 8 を、実行中の N = 64 の長い走行（lr_6）と同じ条件で、同じ正式なエンジン v0_7（正規化なし）で走らせ、毎歩を読む。2026-12-25
条件（lr_6 と同じ）: 状態 BS（板 M_j = L(e_j) R(u_j)、角 91・92・93/496）、種は none と c14（packed_lib の disturb）、512 ビット、1,000 歩。初期値を作る精度は 512 + 128。
N = 64 と違う点: N = 8 は 4×4×4 の段 1 つでは埋まらないので、午前の四元数版と同じく 配列 1（最下位の桁、2×2×2）⊗ 段（4×4×4）で置く。全部の歩を保存する。スレッド 2。
式の状態: 段の位相を u_j′ = Σ_p s_pj u_p u_j u_p で 2,048 ビットで進めたもの（lr_6 の formula_levels）。配列 1 は奇数歩で板が入れ替わる（packed_lib の swap）。
読出し（毎歩。readout.tsv。割り算・平方根は読出しの中だけ。log2 の列は値が 0 なら -inf）:
 多倍長（512 + 64 ビット）:
  log2_difference_from_the_formula, log2_share_outside_the_product, log2_change_of_that_share_in_the_last_sweep（lr_6・quat_3 と同じ定義。段の取り出しは式の段を出発に 2 巡）
  log2_move1, log2_move2   大きさ 1 にそろえた状態の、1 歩前・2 歩前との差の二乗和（符号をそろえて小さいほう）
  h_x1..h_x4, h_log2_com, h_log2_sym   取り出した段の板の G の固有値の割合、板の交換しなさ、板の非対称（lr_6 の level_numbers）
 倍精度（大きさ 1 にそろえてから。区画は lr_8 と同じ 32 個。定義は lr_9）:
  rot_share   回転の形として読める分の割合
  ts1..ts4    区画を Σ t[r][c] L(e_r) R(e_c) と書いた t の特異値の 2 乗の割合
  bs1..bs4    区画自身の特異値の 2 乗の割合（直交行列の倍数なら 1/4 ずつ、階数 1 なら 1,0,0,0）
  k, pa1..pa4, pu1..pu4   先頭と同程度（2 乗が 1/2 以上）の特異値の本数と、その空間への射影の平均の固有値
  m2_u, m4_u, m2_a, m4_a   先頭の特異ベクトルの内積の 2 乗・4 乗の平均（lr_7 の定義。k = 1 のときだけ位置として意味を持つ）
選択が入っている箇所: lr_6・lr_8・lr_9 と同じ。乱数は使わない。
使い方: python3 <このファイル> run        2 本を順に走らせる（終わっている分は走らせない）
        python3 <このファイル> read [procs=6]
"""
import importlib, json, sys
from multiprocessing import Pool
import mpmath as mp
import numpy as np
L6 = importlib.import_module("lr_6_cross_n64_three_levels_of_left_frame_right_phase_long_run_with_and_without_seed_engine_and_readout_20261225"); L8 = importlib.import_module("lr_8_readout_positions_on_s3_for_the_saved_n8_runs_of_the_quaternion_version_blocks_of_the_quaternion_level_20261225")
PK = L6.PK; LR = L6.LR; Q3 = L6.Q3; L7 = L8.L7; OUT = LR.OUT.parent / "cross_n8_same_conditions_as_n64_20261225"; STATE, PREC, STEPS, THREADS = "BS", 512, 1000, 2; CASES = {f"{STATE}__n8__{s}__{PREC}bit": s for s in ("none", "c14")}; lg = L6.lg


def factors(U, tau, wp):
    mp.mp.prec = wp; return [(PK.swap(PK.level(PK.A1)) if tau % 2 else PK.level(PK.A1)) * mp.mpf(1), L6.level_of(U)]


def run(name):
    d = OUT / name; init = OUT / "init" / f"{name}.tri2"; wp = PREC + 128
    if not (d / "done.json").exists():
        init.parent.mkdir(parents=True, exist_ok=True); T = PK.disturb(Q3.product(factors(LR.phases(STATE, wp), 0, wp)), CASES[name], wp); PK.write_state(init, T, PREC)
        (OUT / "init" / f"{name}.json").write_text(json.dumps(dict(run=name, cells_not_zero=sum(1 for v in T.flat if v != 0), cells=T.size, sha256=PK.sha(init), built_at_bits=wp, written_at_bits=PREC), indent=1))
    r = PK.run_engine(init, d, PREC, STEPS, THREADS); print(name, "final_tau", r["final_tau"], r["stopped"], f"{r['sec']:.1f} s", flush=True)


def double_numbers(A):
    B = L8.blocks8(A); w = (B ** 2).sum(axis=(1, 2)); t = np.einsum("rcik,nik->nrc", L7.BASIS, B) / 4; U, S, Vt = np.linalg.svd(t); ts = S ** 2 / np.maximum((S ** 2).sum(axis=1, keepdims=True), 1e-300); bs = np.linalg.svd(B, compute_uv=False) ** 2; bs = bs / np.maximum(bs.sum(axis=1, keepdims=True), 1e-300)
    W = w / w.sum(); keep = (ts >= 0.5 * ts[:, :1]).astype(float); row = dict(rot_share=f"{(W * ts[:, 0]).sum():.12g}", k=f"{(W * keep.sum(axis=1)).sum():.9g}"); row.update({f"ts{i + 1}": f"{(W * ts[:, i]).sum():.9g}" for i in range(4)}); row.update({f"bs{i + 1}": f"{(W * bs[:, i]).sum():.9g}" for i in range(4)})
    for nm, P in (("pa", np.einsum("n,nik,nk,njk->ij", W, U, keep, U)), ("pu", np.einsum("n,nki,nk,nkj->ij", W, Vt, keep, Vt))):
        e = np.sort(np.linalg.eigvalsh(P))[::-1]; row.update({f"{nm}{i + 1}": f"{e[i]:.9g}" for i in range(4)})
    Wq = w * ts[:, 0]; Wq = Wq / Wq.sum()
    for nm, V in (("u", Vt[:, 0, :]), ("a", U[:, :, 0])):
        m2, m4, _ = L7.pair_stats(V, Wq); row[f"m2_{nm}"] = f"{m2:.12g}"; row[f"m4_{nm}"] = f"{m4:.12g}"
    return row


def read_one(args):
    name, tau, U = args; d = OUT / name; wp = PREC + 64; mp.mp.prec = wp; f = lambda t: d / "states" / f"state_tau_{t:06d}.tri2"; T = PK.read_state(f(tau), wp); mp.mp.prec = wp; Tu = L6.unit(T); F = factors(U, tau, wp); row = dict(tau=tau)
    row["log2_difference_from_the_formula"] = lg(Q3.residual(T, Q3.product(F))[0]); G, out, chg = Q3.levels_of(T, F, 1); row["log2_share_outside_the_product"] = lg(out); row["log2_change_of_that_share_in_the_last_sweep"] = lg(chg)
    for back in (1, 2):
        row[f"log2_move{back}"] = lg(L6.dist2(Tu, L6.unit(PK.read_state(f(tau - back), wp)))) if tau - back >= 0 else "none"; mp.mp.prec = wp
    v = L6.level_numbers(G[1]); row.update({f"h_x{i + 1}": v[i] for i in range(4)}); row["h_log2_com"] = v[4]; row["h_log2_sym"] = v[5]
    row.update(double_numbers(np.array([float(x) for x in Tu.flat]).reshape(8, 8, 8))); return row


def read(name, procs):
    d = OUT / name; Us = L6.formula_levels(STATE, STEPS, PREC + 64)
    with Pool(procs) as pool:
        rows = pool.map(read_one, [(name, t, Us[t]) for t in range(STEPS + 1)], chunksize=8)
    H = list(rows[0]); (d / "readout.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); print(name, "read", len(rows), "states", flush=True)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for name in CASES:
        if sys.argv[1] == "run":
            run(name)
        else:
            assert sys.argv[1] == "read"; read(name, next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 6))
