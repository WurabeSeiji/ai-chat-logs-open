#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 13：その 10（lr_10）の N = 8 の 2 本を、正規化のしかただけ「三角形ごと」（--normalize triangle）に替えて、同じ正式なエンジン v0_7 で走らせ、毎歩を読む。2026-12-25
lr_10 と同じもの: 初期値のファイルそのもの（runs/cross_n8_same_conditions_as_n64_20261225/init/ の 2 個。作り直さない。SHA-256 が午後の記録（同じフォルダの json）と同じことを確かめてから使う）、
                  512 ビット、1,000 歩、全部の歩を保存、スレッド 2、読出しの定義（lr_10 の factors・double_numbers、lr_6 の unit・dist2・level_numbers、quat_3 の residual・levels_of）。
lr_10 と違うもの: エンジンに渡す --normalize が none でなく triangle。これだけ。エンジンのプログラムは変えない。
                  packed_lib の run_engine は --normalize none を書き込んであるので使わず、このファイルの run_engine でエンジンを直接呼ぶ（引数の並びは同じ。違いは normalize の値と、実行したコマンドを command.txt に残す点）。
出力: runs/cross_n8_triangle_normalization_20261225/<走行名>/（午後の結果のフォルダには書かない）。
読出し（毎歩。readout.tsv。列の定義は lr_10 の冒頭と同じ）:
  log2_difference_from_the_formula は「正規化なしの式」（u_j′ = Σ_p s_pj u_p u_j u_p、配列 1 は奇数歩で板が入れ替わる）で進めた状態との差。三角形ごとの正規化の式ではないので、判定には使わない。参考の列。
  段の取り出し（log2_share_outside_the_product、h_ の列）は、その式の段を出発に 2 巡。出発点が合わない場合に備えて、最後の 1 巡での変化（log2_change_of_that_share_in_the_last_sweep）を必ず見る。
  追加の列 log2_norm2: 状態の二乗和の log2（大きさ 1 にそろえる前。正規化のもとで大きさがどう動くかを見る）。
乱数は使わない。割り算・平方根は、エンジンの三角形ごとの正規化（指定したもの）と、読出しの中だけ。
使い方: python3 <このファイル> run        2 本を順に走らせる（終わっている分は走らせない）
        python3 <このファイル> read [procs=6]
        python3 <このファイル> form       残った形の読出し（form.tsv）。全部の歩。定義は 12/22 の readout_five_ways と同じ考え方で、大きさ 1 にそろえた状態を倍精度にして、
                                          行 (i)×(j,k)、(j)×(i,k)、(k)×(i,j) の 3 通りの行列の特異値の 2 乗の割合（大きい順に 4 個ずつ。1,0,0,0 が 3 通りとも成り立てば 3 本のベクトルの積）と、
                                          最大の 10^-9 より大きい特異値の数 parts_i, parts_j, parts_k、|値| が最大の 2^-64 以上のマスの数 cells64、その中の最大÷最小 spread
        python3 <このファイル> sha        プログラム・初期値・読出しの SHA-256 を sha256.tsv に書く
"""
import importlib, json, subprocess, sys, time
from multiprocessing import Pool
import mpmath as mp
import numpy as np
L10 = importlib.import_module("lr_10_n8_array_1_times_the_level_of_left_frame_right_phase_same_conditions_as_the_n64_long_run_engine_and_readout_every_step_20261225")
L6 = L10.L6; PK = L10.PK; Q3 = L10.Q3; lg = L10.lg; NORMALIZE = "triangle"; STATE, PREC, STEPS, THREADS, CASES = L10.STATE, L10.PREC, L10.STEPS, L10.THREADS, L10.CASES
INIT = L10.OUT / "init"; OUT = L10.OUT.parent / "cross_n8_triangle_normalization_20261225"; HERE = PK.EXE.parent


def check_init(name):
    """初期値のファイルの SHA-256 が、午後に作ったときの記録と同じこと"""
    p = INIT / f"{name}.tri2"; rec = json.loads((INIT / f"{name}.json").read_text())["sha256"]; now = PK.sha(p); assert now == rec, (name, now, rec); return p, now


def run_engine(init, d):
    f = d / "done.json"
    if not f.exists():
        d.mkdir(parents=True, exist_ok=True); cmd = [str(PK.EXE), "--normalize", NORMALIZE, "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS), "--init-file", str(init), "--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join("./" + str(__import__("pathlib").Path(c).relative_to(HERE)) if c.startswith(str(HERE)) else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n")
        t0 = time.time(); r = subprocess.run(cmd, capture_output=True, text=True); sec = time.time() - t0
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:]); assert r.returncode == 0, r.stderr[-800:]
        q = json.loads((d / "run_meta.json").read_text()); st = sorted((d / "states").glob("*.tri2")); assert len(st) == STEPS + 1 and q["final_tau"] == STEPS, (len(st), q["final_tau"])
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{PK.sha(p)}" for p in st) + "\n")
        f.write_text(json.dumps(dict(N=q["N"], normalize=NORMALIZE, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=THREADS, sec=q["elapsed_sec"], wall_sec=sec, init_sha256=PK.sha(init), init_sha256_equals_the_record_of_lr_10=True, state_tau_0_sha256=PK.sha(st[0]), engine_sha256=PK.sha(PK.EXE.with_suffix(".cpp"))), indent=1))
    return json.loads(f.read_text())


def run(name):
    init, h = check_init(name); r = run_engine(init, OUT / name); print(name, "init_sha256", h, "final_tau", r["final_tau"], r["stopped"], f"{r['sec']:.1f} s", flush=True)


def read_one(args):
    name, tau, U = args; d = OUT / name; wp = PREC + 64; mp.mp.prec = wp; f = lambda t: d / "states" / f"state_tau_{t:06d}.tri2"; T = PK.read_state(f(tau), wp); mp.mp.prec = wp; Tu = L6.unit(T); F = L10.factors(U, tau, wp); row = dict(tau=tau)
    row["log2_norm2"] = lg(sum(v * v for v in T.flat))
    row["log2_difference_from_the_formula"] = lg(Q3.residual(T, Q3.product(F))[0]); G, out, chg = Q3.levels_of(T, F, 1); row["log2_share_outside_the_product"] = lg(out); row["log2_change_of_that_share_in_the_last_sweep"] = lg(chg)
    for back in (1, 2):
        row[f"log2_move{back}"] = lg(L6.dist2(Tu, L6.unit(PK.read_state(f(tau - back), wp)))) if tau - back >= 0 else "none"; mp.mp.prec = wp
    v = L6.level_numbers(G[1]); row.update({f"h_x{i + 1}": v[i] for i in range(4)}); row["h_log2_com"] = v[4]; row["h_log2_sym"] = v[5]
    row.update(L10.double_numbers(np.array([float(x) for x in Tu.flat]).reshape(8, 8, 8))); return row


def read(name, procs):
    d = OUT / name; Us = L6.formula_levels(STATE, STEPS, PREC + 64)
    with Pool(procs) as pool:
        rows = pool.map(read_one, [(name, t, Us[t]) for t in range(STEPS + 1)], chunksize=8)
    H = list(rows[0]); (d / "readout.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); print(name, "read", len(rows), "states", flush=True)


def form_one(args):
    name, tau = args; wp = PREC + 64; mp.mp.prec = wp; Tu = L6.unit(PK.read_state(OUT / name / "states" / f"state_tau_{tau:06d}.tri2", wp)); A = np.array([float(x) for x in Tu.flat]).reshape(8, 8, 8); a = np.abs(A); big = a[a >= a.max() * 2.0 ** -64]; row = dict(tau=tau, cells64=big.size, spread=f"{big.max() / big.min():.9g}")
    for nm, ax in (("i", (0, 1, 2)), ("j", (1, 0, 2)), ("k", (2, 0, 1))):
        sv = np.linalg.svd(A.transpose(ax).reshape(8, 64), compute_uv=False); row[f"parts_{nm}"] = int((sv > 1e-9 * sv[0]).sum()); q = sv ** 2 / (sv ** 2).sum(); row.update({f"{nm}{n + 1}": f"{q[n]:.9g}" for n in range(4)})
    return row


def form(name, procs):
    with Pool(procs) as pool:
        rows = pool.map(form_one, [(name, t) for t in range(STEPS + 1)], chunksize=16)
    H = list(rows[0]); (OUT / name / "form.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); print(name, "form", len(rows), "states", flush=True)


def sha():
    root = HERE; fs = [HERE / __file__.split("/")[-1], PK.EXE.with_suffix(".cpp")] + [INIT / f"{n}.tri2" for n in CASES] + sorted(p for n in CASES for p in (OUT / n).glob("*") if p.is_file()) + sorted((OUT / "logs").glob("*"))
    (OUT / "sha256.tsv").write_text("".join(f"{PK.sha(p)}  {p.relative_to(root)}\n" for p in fs if p.name != "sha256.tsv")); print("sha256.tsv", len(fs), "files", flush=True)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "sha":
        sha(); sys.exit(0)
    for name in CASES:
        if sys.argv[1] == "run":
            run(name)
        elif sys.argv[1] == "form":
            form(name, next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 6))
        else:
            assert sys.argv[1] == "read"; read(name, next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 6))
