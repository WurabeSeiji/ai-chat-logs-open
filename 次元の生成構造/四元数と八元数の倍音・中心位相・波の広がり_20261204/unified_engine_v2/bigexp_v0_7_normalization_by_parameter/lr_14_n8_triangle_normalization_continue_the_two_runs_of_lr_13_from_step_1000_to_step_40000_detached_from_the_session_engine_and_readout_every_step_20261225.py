#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 14：その 13（lr_13、N = 8、三角形ごとの正規化）の 2 本を、保存済みの 1,000 歩目の状態から 40,000 歩目まで続ける。走行も読出しもセッションから切り離して動かす。2026-12-25
理由: 1,000 歩では走りきっていなかった（種なしは 745〜756 歩で形が変わって寄っている途中、種ありは 2 歩前との差が 2^-49 で縮まなくなりゆっくり増えている）。12/22 の三角形ごとの記録と同じ 40,000 歩まで見る。
lr_13 と同じもの: エンジン v0_7（プログラムは変えない）、--normalize triangle、512 ビット、スレッド 2、全部の歩を保存、読出しの定義（lr_13 の read_one・form_one と同じ列）。
続け方: エンジンに --init-file として lr_13 の走行の states/state_tau_001000.tri2 をそのまま渡す（写しを作らない）。状態ファイルは持っている桁を全部書いてある（# MANTISSA_FULL_LIMBS 1）ので、0 歩から通しで走らせたのと同じ値になる。
        確認として、エンジンが出発の歩（1,000 歩目）を書き直したファイルの SHA-256 が、元のファイルと同じことを resume_check.json に書く。違えば止まる。
出力: runs/cross_n8_triangle_normalization_20261225/<走行名>__tau_001000_to_040000/（lr_13 の 0〜1,000 歩のフォルダには書かない）。
      readout.tsv と form.tsv は 1,000 歩目から 40,000 歩目まで（1,000 歩目の行は lr_13 の表と重なる。1 歩前・2 歩前の状態が 1,000 歩より前のときは lr_13 のフォルダから読む）。
読出しの注意（lr_13 と同じ）: log2_difference_from_the_formula は正規化なしの式との差で、判定に使わない。段の取り出しはその式の段を出発に 2 巡で、最後の 1 巡での変化の列を必ず見る。
乱数は使わない。割り算・平方根は、エンジンの三角形ごとの正規化（指定したもの）と、読出しの中だけ。
使い方（セッションから切り離して起動する）:
  nohup python3 <このファイル> all [procs=3] > runs/cross_n8_triangle_normalization_20261225/logs/continue_to_40000.txt 2>&1 &
  all = 2 本について順に、走行 → readout.tsv → form.tsv、最後に sha256_continued.tsv。終わっている段階は飛ばす。
"""
import importlib, json, os, signal, subprocess, sys, time
from multiprocessing import Pool
import mpmath as mp
import numpy as np
L13 = importlib.import_module("lr_13_n8_the_same_two_initial_values_as_lr_10_run_with_the_triangle_normalization_engine_and_readout_every_step_20261225")
L10 = L13.L10; L6 = L13.L6; PK = L13.PK; Q3 = L13.Q3; lg = L13.lg; OUT = L13.OUT; HERE = L13.HERE; NORMALIZE, STATE, PREC, THREADS, CASES = L13.NORMALIZE, L13.STATE, L13.PREC, L13.THREADS, L13.CASES; TAU0, TAU1 = L13.STEPS, 40000
cont = lambda name: OUT / f"{name}__tau_{TAU0:06d}_to_{TAU1:06d}"
state = lambda name, t: (cont(name) if t >= TAU0 else OUT / name) / "states" / f"state_tau_{t:06d}.tri2"
rel = lambda p: "./" + str(p.relative_to(HERE))


def run(name):
    d = cont(name); f = d / "done.json"; init = OUT / name / "states" / f"state_tau_{TAU0:06d}.tri2"
    if not f.exists():
        d.mkdir(parents=True, exist_ok=True); h0 = PK.sha(init); cmd = [str(PK.EXE), "--normalize", NORMALIZE, "--prec", str(PREC), "--steps", str(TAU1 - TAU0), "--save-steps", f"{TAU0}..{TAU1}", "--threads", str(THREADS), "--init-file", str(init), "--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join(rel(__import__("pathlib").Path(c)) if c.startswith(str(HERE)) else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n")
        t0 = time.time(); r = subprocess.run(cmd, capture_output=True, text=True); sec = time.time() - t0
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:]); assert r.returncode == 0, r.stderr[-800:]
        q = json.loads((d / "run_meta.json").read_text()); st = sorted((d / "states").glob("*.tri2")); assert len(st) == TAU1 - TAU0 + 1 and q["final_tau"] == TAU1, (len(st), q["final_tau"])
        h1 = PK.sha(st[0]); (d / "resume_check.json").write_text(json.dumps(dict(start_tau=TAU0, init_file=rel(init), init_sha256=h0, state_rewritten_by_the_engine=rel(st[0]), its_sha256=h1, equal=h0 == h1), indent=1)); assert h0 == h1, (h0, h1)
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{PK.sha(p)}" for p in st) + "\n")
        f.write_text(json.dumps(dict(N=q["N"], normalize=NORMALIZE, prec=q["prec_bits_requested"], start_tau=TAU0, final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=THREADS, sec=q["elapsed_sec"], wall_sec=sec, init_sha256=h0, engine_sha256=PK.sha(PK.EXE.with_suffix(".cpp"))), indent=1))
    r = json.loads(f.read_text()); print(name, "final_tau", r["final_tau"], r["stopped"], f"{r['sec']:.1f} s", flush=True)


def read_one(args):
    name, tau, U = args; wp = PREC + 64; mp.mp.prec = wp; T = PK.read_state(state(name, tau), wp); mp.mp.prec = wp; Tu = L6.unit(T); F = L10.factors(U, tau, wp); row = dict(tau=tau)
    row["log2_norm2"] = lg(sum(v * v for v in T.flat))
    row["log2_difference_from_the_formula"] = lg(Q3.residual(T, Q3.product(F))[0]); G, out, chg = Q3.levels_of(T, F, 1); row["log2_share_outside_the_product"] = lg(out); row["log2_change_of_that_share_in_the_last_sweep"] = lg(chg)
    for back in (1, 2):
        row[f"log2_move{back}"] = lg(L6.dist2(Tu, L6.unit(PK.read_state(state(name, tau - back), wp)))); mp.mp.prec = wp
    v = L6.level_numbers(G[1]); row.update({f"h_x{i + 1}": v[i] for i in range(4)}); row["h_log2_com"] = v[4]; row["h_log2_sym"] = v[5]
    row.update(L10.double_numbers(np.array([float(x) for x in Tu.flat]).reshape(8, 8, 8))); return row


def form_one(args):
    name, tau = args; wp = PREC + 64; mp.mp.prec = wp; Tu = L6.unit(PK.read_state(state(name, tau), wp)); A = np.array([float(x) for x in Tu.flat]).reshape(8, 8, 8); a = np.abs(A); big = a[a >= a.max() * 2.0 ** -64]; row = dict(tau=tau, cells64=big.size, spread=f"{big.max() / big.min():.9g}")
    for nm, ax in (("i", (0, 1, 2)), ("j", (1, 0, 2)), ("k", (2, 0, 1))):
        sv = np.linalg.svd(A.transpose(ax).reshape(8, 64), compute_uv=False); row[f"parts_{nm}"] = int((sv > 1e-9 * sv[0]).sum()); q = sv ** 2 / (sv ** 2).sum(); row.update({f"{nm}{n + 1}": f"{q[n]:.9g}" for n in range(4)})
    return row


def table(name, fn, items, out, procs):
    if out.exists():
        print(name, out.name, "exists", flush=True); return
    t0 = time.time()
    with Pool(procs) as pool:
        rows = pool.map(fn, items, chunksize=32)
    H = list(rows[0]); tmp = out.with_suffix(".tsv.incomplete"); tmp.write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); tmp.rename(out); print(name, out.name, len(rows), "states", f"{time.time() - t0:.0f} s", flush=True)


def sha():
    fs = [HERE / __file__.split("/")[-1], PK.EXE.with_suffix(".cpp")] + sorted(p for n in CASES for p in cont(n).glob("*") if p.is_file())
    (OUT / "sha256_continued.tsv").write_text("".join(f"{PK.sha(p)}  {p.relative_to(HERE)}\n" for p in fs)); print("sha256_continued.tsv", len(fs), "files", flush=True)


if __name__ == "__main__":
    assert sys.argv[1] == "all"; procs = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 3)
    try:
        os.setsid()
    except OSError:
        pass
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "logs" / "continue_to_40000_pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), flush=True)
    for name in CASES:
        run(name)
    Us = None
    for name in CASES:
        if not (cont(name) / "readout.tsv").exists():
            if Us is None:
                t0 = time.time(); Us = L6.formula_levels(STATE, TAU1, PREC + 64); print("formula levels", f"{time.time() - t0:.0f} s", flush=True)
            table(name, read_one, [(name, t, Us[t]) for t in range(TAU0, TAU1 + 1)], cont(name) / "readout.tsv", procs)
        table(name, form_one, [(name, t) for t in range(TAU0, TAU1 + 1)], cont(name) / "form.tsv", procs)
    sha(); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
