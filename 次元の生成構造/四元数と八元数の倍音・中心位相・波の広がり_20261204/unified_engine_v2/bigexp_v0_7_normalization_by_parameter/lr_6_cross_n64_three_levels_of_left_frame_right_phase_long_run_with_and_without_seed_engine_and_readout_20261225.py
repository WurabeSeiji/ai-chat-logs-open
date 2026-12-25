#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 6：N = 64（段 ⊗ 段 ⊗ 段。段は左に枠・右に位相の 4×4×4）を正式なエンジン v0_7（正規化なし）で長く走らせ、保存された状態を読む。2026-12-25
計画: 実験計画_四元数の十字型_向きを配った初期値が自分から落ち着く形に種を入れて長く走らせる_次の相転移の先まで追う_20261225.md
使い方:
  python3 <このファイル> init <走行>          初期値のファイルを作る（走行の名前は下の CASES）
  python3 <このファイル> run  <走行>          エンジンを走らせる（終わるまで戻らない。途中で止めても、保存済みの状態は残る）
  python3 <このファイル> read <走行> [procs=8] 保存済みの状態を読む（走行の途中でも使える。読んだ歩は rows/ に残し、次は新しい歩だけ読む）
走行（CASES）: <状態>__n64__<種>__<ビット>bit。状態は lr_lib の BS など。種は none か c14（packed_lib の disturb）。歩数・スレッド数は CASES に書く。
初期値: 段 = lr_lib の phases(状態) から作った 4×4×4（板 M_j = L(e_j) R(u_j)）。同じ段を 3 つ掛ける（第 1 段が最下位の桁）。作るときの精度は ビット数 + 128。
保存する歩: 0〜400 は毎歩。そのあとは 10 歩ごとに、その 1 歩前とその歩（409, 410, 419, 420, …）。
式の状態: 段の位相を u_j′ = Σ_p s_pj u_p u_j u_p（証明済み。lr_1）で 2,048 ビットで進め、毎歩 2 のべきで割ったもの。積の規則により、種なしの走行はこの段 3 つの掛け算と一致するはずである。
読出し（rows/tau_<歩>.json に 1 歩ずつ。まとめて readout.tsv）。割り算・平方根は読出しの中だけ。log2 の列は、値が 0 なら -inf。対数の枝は使わない。
 多倍長（ビット数 + 64）で読むもの（1 次の量、または 4×4×4 の段だけの量）:
  log2_difference_from_the_formula   式の状態 Tf との差 |T − a Tf| / |a Tf|（a は内積で決めた倍率）
  log2_sym                            Σ (T[i,j,k] − T[k,j,i])² ÷ Σ T²（板が対称なら 0）
  log2_move1, log2_move2              大きさ 1 にそろえた状態の、1 歩前・2 歩前との差の二乗和（符号をそろえて小さいほう）。前の状態が保存されていなければ none
  log2_share_outside_the_product      取り出した 3 つの段の掛け算 P に対する |T − a P|² / |T|²。段の取り出しは quat_3 と同じ（式の段を出発にして、全部の段を順に取り直すことを 2 巡）
  log2_change_of_that_share_in_the_last_sweep
  段ごと（l = 1, 2, 3）: lx1..lx4 = 段の板の G_ij = tr(M_i M_jᵀ) の固有値の割合（大きい順）、log2_lcom = Σ_ij |M_i M_j − M_j M_i|² ÷ (Σ|M|²)²、log2_lsym = Σ_j |M_j − M_jᵀ|² ÷ Σ|M|²
  cells_zero, hist                    0 のマスの数と、マスの大きさの分布：最大のマスに対する log2 を切り捨てた整数ごとのマスの数（"0:123 -1:456 …"。エンジンの座標に頼る量）
 倍精度で読むもの（N = 64 の全体の 2 次の量。2^-50 より小さい値は読めない。大きさ 1 にそろえてから倍精度に直す）:
  x1..x4, parts                       全体の板 64 枚の G の固有値の割合の上位 4 つと、実質の本数 1 ÷ Σx²
  com                                 全体の Σ_ij |M_i M_j − M_j M_i|² ÷ (Σ|M|²)²
選択が入っている箇所: 固有値の順番（大きい順）。hist の座標。段の分け方（添字の下の桁から 2 ビットずつ）。3 つの添字のうち j を板の番号にしていること。
乱数は使わない。
"""
import importlib, json, os, pathlib, subprocess, sys, time
from multiprocessing import Pool
import mpmath as mp
import numpy as np
PK = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); LR = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225")
Q3 = importlib.import_module("quat_3_run_the_engine_and_read_every_saved_step_quaternion_level_in_the_packed_state_20261225")
OUT = LR.OUT.parent / "cross_n64_long_run_20261225"; N = 64
CASES = {"BS__n64__none__512bit": dict(state="BS", seed="none", prec=512, steps=1000, threads=5), "BS__n64__c14__512bit": dict(state="BS", seed="c14", prec=512, steps=1000, threads=5)}
lg = lambda x: "-inf" if x == 0 else mp.nstr(mp.log(abs(x), 2), 8)


def save_list(steps):
    return sorted(set(list(range(0, min(400, steps) + 1)) + [t + d for t in range(410, steps + 1, 10) for d in (-1, 0)]))


def level_of(U):
    """位相 4 つ → 4×4×4（object の配列）。T[i, j, k] = (L(e_j) R(u_j))[i][k]"""
    M = [LR.plate(j, U[j]) for j in range(4)]; T = np.empty((4, 4, 4), dtype=object)
    for j in range(4):
        for i in range(4):
            for k in range(4):
                T[i, j, k] = M[j][i][k]
    return T


def formula_levels(state, steps, wp):
    """式で進めた段（0 歩目から steps 歩目まで）。2,048 ビットで進め、毎歩 2 のべきで割る"""
    mp.mp.prec = 2048; U = LR.phases(state, 2048); R = []
    for t in range(steps + 1):
        R.append(U)
        if t < steps:
            U = LR.step(U); m = max(abs(v) for u in U for v in u); k = int(mp.floor(mp.log(m, 2))); U = [[mp.ldexp(v, -k) for v in u] for u in U]
    return R


def init(name):
    c = CASES[name]; wp = c["prec"] + 128; mp.mp.prec = wp; H = level_of(LR.phases(c["state"], wp)); T = PK.disturb(Q3.product([H, H, H]), c["seed"], wp); p = OUT / "init" / f"{name}.tri2"; p.parent.mkdir(parents=True, exist_ok=True)
    PK.write_state(p, T, c["prec"]); nz = sum(1 for v in T.flat if v != 0); print(name, "init written; cells not 0:", nz, "of", T.size, "sha256", PK.sha(p), flush=True)
    (OUT / "init" / f"{name}.json").write_text(json.dumps(dict(run=name, cells_not_zero=nz, cells=T.size, sha256=PK.sha(p), built_at_bits=wp, written_at_bits=c["prec"]), indent=1))


def run(name):
    c = CASES[name]; d = OUT / name; d.mkdir(parents=True, exist_ok=True); init_p = OUT / "init" / f"{name}.tri2"; assert init_p.exists() and not (d / "done.json").exists()
    cmd = [str(PK.EXE), "--normalize", "none", "--prec", str(c["prec"]), "--steps", str(c["steps"]), "--save-steps", ",".join(map(str, save_list(c["steps"]))), "--threads", str(c["threads"]), "--init-file", str(init_p), "--out-dir", str(d)]
    (d / "command.txt").write_text(" ".join(x.replace(str(PK.HERE), ".") for x in cmd) + "\n"); t0 = time.time()
    with open(d / "engine_stdout.txt", "w") as so, open(d / "engine_stderr.txt", "w") as se:
        r = subprocess.run(cmd, stdout=so, stderr=se)
    st = sorted((d / "states").glob("*.tri2")); (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{PK.sha(p)}" for p in st) + "\n")
    q = json.loads((d / "run_meta.json").read_text()) if (d / "run_meta.json").exists() else {}
    (d / "done.json").write_text(json.dumps(dict(run=name, returncode=r.returncode, wall_sec=round(time.time() - t0, 1), states=len(st), final_tau=q.get("final_tau"), stopped=q.get("stopped_reason"), sec=q.get("elapsed_sec"), threads=c["threads"], init_sha256=PK.sha(init_p), engine_sha256=PK.sha(PK.EXE.with_suffix(".cpp"))), indent=1))
    print(name, "engine returned", r.returncode, "states", len(st), flush=True)


def unit(T):
    n = mp.sqrt(mp.fsum(v * v for v in T.flat)); return T / n


def dist2(A, B):
    a, b = list(A.flat), list(B.flat); return min(mp.fsum((x - y) ** 2 for x, y in zip(a, b)), mp.fsum((x + y) ** 2 for x, y in zip(a, b)))


def level_numbers(H):
    M = [mp.matrix(H[:, j, :].tolist()) for j in range(4)]; G = mp.matrix(4, 4); tot = mp.fsum(v * v for m in M for v in m)
    for i in range(4):
        for j in range(4):
            G[i, j] = mp.fsum(M[i][r, c] * M[j][r, c] for r in range(4) for c in range(4))
    E = sorted(mp.eigsy(G, eigvals_only=True), reverse=True); com = mp.fsum(v * v for i in range(4) for j in range(4) for v in (M[i] * M[j] - M[j] * M[i])) / tot ** 2; sym = mp.fsum(v * v for m in M for v in (m - m.T)) / tot
    return [mp.nstr(e / mp.fsum(E), 15) for e in E] + [lg(com), lg(sym)]


def read_one(args):
    name, tau = args; c = CASES[name]; d = OUT / name; wp = c["prec"] + 64; mp.mp.prec = wp; f = lambda t: d / "states" / f"state_tau_{t:06d}.tri2"; rp = d / "rows" / f"tau_{tau:06d}.json"
    if rp.exists():
        return json.loads(rp.read_text())
    T = PK.read_state(f(tau), wp); mp.mp.prec = wp; Tu = unit(T); row = dict(tau=tau)
    U = formula_levels(c["state"], tau, wp)[tau]; mp.mp.prec = wp; F = [level_of(U) for _ in range(3)]
    row["log2_difference_from_the_formula"] = lg(Q3.residual(T, Q3.product(F))[0])
    row["log2_sym"] = lg(mp.fsum((Tu[i, j, k] - Tu[k, j, i]) ** 2 for i in range(N) for j in range(N) for k in range(i)) * 2)
    for back in (1, 2):
        row[f"log2_move{back}"] = lg(dist2(Tu, unit(PK.read_state(f(tau - back), wp)))) if tau - back >= 0 and f(tau - back).exists() else "none"; mp.mp.prec = wp
    G, out, chg = Q3.levels_of(T, F, 0); row["log2_share_outside_the_product"] = lg(out); row["log2_change_of_that_share_in_the_last_sweep"] = lg(chg)
    for l in range(3):
        v = level_numbers(G[l]); row.update({f"l{l + 1}_x{i + 1}": v[i] for i in range(4)}); row[f"l{l + 1}_log2_com"] = v[4]; row[f"l{l + 1}_log2_sym"] = v[5]
    big = max(abs(v) for v in T.flat); hist = {}; zero = 0
    for v in T.flat:
        if v == 0:
            zero += 1
        else:
            b = int(mp.floor(mp.log(abs(v) / big, 2))); hist[b] = hist.get(b, 0) + 1
    row["cells_zero"] = zero; row["hist"] = " ".join(f"{b}:{n}" for b, n in sorted(hist.items(), reverse=True))
    A = np.array([float(v) for v in Tu.flat]).reshape(N, N, N); M = np.transpose(A, (1, 0, 2)); Gd = np.einsum("jik,lik->jl", M, M); e = np.sort(np.linalg.eigvalsh(Gd))[::-1]; x = e / e.sum()
    row.update({f"x{i + 1}": f"{x[i]:.12g}" for i in range(4)}); row["parts"] = f"{1 / (x ** 2).sum():.9g}"; s1 = np.einsum("jab,lbc->jlac", M, M); com = ((s1 - np.transpose(s1, (1, 0, 2, 3))) ** 2).sum() / (M ** 2).sum() ** 2; row["com"] = f"{com:.9g}"
    rp.write_text(json.dumps(row)); return row


def read(name, procs):
    d = OUT / name; (d / "rows").mkdir(parents=True, exist_ok=True); now = time.time(); done = (d / "done.json").exists()
    taus = sorted(int(p.stem.split("_")[-1]) for p in (d / "states").glob("*.tri2") if done or now - p.stat().st_mtime > 120)
    with Pool(procs) as pool:
        rows = pool.map(read_one, [(name, t) for t in taus], chunksize=1)
    H = list(rows[0]); (d / "readout.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); print(name, "read", len(rows), "states; last tau", taus[-1], flush=True)


if __name__ == "__main__":
    what, name = sys.argv[1], sys.argv[2]; OUT.mkdir(parents=True, exist_ok=True); assert name in CASES
    if what == "init":
        init(name)
    elif what == "run":
        run(name)
    else:
        assert what == "read"; read(name, next((int(a[6:]) for a in sys.argv[3:] if a.startswith("procs=")), 8))
