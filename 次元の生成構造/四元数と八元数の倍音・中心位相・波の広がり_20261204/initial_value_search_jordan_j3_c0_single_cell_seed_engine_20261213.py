#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""初期値探索：J_3(K) の結晶 c0 に、1 マスの種を足して多倍長エンジンで進める。マスを網羅する（2026-12-13）。

背景：N=512 の走行は O8⊗O8⊗(O8 + ε E(0,1,0)) で、種を全区画に均一に置いている。Tri は積の形を保つので、
均一な置き方は厳密には「(土台 + 種) の因子 1 個」と「種なしの因子」が別々に進むだけである。そこで因子 1 個で、
土台 c0 のどのマスに種を置くと形が残るかを、マスを全部（--cells all）または入れ替えの代表だけ（--cells reps）試す。

初期値：T = c0 + ε E(i,j,k)。c0 は J_3(K) の構造テンソル（トレース形式で正規直交な基底）のトレース 0 部分。
  ★ c0 の成分には √2 が入る。エンジンは有理数しか読めないので、√2 を 2^-600 の精度の有理数に丸めて置く。
     エンジン自身が毎歩 512 ビットに丸めるので誤差の大きさは同じ程度だが、初期値そのものが厳密でない点が
     八元数の表の走行と違う。木原さんの了解（2026-12-13）を得て行っている。
エンジン：unified_engine_v2/bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine（N=512 の走行と同じもの、変更なし）。
          512 ビット、1 スレッド、κ = 1（Tri だけ）。正規化・割り算・乱数なし。

対照：種なしの c0（丸めた √2 だけで形が保たれるか）、種なしの c（単位元込み。厳密な 5 変数の写像の結果と比べる）。

読出し（状態は変えない。保存した状態を、その状態の最大の成分で割ってから倍精度で読む）：
  w_c0、w_eee、w_ePi1〜3：c0 と、単位元の 4 成分への射影の 2 乗の割合。w_rest = 残り（向きを選ぶ成分）。
  gram1〜3：脚 1、2、3 のグラム行列（残りの 2 脚で縮約）の固有値を、和が 1 になるように並べたもの。
            全部等しければ向きが読めない。分かれ方が「どの向きが立っているか」を表す。

使い方：
  python3 initial_value_search_jordan_j3_c0_single_cell_seed_engine_20261213.py --dk 1 --cells all
  （--dk 1|2|4|8、--cells all|reps、--steps、--eps は分数をカンマ区切り、--signs 1 か 1,-1）
  --controls-only：対照（種なし）だけ。--cell-list "i,j,k,s;…" --tag 名前：指定したマスだけ。
出力：results/initial_value_search_jordan_j3_c0_single_cell_seed_engine_20261213_dK<d>_<cells>.tsv（保存した歩ごと）、
      …_summary.tsv（1 走行 1 行）、….txt（まとめ）。エンジンの生の出力は --work（既定は一時フォルダ）に置き、読んだら消す。
"""
import argparse
import hashlib
import itertools
import math
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time
from fractions import Fraction

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402
from initial_value_search_jordan_j3_no_seed_20261213 import build  # noqa: E402

ENGINE = HERE / "unified_engine_v2" / "bigexp_v0_3_sparse_fullsave" / "tri_bigexp_sparse_fullsave_engine"
RESDIR = HERE / "results"
STEM = "initial_value_search_jordan_j3_c0_single_cell_seed_engine_20261213"
PREC = 512
SQRT2_BITS = 600
SQRT2 = Fraction(math.isqrt(2 << (2 * SQRT2_BITS)), 1 << SQRT2_BITS)      # √2 を下から 2^-600 の精度で
SAVE = [0, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000]


def base_arrays(dK):
    """c0 と c の成分（Fraction、√2 は丸めた有理数）、倍精度の射影用の配列、基底の名前。"""
    A, B, e, n = build(dK)
    d = np.eye(n, dtype=np.int64)
    eee = np.einsum("i,j,k->ijk", e, e, e)
    legs = [np.einsum("i,jk->ijk", e, d), np.einsum("j,ik->ijk", e, d), np.einsum("k,ij->ijk", e, d)]
    c0A = 9 * A - 12 * sum(legs) + 8 * eee                    # 36 c0 の有理部分。√2 の部分は 9B
    c0, c = {}, {}
    for idx in itertools.product(range(n), repeat=3):
        v0 = Fraction(int(c0A[idx]), 36) + Fraction(int(B[idx]), 4) * SQRT2
        v = Fraction(int(A[idx]), 4) + Fraction(int(B[idx]), 4) * SQRT2
        if v0 != 0:
            c0[idx] = v0
        if v != 0:
            c[idx] = v
    s2 = math.sqrt(2.0)
    c0f = c0A / 36.0 + B * s2 / 4.0
    Pi = [l - eee / 3.0 for l in legs]
    proj = {"eee": eee.astype(float), "ePi1": Pi[0], "ePi2": Pi[1], "ePi3": Pi[2], "c0": c0f}
    proj = {k: v / np.linalg.norm(v) for k, v in proj.items()}
    names = [f"E{i + 1}" for i in range(3)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        names += [f"X{i + 1}{j + 1}.{a}" for a in range(dK)]
    return c0, c, proj, names, n


def perm_map(dK, n, sigma):
    """行と列の番号の入れ替え σ（置換行列での共役＝自己同型）が基底に引き起こす、符号付きの入れ替え。"""
    pos = {("d", i): i for i in range(3)}
    q = 3
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for a in range(dK):
            pos[("o", i, j, a)] = q
            q += 1
    tgt, sgn = [0] * n, [1] * n
    for key, p in pos.items():
        if key[0] == "d":
            tgt[p] = pos[("d", sigma[key[1]])]
        else:
            _, i, j, a = key
            si, sj = sigma[i], sigma[j]
            if si < sj:
                tgt[p] = pos[("o", si, sj, a)]
            else:                                              # (sj,si) の成分は共役：虚の単位は符号が変わる
                tgt[p] = pos[("o", sj, si, a)]
                sgn[p] = 1 if a == 0 else -1
    return tgt, sgn


def cell_orbits(dK, n, c0):
    """マスを、行列の番号の入れ替え 6 通りと、脚 1・3 の入れ替え（Tri が同じ結果を返す）でまとめる。
    種の符号は入れ替えで変わりうるので、(マス, 符号) の組で軌道を作る。c0 がこの入れ替えで変わらないことも確かめる。"""
    maps = [perm_map(dK, n, s) for s in itertools.permutations(range(3))]
    for tgt, sgn in maps:
        for (i, j, k), v in c0.items():
            assert c0.get((tgt[i], tgt[j], tgt[k]), 0) == sgn[i] * sgn[j] * sgn[k] * v, "c0 is not invariant"
    for (i, j, k), v in c0.items():
        assert c0.get((k, j, i), 0) == v
    seen, reps = {}, []
    for cell in itertools.product(range(n), repeat=3):
        for s0 in (1, -1):
            if (cell, s0) in seen:
                continue
            orb = set()
            for tgt, sgn in maps:
                i, j, k = cell
                img = (tgt[i], tgt[j], tgt[k])
                s = s0 * sgn[i] * sgn[j] * sgn[k]
                orb.add((img, s))
                orb.add(((img[2], img[1], img[0]), s))
            for o in orb:
                seen[o] = (cell, s0)
            reps.append((cell, s0, len(orb)))
    return reps, seen


def run_engine(work, init_entries, n, steps):
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    init = work / "init.tri2"
    tbio.write_bigexp_state_dec(str(init), n, init_entries, E=0, tau=0, prec_bits=PREC)
    save = [t for t in SAVE if t <= steps]
    args = [str(ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(steps), "--threads", "1",
            "--save-steps", ",".join(map(str, save)), "--out-dir", str(work / "out")]
    with open(work / "stdout.txt", "w") as so, open(work / "stderr.txt", "w") as se:
        r = subprocess.run(args, stdout=so, stderr=se)
    if r.returncode != 0:
        raise SystemExit(f"engine failed: {work}\n" + (work / "stderr.txt").read_text()[-2000:])
    return save, hashlib.sha256(init.read_bytes()).hexdigest()


def read_state(path, n):
    st = tbio.load_bigexp_state_mpmath(str(path))
    ent = st["entries"]
    T = np.zeros((n, n, n))
    if not ent:
        return T, 0
    emax = max(e for (m, e) in ent.values() if m != 0)
    for idx, (m, e) in ent.items():
        if m != 0 and e - emax > -1070:
            T[idx] = math.ldexp(float(m), e - emax)            # 読出しのためだけの割り算（2 のべき）
    return T, len(ent)


def readout(T, proj):
    nrm2 = float(np.sum(T * T))
    if nrm2 == 0:
        return None
    w = {k: float(np.sum(T * v)) ** 2 / nrm2 for k, v in proj.items()}
    w["rest"] = max(0.0, 1.0 - sum(w.values()))
    U = T / math.sqrt(nrm2)
    grams = [np.einsum("ipq,rpq->ir", U, U), np.einsum("pjq,prq->jr", U, U), np.einsum("pqk,pqr->kr", U, U)]
    ev = [np.sort(np.linalg.eigvalsh(g))[::-1] for g in grams]
    return w, ev


def pattern(ev):
    """固有値の分かれ方。相対 1e-6 以内を同じとして、大きい順に重複度を並べる（0 に近いものは z を付ける）。"""
    out, i, n = [], 0, len(ev)
    top = ev[0] if ev[0] > 0 else 1.0
    while i < n:
        j = i
        while j + 1 < n and abs(ev[j + 1] - ev[i]) <= 1e-6 * top:
            j += 1
        out.append(f"{j - i + 1}" + ("z" if ev[i] < 1e-9 * top else ""))
        i = j + 1
    return "+".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dk", type=int, required=True, choices=(1, 2, 4, 8))
    ap.add_argument("--cells", default="reps", choices=("all", "reps"))
    ap.add_argument("--steps", type=int, default=1000)
    ap.add_argument("--eps", default="1/640000")
    ap.add_argument("--signs", default="1,-1")
    ap.add_argument("--work", default=None)
    ap.add_argument("--limit", type=int, default=0, help="試験用：最初の何本かだけ走らせる")
    ap.add_argument("--cell-list", default="", help="マスと符号を指定して走らせる：i,j,k,s;i,j,k,s;…（--tag で出力名を付ける）")
    ap.add_argument("--controls-only", action="store_true", help="対照（種なしの c0 と c）だけを走らせる")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    t0 = time.time()
    c0, c, proj, names, n = base_arrays(a.dk)
    reps, seen = cell_orbits(a.dk, n, c0)
    eps_list = [Fraction(s) for s in a.eps.split(",")]
    signs = [int(s) for s in a.signs.split(",")]
    work_root = pathlib.Path(a.work) if a.work else pathlib.Path(tempfile.mkdtemp(prefix="jordan_cell_seed_"))
    tag = f"dK{a.dk}_{a.tag or ('controls' if a.controls_only else 'list' if a.cell_list else a.cells)}"
    lines = [f"# {STEM}.py --dk {a.dk} --cells {a.cells} --steps {a.steps} --eps {a.eps} --signs {a.signs}",
             f"# 次元 n = {n}、c0 の 0 でない成分 {len(c0)} 個、√2 は 2^-{SQRT2_BITS} の精度の有理数、エンジン {PREC} ビット",
             f"# マス {n ** 3} 個 × 符号 2 通りは、行列の番号の入れ替えと脚 1・3 の入れ替えで {len(reps)} 組にまとまる"]
    print("\n".join(lines), flush=True)

    jobs = [("control_c0_no_seed", None, None, None), ("control_c_with_unit_no_seed", None, None, None)]
    if a.controls_only:
        cells = []
    elif a.cell_list:
        cells = []
        for item in a.cell_list.split(";"):
            i, j, k, sg = (int(x) for x in item.split(","))
            cells.append(((i, j, k), sg))
    elif a.cells == "all":
        cells = [(cell, s) for cell in itertools.product(range(n), repeat=3) for s in signs]
    else:
        cells = [(cell, s) for (cell, s, _) in reps if s in signs]
    for cell, s in cells:
        for eps in eps_list:
            jobs.append(("seed", cell, s, eps))
    if a.limit:
        jobs = jobs[:a.limit + 2]

    step_rows, sum_rows = [], []
    for q, (kind, cell, s, eps) in enumerate(jobs):
        if kind == "control_c0_no_seed":
            ent = dict(c0)
        elif kind == "control_c_with_unit_no_seed":
            ent = dict(c)
        else:
            ent = dict(c0)
            ent[cell] = ent.get(cell, Fraction(0)) + s * eps
        work = work_root / f"job_{q:05d}"
        save, sha = run_engine(work, ent, n, a.steps)
        first_half, last = None, None
        for tau in save:
            p = work / "out" / "states" / f"state_tau_{tau:06d}.tri2"
            if not p.exists():
                break
            T, nz = read_state(p, n)
            ro = readout(T, proj)
            if ro is None:
                step_rows.append([kind, cell, s, eps, tau, nz] + ["zero"])
                last = (tau, None, None, nz)
                break
            w, ev = ro
            if first_half is None and w["c0"] < 0.5:
                first_half = tau
            last = (tau, w, ev, nz)
            step_rows.append([kind, cell, s, eps, tau, nz] + [f"{w[k]:.6e}" for k in ("c0", "eee", "ePi1", "ePi2", "ePi3", "rest")]
                             + [pattern(e) for e in ev] + [",".join(f"{x:.6f}" for x in e) for e in ev])
        tau, w, ev, nz = last
        label = "-" if cell is None else "(" + ",".join(names[x] for x in cell) + ")"
        basev = "-" if cell is None else f"{float(c0.get(cell, 0)):+.6f}"
        orbit = "-" if cell is None else str(seen[(cell, s)])
        sum_rows.append([kind, cell, label, s, eps, basev, orbit, sha[:16], first_half, tau, nz]
                        + ([f"{w[k]:.6e}" for k in ("c0", "eee", "ePi1", "ePi2", "ePi3", "rest")] + [pattern(e) for e in ev]
                           if w else ["zero"]))
        shutil.rmtree(work)
        if q < 4 or q % 50 == 0:
            print(f"  job {q + 1}/{len(jobs)} {kind} {label} s={s} eps={eps} → c0<0.5 at {first_half}, last tau {tau}, "
                  f"{'w_c0=%.3e w_rest=%.3e' % (w['c0'], w['rest']) if w else 'zero'}  ({time.time() - t0:.0f}s)", flush=True)

    RESDIR.mkdir(exist_ok=True)
    with open(RESDIR / f"{STEM}_{tag}.tsv", "w") as f:
        f.write("kind\tcell\tsign\teps\ttau\tnz\tw_c0\tw_eee\tw_ePi1\tw_ePi2\tw_ePi3\tw_rest\tgram1_pattern\tgram2_pattern\tgram3_pattern\tgram1\tgram2\tgram3\n")
        for r in step_rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    with open(RESDIR / f"{STEM}_{tag}_summary.tsv", "w") as f:
        f.write("kind\tcell\tcell_label\tsign\teps\tc0_value_at_cell\torbit_representative\tinit_sha256_16\tfirst_tau_w_c0_below_half\tlast_tau\tnz_last\t"
                "w_c0\tw_eee\tw_ePi1\tw_ePi2\tw_ePi3\tw_rest\tgram1_pattern\tgram2_pattern\tgram3_pattern\n")
        for r in sum_rows:
            f.write("\t".join(str(x) for x in r) + "\n")

    # まとめ：終わり方ごとに数える
    lines.append("")
    lines.append("対照：")
    for r in sum_rows[:2]:
        lines.append(f"  {r[0]}：c0 の割合が 0.5 を切った最初の保存歩 {r[8]}、最後の歩 {r[9]}、" + "、".join(str(x) for x in r[11:]))
    groups = {}
    for r in sum_rows[2:]:
        if r[11] == "zero":
            key = ("全部 0", "-", "-", "-", "-")
        else:
            wc0, wrest = float(r[11]), float(r[16])
            dom = max(("c0", "eee", "ePi1", "ePi2", "ePi3", "rest"), key=lambda k: float(r[11 + ("c0", "eee", "ePi1", "ePi2", "ePi3", "rest").index(k)]))
            key = (f"最後に最大の成分 {dom}", f"c0 が半分を切る歩 {r[8]}", r[17], r[18], r[19])
        groups.setdefault((str(r[4]),) + key, []).append(r)
    lines.append("")
    lines.append(f"種を足した走行 {len(sum_rows) - 2} 本を、(ε、最後に最大の成分、c0 が半分を切る歩、グラムの分かれ方 脚1/脚2/脚3) でまとめる：")
    for key in sorted(groups, key=lambda k: (k[0], -len(groups[k]))):
        g = groups[key]
        ex = "、".join(f"{r[2]}{'+' if r[3] > 0 else '-'}" for r in g[:6]) + (" …" if len(g) > 6 else "")
        wr = [float(r[16]) for r in g if r[11] != "zero"]
        wc = [float(r[11]) for r in g if r[11] != "zero"]
        lines.append(f"  ε={key[0]}｜{key[1]}｜{key[2]}｜{key[3]} / {key[4]} / {key[5]}｜{len(g)} 本"
                     + (f"｜w_c0 {min(wc):.3e}〜{max(wc):.3e}、w_rest {min(wr):.3e}〜{max(wr):.3e}" if wr else "") + f"｜例：{ex}")
    lines.append("")
    lines.append(f"所要 {time.time() - t0:.1f} 秒")
    (RESDIR / f"{STEM}_{tag}.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[3:]), flush=True)
    if not a.work:
        shutil.rmtree(work_root, ignore_errors=True)


if __name__ == "__main__":
    main()
