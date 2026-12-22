#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：粒（向かい合う 1 組の塊、四元数の 4 枚の板）に薄い残りを加えた 675 本の傾向調べ。減衰なし。2026-12-22
条件（全部の組み合わせ 5 × 3 × 5 × 3 × 3 = 675 本）:
  置き方 layout : one0（粒 1 つ、位相 0）、one1（粒 1 つ、帰りの位相 cos 3/5）、apart2（(0,1)(2,3)、帰りの位相 cos 3/5 と cos 5/13）、
                  share2（(0,1)(1,2)、同じ位相）、ring3（(0,1)(1,2)(2,0)、帰りの位相 cos 3/5, 5/13, 8/17）
  残りの場所 place : in（粒の塊の中だけ）、out（それ以外だけ）、both
  残りの濃さ level : 2^-6, 2^-8, 2^-10, 2^-12, 2^-14（全体の大きさ 1 に対する、1 成分あたりの大きさ。N が大きいと残りの総量は増える）
  空き room : 粒が使わない位置の数 1, 3, 7。板は 4 枚＋空の 1 枚
  模様 form : cos(√a n)、a = 2, 3, 5（n は成分の番号。乱数なし）
写像: T → Tri(T) を毎歩大きさ 1 にそろえる（比は変わらない）。ln R は、R_0 = 1/√g_0（最初の歩でつり合う大きさ）から ln R' = 3 ln R + ln g で別に残し、
  |ln R| > 1 になった最初の歩だけを書く（そのあとは 0 か無限大へ向かう）。
寿命: 粒の塊の強さの割合、または粒の外の割合が、始めの粒だけの値（粒ごと 1/個数、外 0）から 0.02 を超えて外れた最初の歩。始めから外れていれば 0。5,000 歩で外れなければ「>5000」。
壊れたあと 1,000 歩まで続けて終わりの形を読む: static（1 歩の変化 < 1e-9）、two（2 歩の変化 < 1e-9）、moving（どちらでもない）。
  残った粒の数（強さの割合 > 0.1 の、もとの粒の数）、割合 10^-3 以上の塊の数、g。
注意: 倍精度なので、行き着く形の細かい中身は丸めで変わりうる。見るのは傾向である。
出力: results/<このファイル名>.tsv、.txt
"""
import importlib.util, itertools, multiprocessing as mpx, os, pathlib, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("t", HERE / "run_three_pairs_of_blocks_with_quaternion_unit_plates_on_a_triangle_a_chain_or_apart_two_body_and_three_body_phases_with_and_without_damping_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
A, B, C = np.arccos(3 / 5), np.arccos(5 / 13), np.arccos(8 / 17)
LAY = {"one0": (((0, 1),), (0,)), "one1": (((0, 1),), (A,)), "apart2": (((0, 1), (2, 3)), (A, B)),
       "share2": (((0, 1), (1, 2)), (A, A)), "ring3": (((0, 1), (1, 2), (2, 0)), (A, B, C))}
PLACE, LEVEL, ROOM, FORM = ("in", "out", "both"), (6, 8, 10, 12, 14), (1, 3, 7), (2, 3, 5)
LIM, AFTER = 5000, 1000


def tri(M):
    return np.einsum("pbij,pjk->bik", M[:, None] @ M[None, :], M, optimize=True)


def one(job):
    lay, place, lev, room, form = job
    pairs, back = LAY[lay]; n = max(max(p) for p in pairs) + 1 + room
    M = R.make(pairs, [0] * len(pairs), back, n, 5)
    inside = M != 0
    blk = np.zeros((5, n, n), bool)
    for x, y in pairs:
        blk[0:4, x, y] = blk[0:4, y, x] = True
    # 粒の塊：始めに 0 でない塊（4×4 全体）
    b0 = (M.reshape(5, n, 4, n, 4) ** 2).sum(axis=(2, 4)) > 0
    ins = np.broadcast_to(b0[:, :, None, :, None], (5, n, 4, n, 4)).reshape(M.shape)
    X = np.cos(np.sqrt(form) * np.arange(M.size)).reshape(M.shape)
    if place != "both":
        X = X * (ins if place == "in" else ~ins)
    M = M + 2.0 ** -lev * X; resid = 2.0 ** -lev * np.linalg.norm(X); M /= np.linalg.norm(M)
    share = lambda M: (lambda q: ([q[:4, x, y].sum() + q[:4, y, x].sum() for x, y in pairs], q))((M.reshape(5, n, 4, n, 4) ** 2).sum(axis=(2, 4)))
    life, rstep, lr, kind = None, None, None, None
    t = 0
    while True:
        s, q = share(M)
        if life is None and (max(abs(v - 1 / len(pairs)) for v in s) > .02 or 1 - sum(s) > .02):
            life = t
        x = tri(M); g = np.linalg.norm(x)
        if lr is None:
            lr = -np.log(g) / 2; base = lr
        if rstep is None and abs(lr - base) > 1:
            rstep = t
        if rstep is None:
            lr = 3 * lr + np.log(g)
        x /= g
        d1 = R.dist(x, M)
        end = (life is None and t >= LIM) or (life is not None and t >= life + AFTER)
        if (life is not None and d1 < 1e-9) or end:
            y = tri(x); y /= np.linalg.norm(y)
            kind = "static" if d1 < 1e-9 else ("two" if R.dist(y, M) < 1e-9 else "moving")
            break
        M = x; t += 1
    return (*job, f"{resid:.3e}", life if life is not None else -1, rstep if rstep is not None else -1, t, kind, sum(v > .1 for v in s), int((q > 1e-3).sum()), f"{g:.5f}")


def med(v):
    v = sorted(LIM + 1 if x < 0 else x for x in v); m = v[len(v) // 2]
    return ">5000" if m > LIM else str(m)


def main():
    jobs = list(itertools.product(LAY, PLACE, LEVEL, ROOM, FORM))
    with mpx.Pool(max(1, os.cpu_count() - 2)) as p:
        rows = p.map(one, sorted(jobs, key=lambda j: (-j[3], j)), chunksize=1)
    rows.sort(key=lambda r: jobs.index(r[:5]))
    base = str(HERE / "results" / pathlib.Path(__file__).stem)
    with open(base + ".tsv", "w", encoding="utf-8") as f:
        f.write("layout\tplace\tlevel_minus_log2\troom\tform\tresidue_norm\tlifetime\tstep_R_leaves\tlast_step\tfinal\tpairs_left\tblocks_left\tg_last\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    out = [f"{len(rows)} runs. lifetime = median over the 3 forms (>5000: not broken at step 5000)"]
    for lay in LAY:
        out.append(f"\n{lay}\n  place room | " + "  ".join(f"2^-{l:<4d}" for l in LEVEL))
        for pl in PLACE:
            for ro in ROOM:
                out.append(f"  {pl:5s} {ro:4d} | " + "  ".join(f"{med([r[6] for r in rows if r[0] == lay and r[1] == pl and r[2] == l and r[3] == ro]):>6s}" for l in LEVEL))
    out.append("\nfinal state of the runs that broke (number of runs): layout place | static two moving | pairs left 0/1/2/3 | median blocks left | median g")
    for lay in LAY:
        for pl in PLACE:
            q = [r for r in rows if r[0] == lay and r[1] == pl and r[6] >= 0]
            if q:
                out.append(f"  {lay:7s} {pl:5s} | " + " ".join(str(sum(r[9] == k for r in q)) for k in ("static", "two", "moving")) + " | " + "/".join(str(sum(r[10] == k for r in q)) for k in range(4)) + f" | {sorted(r[11] for r in q)[len(q)//2]} | {sorted(float(r[12]) for r in q)[len(q)//2]:.3f}")
    out.append("\nruns that did not break in 5000 steps: " + ", ".join(f"{lay} {pl} {sum(r[0] == lay and r[1] == pl and r[6] < 0 for r in rows)}/45" for lay in LAY for pl in PLACE))
    out.append("step where R leaves the balance (|ln R - ln R_0| > 1), all runs: smallest, median, largest = " + ", ".join(str(sorted(LIM + 1 if r[7] < 0 else r[7] for r in rows)[i]) for i in (0, len(rows) // 2, -1)) + f"; never: {sum(r[7] < 0 for r in rows)}")
    print("\n".join(out)); pathlib.Path(base + ".txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
