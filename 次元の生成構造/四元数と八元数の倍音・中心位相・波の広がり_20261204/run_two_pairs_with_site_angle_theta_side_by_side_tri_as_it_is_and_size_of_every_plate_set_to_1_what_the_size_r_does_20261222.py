#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：2 つの粒（位置の向きの角 θ）を、Tri のままの系 0 と、板ごとに大きさをそろえる系 R で並べて走らせ、R に載っている効果を見る。2026-12-22
系 0: T → Tri(T)、全体の大きさを 1 にそろえる（比は変わらない）。
系 R: T → Tri(T) のあと、2 番目の添字の板 b ごとに |M_b| = 1 にそろえる（ちょうど 0 の板は 0 のまま）。これは Tri に加えた別の規則であり、対照として使う。正しいとは決めていない。
  割った量 ln|Tri(T)_b| を粒ごとに平均して毎歩残す（系 0 でも同じ量を、始めの大きさを板ごとに測って読む）。
初期値: 同日の run_two_pairs_whose_site_directions_… の plates・both。θ = 60, 75, 85, 90、位相 = 違う（cos 3/5, 5/13）・同じ（どちらも 3/5）、強さ 1:1, 1:1.1, 1:2。
  薄い残り 2^-14 cos(√a n)（a = 2, 3）: none、used（粒の使う板 8 枚だけ、位置は全部）、all（空の板 1 枚も）。系 R では始めも板ごとにそろえるので、強さの違いは消える（残りの大きさの違いだけ残る）。
倍精度、最大 3,000 歩、乱数なし。
読出し: 終わりの状態（static 1 歩で同じ、two 2 歩で同じ、moving）、止まった歩、残った粒の数（系 0。強さの割合 > 10^-3）、終わりの 500 歩の θ_L の範囲、粒の塊が 1 つの向きに乗っている割合の最小（局在）、
  空の板の大きさ（粒の板の平均に対する比）、割った量の粒 1 − 粒 2 の差（1 歩あたり、終わりの 500 歩の平均と最大の絶対値）。
出力: results/<このファイル名>.txt、.tsv
"""
import importlib.util, itertools, multiprocessing as mpx, os, pathlib, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("w", HERE / "run_two_pairs_whose_site_directions_differ_by_an_angle_theta_between_0_and_90_deg_does_theta_move_by_itself_and_do_both_pairs_stay_20261222.py")
W = importlib.util.module_from_spec(sp); sp.loader.exec_module(W)
tri, R, Q = W.tri, W.R, W.Q
STEPS = 3000


def build(th, amp, same):
    M = W.build(np.radians(th), np.radians(th), (1, amp), True)
    if same:                                   # 粒 2 の帰りの位相を粒 1 と同じにする
        x, y = Q.u((1, 0, 0), 5/13, 12/13), Q.u((1, 0, 0), 3/5, 4/5)
        fix = np.kron(np.eye(W.NS), np.linalg.inv(Q.right(x)) @ Q.right(y))
        M[6], M[7] = M[6] @ fix, M[7] @ fix
    return M


def one(job):
    sysn, th, same, amp, res, form = job
    M = build(th, amp, same)
    if res != "none":
        X = 2.0 ** -14 * np.cos(np.sqrt(form) * np.arange(M.size)).reshape(M.shape)
        if res == "used":
            X[8] = 0
        M = M + X
    nb = lambda M: np.sqrt((M ** 2).sum(axis=(1, 2)))
    def norm(M):
        n = nb(M)
        if sysn == "0":
            return M / np.linalg.norm(M), n
        return M / np.where(n > 0, n, 1)[:, None, None], n
    M, _ = norm(M); th_, fr, dl, e8, stop, kind = [], [], [], 0.0, None, "moving"
    for t in range(STEPS + 1):
        n0 = nb(M); x = tri(M); n1 = nb(x)
        with np.errstate(divide="ignore", invalid="ignore"):
            g = np.log(n1[:8] / n0[:8])
        x, _ = norm(x); y, _ = norm(tri(x))
        if t > STEPS - 500 or t < 1:
            s, an, f = W.read_plates(M); th_.append(an[0]); fr.append(f); dl.append(g[:4].mean() - g[4:].mean())
        d1 = np.linalg.norm(np.abs(x) - np.abs(M)) if False else min(np.linalg.norm(x - M), np.linalg.norm(x + M))
        sg = np.sign((y * M).sum(axis=(1, 2))); sg[sg == 0] = 1
        d2 = np.linalg.norm(y * sg[:, None, None] - M)
        if d2 < 1e-10 and stop is None:
            stop = t; kind = "static" if d1 < 1e-9 else "two"
            s, an, f = W.read_plates(M); th_ += [an[0]]; fr += [f]; dl += [g[:4].mean() - g[4:].mean()]
            break
        M = x
    n = nb(M); s = np.array([(n[:4] ** 2).sum(), (n[4:8] ** 2).sum()]); a = np.array(th_[1:]); d = np.array(dl[1:])
    d = d[np.isfinite(d)]
    return (*job, kind, stop if stop is not None else -1, int((s > 1e-3 * s.sum()).sum()), f"{a.min():.1f}..{a.max():.1f}", f"{min(fr[1:]):.3f}", f"{n[8] / n[:8].mean():.1e}",
            f"{d.mean():+.2e}" if len(d) else "-", f"{np.abs(d).max():.2e}" if len(d) else "-")


def main():
    jobs = [(s, th, same, amp, res, f) for th in (60, 75, 85, 90) for same in (False, True) for amp in (1.0, 1.1, 2.0) for res, fs in (("none", (0,)), ("used", (2, 3)), ("all", (2, 3))) for f in fs for s in ("0", "R")]
    with mpx.Pool(max(1, os.cpu_count() - 2)) as p:
        rows = p.map(one, jobs, chunksize=1)
    b = str(HERE / "results" / pathlib.Path(__file__).stem)
    head = "system\ttheta0\tsame_phase\tstrength2\tresidue\tform\tfinal\tstop_step\tpairs_left\ttheta_last500\tmin_direction_share\tempty_plate\tdiff_growth_mean\tdiff_growth_max"
    pathlib.Path(b + ".tsv").write_text(head + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n", encoding="utf-8")
    out = ["theta0 phases strengths residue form || system 0: final(stop step) pairs left, theta in the last 500 steps, direction share || system R: the same, empty plate / used plates, difference of ln(growth) pair 1 - pair 2 (mean, largest)"]
    for a, c in zip(rows[::2], rows[1::2]):
        f = lambda r: f"{r[6]}({r[7]}) {r[8]} {r[9]} {r[10]}"
        out.append(f"  {a[1]:2d} {'same' if a[2] else 'diff'} 1:{a[3]:g} {a[4]:4s} {a[5]} || {f(a)} || {f(c)} {c[11]} {c[12]} {c[13]}")
    out.append("\ncounts: system residue | runs, still moving at 3000, both pairs left (system 0), theta still moving by more than 1 deg, median direction share")
    for s in ("0", "R"):
        for res in ("none", "used", "all"):
            for same in (False, True):
                q = [r for r in rows if r[0] == s and r[4] == res and r[2] == same]
                w = lambda r: (lambda v: v[1] - v[0])([float(z) for z in r[9].split("..")])
                out.append(f"  {s} {res:4s} {'same' if same else 'diff'} | {len(q)} {sum(r[6] == 'moving' for r in q)} {sum(r[8] == 2 for r in q)} {sum(r[6] == 'moving' and w(r) > 1 for r in q)} {sorted(float(r[10]) for r in q)[len(q)//2]:.3f}")
    print("\n".join(out)); pathlib.Path(b + ".txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
