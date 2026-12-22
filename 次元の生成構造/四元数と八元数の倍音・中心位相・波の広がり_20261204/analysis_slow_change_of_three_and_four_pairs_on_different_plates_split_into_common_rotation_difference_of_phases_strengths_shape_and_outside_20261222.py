#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：板だけを分けた粒 3 つ・4 つが 2 歩の往復に落ち着いたように見えたあとの、ごくゆっくりした変化の中身。2026-12-22
同日の run_three_and_four_pairs_… の初期値・乱れ・写像をそのまま使い、偶数歩の状態を読む。乱数なし。
分け方（始めの歩 t0 = 40 からの変化 Δ を、互いに直交する成分に分ける。板の符号の反転は先にそろえる）:
  outside : 粒の塊の外
  shape   : 塊の中で「単位 E_p × 右掛けの四元数」の形から外れる成分（16 成分のうち 12）
  plates  : 同じ粒の 2 枚の板の四元数の食い違い
  size    : 粒ごとの行き・帰りの四元数の大きさ
  common  : 全部の粒が一緒に回る分（2 つの位置の読み方の取り替え x → a x − x b、y → b y − y a。a, b は虚の四元数）
  relative: 残りの回転。粒どうし・行きと帰りの位相差
割合は二乗和の比。合わせて、読み方によらない角（x_n と x_m、y_n と y_m の間の角、x_n y_m の回転角）の動いた量と、向きを変えた回数を書く。
2 歩ごとの変化が t0 のときの 20 倍を超えたら「移り変わり」とし、その直前まで（途中 = 半分の歩、直前 = 10 倍を超えた歩）を読む。
出力: results/<このファイル名>.txt、.tsv
"""
import importlib.util, itertools, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("k", HERE / "run_three_and_four_pairs_on_the_same_two_sites_and_different_plates_axes_of_the_phases_reduced_map_with_a_4x4_matrix_and_long_runs_with_residue_20261222.py")
Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q)
R = Q.R
T0, MAX = 40, 20000
LOOP = [("ijk+fwd", "equal", "in", 14, 3), ("ijk+fwd", "equal", "in", 14, 2), ("ijk+fwd", "graded", "in", 14, 2), ("ijk+fwd", "graded", "out", 14, 2), ("ijk+fwd", "equal", "out", 14, 3),
        ("ijk", "graded", "in", 14, 2), ("ijk", "equal", "out", 14, 5), ("four", "equal", "in", 14, 2), ("four", "equal", "out", 14, 2)]


def start(c, a, pl, l, f):
    xs, ys = Q.CONF[c]; K = len(xs); M = Q.build(xs, ys, (1,) * K if a == "equal" else (1, 1.1, 1.2, 1.3)[:K]); M /= np.linalg.norm(M)
    ins = np.zeros(M.shape, bool)
    for p in range(4 * K):
        i, j = (0, 4) if p % 4 < 2 else (4, 0); ins[p, i:i+4, j:j+4] = True
    M = M + 2.0 ** -l * np.cos(np.sqrt(f) * np.arange(M.size)).reshape(M.shape) * (ins if pl == "in" else ~ins)
    return M / np.linalg.norm(M), ins, K


def quat(M, K):
    """q[n, 向き, 板, 4]"""
    q = np.zeros((K, 2, 2, 4))
    for n in range(K):
        for p in range(4):
            d = 0 if p < 2 else 1; B = M[4*n+p, 0:4, 4:8] if d == 0 else M[4*n+p, 4:8, 0:4]
            q[n, d, p % 2] = [np.sum((R.E[p] @ Q.RM[m]) * B) / 4 for m in range(4)]
    return q


mul = lambda a, b: np.array(R.qmul(a, b))


def split(D, M0, ins, K):
    tot = (D ** 2).sum(); out = {"outside": (D[~ins] ** 2).sum()}
    dq, q0 = quat(D, K), quat(M0, K)
    # E_p R(q) の大きさの二乗は 4|q|²
    out["shape"] = (D[ins] ** 2).sum() - 4 * (dq ** 2).sum()
    m, m0 = dq.mean(axis=2), q0.mean(axis=2)
    out["plates"] = 4 * ((dq - m[:, :, None]) ** 2).sum()
    un = m0 / np.linalg.norm(m0, axis=2, keepdims=True); al = (m * un).sum(axis=2, keepdims=True)
    out["size"] = 8 * (al ** 2).sum(); rot = m - al * un
    # 右掛け R(q1)R(q2) の合成の順：R(q1)R(q2) = R(q2 q1)。位置の回転は塊の両端の右掛けなので x → x a − b x、y → y b − a y
    cols = []
    for s in range(2):
        for k in range(1, 4):
            e = np.eye(4)[k]; v = np.zeros((K, 2, 4))
            for n in range(K):
                v[n, 0] = mul(m0[n, 0], e) if s == 0 else -mul(e, m0[n, 0])
                v[n, 1] = -mul(e, m0[n, 1]) if s == 0 else mul(m0[n, 1], e)
            cols.append(v.ravel())
    A = np.array(cols).T; c = A @ np.linalg.lstsq(A, rot.ravel(), rcond=1e-12)[0]
    out["common"] = 8 * (c ** 2).sum(); out["relative"] = 8 * ((rot.ravel() - c) ** 2).sum()
    return {k: v / tot for k, v in out.items()}, np.sqrt(tot)


def angles(M, K):
    m = quat(M, K).mean(axis=2); m = m / np.linalg.norm(m, axis=2, keepdims=True); d = lambda c: np.degrees(np.arccos(np.clip(c, -1, 1)))
    v = [d(m[a, s] @ m[b, s]) for s in (0, 1) for a, b in itertools.combinations(range(K), 2)]
    return np.array(v + [d(mul(m[a, 0], m[b, 1])[0]) for a in range(K) for b in range(K)])


def main():
    txt, rows = [], ["case\tstep\tchange2\ttotal_change\toutside\tshape\tplates\tsize\tcommon\trelative\tmax_angle_change_deg\tshares"]
    for job in LOOP:
        M, ins, K = start(*job); M0 = None; rec, ang, end = [], [], None
        sh = lambda M: np.array([(M[4*n:4*n+4][ins[4*n:4*n+4]] ** 2).sum() for n in range(K)])
        for t in range(0, MAX, 2):
            if t == T0:
                M0, base = M.copy(), None
            y = Q.tri(M); y /= np.linalg.norm(y); y = Q.tri(y); y /= np.linalg.norm(y)
            sg = np.sign((y * M).sum(axis=(1, 2))); sg[sg == 0] = 1
            ch = np.linalg.norm(y * sg[:, None, None] - M)
            if t >= T0:
                base = base or ch
                rec.append((t, ch, M.copy() if t % 20 == 0 or t < T0 + 40 else None)); ang.append(angles(M, K))
                if ch > 20 * base or ch < 1e-13:
                    end = t; break
            M = y * sg[:, None, None]
        ang = np.array(ang); name = " ".join(map(str, job))
        near = next((r[0] for r in rec if r[1] > 10 * base), rec[-1][0])
        txt.append(f"\n{name}: change per 2 steps at step {T0} {base:.2e}; " + (f"more than 20 times larger (or stopped) at step {end}" if end else "no transition up to 20000"))
        for lab, tt in (("halfway", (T0 + near) // 2), ("just before", near)):
            r = [x for x in rec if x[2] is not None and x[0] <= tt][-1]
            if r[0] == T0:
                continue
            f, size = split(r[2] - M0, M0, ins, K); i = (r[0] - T0) // 2; da = ang[i] - ang[0]
            txt.append(f"   {lab:11s} step {r[0]:5d}: size of the change {size:.2e}; " + ", ".join(f"{k} {v:.3f}" for k, v in f.items()) + f"; largest change of an angle that does not depend on the reading {np.abs(da).max():.4f} deg; strengths " + "/".join(f"{v:.4f}" for v in sh(M0)) + " -> " + "/".join(f"{v:.4f}" for v in sh(r[2])))
        for r in rec:
            if r[2] is not None and r[0] > T0 and r[0] <= near:
                f, size = split(r[2] - M0, M0, ins, K); i = (r[0] - T0) // 2
                rows.append(f"{name}\t{r[0]}\t{r[1]:.4e}\t{size:.4e}\t" + "\t".join(f"{v:.5f}" for v in f.values()) + f"\t{np.abs(ang[i]-ang[0]).max():.6f}\t" + "/".join(f"{v:.6f}" for v in sh(r[2])))
        i = (near - T0) // 2; j = int(np.abs(ang[i] - ang[0]).argmax()); z = ang[:i + 1:max(1, i // 200), j]; dz = np.diff(z); dz = dz[np.abs(dz) > 1e-9]
        txt.append(f"   the angle that moves most: {z[0]:.4f} -> {ang[i][j]:.4f} deg, turns {int((np.sign(dz[1:]) != np.sign(dz[:-1])).sum()) if len(dz) > 1 else 0} times")
    print("\n".join(txt)); b = str(HERE / "results" / pathlib.Path(__file__).stem)
    pathlib.Path(b + ".txt").write_text("\n".join(txt).strip() + "\n", encoding="utf-8"); pathlib.Path(b + ".tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")


main()
