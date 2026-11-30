#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
比較実験 Steps 1–3（+ O8 ヤコビアン）：Tri と別の 3 次自己縮約を、シリーズと同じ順番で同じ検査にかける。

  [1] Hurwitz 選別（第 1 速報 [S1]）：R, C, H, O, S の乗積表に Op をかけ、Op(T) = λT（結晶）か、
      ゼロ消滅か、形が変わるかを判定する。
  [2] O8 の 1 マス欠陥（第 1 速報 [S1]）：512 マスそれぞれに +ε (1e-4) を入れて 150 ステップ反復し、
      元の結晶へ戻る／ゼロ消滅／別状態 を全数分類する。
  [3] リー代数の不動点（Part IX [P9]）：SU(2), SU(3) の構造定数が Op(f) = λf を満たすか。
  [4] O8 結晶まわりの接空間ヤコビアン（Part VIII [P8]）：DOp/λ を接空間へ射影した固有値。
  B（三角形ループ族 216 変種）は [1][3] を全数実施し、結果の型ごとに数える。
乱数なし。
"""
import collections
import time

import numpy as np

from cmp_ops_common_v0 import (TRI_FAMILY_SPEC, cd_table, eig_check, linearize, op_einsum,
                               op_mel, op_tet, op_tri, proj_dist, su2_f, su3_f,
                               triangle_family)

OPS = [("A Tri", op_tri), ("C TET (1/4)grad I_K4", op_tet), ("D MEL grad", op_mel)]
HURWITZ = [("R", 1), ("C", 2), ("H", 4), ("O", 8), ("S", 16)]


def crystal_period(op, T, tol=1e-10):
    """戻り値: ('0', None) 消滅 / ('1', λ) Op(T)=λT / ('2', None) 2 回で元に戻る（周期 2 結晶）/ ('~', res)"""
    U0 = T / np.linalg.norm(T)
    P = op(U0)
    n1 = float(np.linalg.norm(P))
    if n1 < 1e-12:
        return "0", None
    U1 = P / n1
    if proj_dist(U1, U0) < tol:
        return "1", float(np.vdot(P, U0))
    P2 = op(U1)
    n2 = float(np.linalg.norm(P2))
    if n2 < 1e-12:
        return "0(2)", None
    U2 = P2 / n2
    if proj_dist(U2, U0) < tol:
        return "2", None
    return "~", proj_dist(U2, U0)


def hurwitz_signature(op, tables):
    sig = []
    for name, T in tables:
        k, v = crystal_period(op, T)
        if k == "1":
            sig.append(f"{name}:period1(λ={v:+.4g})")
        elif k == "2":
            sig.append(f"{name}:period2")
        elif k.startswith("0"):
            sig.append(f"{name}:vanish{'' if k == '0' else '@2'}")
        else:
            sig.append(f"{name}:changes")
    return sig


def defect_scan(op, T0, eps=1e-4, steps=150):
    U0 = T0 / np.linalg.norm(T0)
    P = op(U0)
    U1 = P / np.linalg.norm(P)
    counts = collections.Counter()
    for pos in np.ndindex(T0.shape):
        U = U0.copy()
        U[pos] += eps
        U /= np.linalg.norm(U)
        outcome = None
        for _ in range(steps):
            P = op(U)
            n = float(np.linalg.norm(P))
            if n < 1e-12:
                outcome = "zero"
                break
            U = P / n
        if outcome is None:
            d = min(proj_dist(U, U0), proj_dist(U, U1))
            outcome = "returns to crystal" if d < 1e-6 else f"other state"
        counts[outcome] += 1
    return counts


def step_jacobian(op, U):
    """正規化写像 N(U) = Op(U)/||Op(U)|| の U における微分（行列）。"""
    P = op(U)
    nP = float(np.linalg.norm(P))
    V = (P / nP).ravel()
    n = U.size
    J = np.zeros((n, n))
    for a in range(n):
        d = np.zeros(n)
        d[a] = 1.0
        J[:, a] = linearize(op, U, d.reshape(U.shape)).ravel() / nP
    return (np.eye(n) - np.outer(V, V)) @ J, P / nP


def tangent_spectrum(op, T0):
    """周期 p (1 or 2) の結晶 U0 について、p ステップ写像の接空間乗数（固有値）を返す。"""
    k, _ = crystal_period(op, T0)
    if k not in ("1", "2"):
        return None, k
    U0 = T0 / np.linalg.norm(T0)
    J1, U1 = step_jacobian(op, U0)
    if k == "1":
        M = J1
    else:
        J2, U2 = step_jacobian(op, U1)
        s = float(np.sign(np.vdot(U2, U0)))
        M = s * (J2 @ J1)
    u = U0.ravel()
    Pt = np.eye(u.size) - np.outer(u, u)
    ev = np.linalg.eigvals(Pt @ M @ Pt)
    ev = np.round(ev.real, 6) + 0.0
    cnt = collections.Counter(ev.tolist())
    return sorted(cnt.items(), key=lambda t: -t[0]), k


def main():
    t0 = time.time()
    tables = [(nm, cd_table(N)) for nm, N in HURWITZ]
    lies = [("SU(2)", su2_f()), ("SU(3)", su3_f())]
    O8 = dict(tables)["O"]

    print("=" * 92)
    print("[1] Hurwitz selection (S1):  Op(T) = λT ?   (0 = vanishes in one step)")
    for name, op in OPS:
        print(f"  {name:<24}: " + "  ".join(hurwitz_signature(op, tables)))

    print("\n[1-B] Triangle-loop family (216 variants): grouped by which tables are crystals")
    fam = triangle_family()
    assert TRI_FAMILY_SPEC in fam
    groups = collections.defaultdict(list)
    for spec in fam:
        op = op_einsum(spec)
        sig = []
        for nm, T in tables:
            k, _ = crystal_period(op, T)
            sig.append(f"{nm}:" + {"1": "X1", "2": "X2", "~": "~"}.get(k, "0"))
        lie_sig = []
        for nm, f in lies:
            k, _ = crystal_period(op, f)
            lie_sig.append(f"{nm}:" + {"1": "X1", "2": "X2", "~": "~"}.get(k, "0"))
        groups[" ".join(sig) + " | " + " ".join(lie_sig)].append(spec)
    print("  legend: X1 = Op(T)∝T, X2 = period-2 crystal, 0 = vanishes, ~ = shape changes")
    for k, v in sorted(groups.items(), key=lambda t: -len(t[1])):
        mark = "  <== contains Tri" if TRI_FAMILY_SPEC in v else ""
        print(f"  {len(v):>3} variants | {k}{mark}")
        print(f"        e.g. {v[0]}")

    print("\n[2] O8 single-cell defects (+1e-4 on each of 512 cells, 150 steps)")
    for name, op in OPS:
        k, _ = crystal_period(op, O8)
        if k not in ("1", "2"):
            print(f"  {name:<24}: O8 is not a crystal of this Op ({k}) -> skipped")
            continue
        c = defect_scan(op, O8)
        print(f"  {name:<24}: {dict(c)}")

    print("\n[3] Lie-algebra fixed points (P9):  Op(f) = λf ?")
    for name, op in OPS:
        row = []
        for nm, f in lies:
            nP, lam, res = eig_check(op, f)
            row.append(f"{nm}: λ={lam:+.6f} res={res:.1e}")
        print(f"  {name:<24}: " + " | ".join(row))

    print("\n[4] Tangent multipliers at O8 crystal (P8): eigenvalues of the p-step normalized map (value: multiplicity)")
    for name, op in OPS:
        spec, k = tangent_spectrum(op, O8)
        if spec is None:
            print(f"  {name:<24}: O8 not a crystal ({k})")
            continue
        nz = [(v, m) for v, m in spec if abs(v) > 1e-9]
        print(f"  {name:<24}: period {k}  nonzero: {nz}  zero-mult: {sum(m for v, m in spec if abs(v) <= 1e-9)}")

    print(f"\nTotal elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
