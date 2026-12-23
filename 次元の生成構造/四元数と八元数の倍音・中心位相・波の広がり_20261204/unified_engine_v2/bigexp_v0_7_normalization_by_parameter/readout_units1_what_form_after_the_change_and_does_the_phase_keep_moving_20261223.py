#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：板 4 枚とも単位 1 の粒が、形を変えた後に何になり、位相が動き続けるか。状態は変えない。2026-12-23
  sv    : 行きの塊 1 枚（板 0）の特異値の二乗の割合（無傷は 1/4 が 4 つ）
  plates: 行きの板 0 と 1、帰りの板 2 と 3 の塊の差（大きさ 1 にそろえ、符号を除く）
  eig   : 行き × 帰りの積の固有値の角（度）。添字の読み方を取り替えても変わらない量。形が無傷なら ±Ω が 2 組。塊の階数が 2 になると 2 つは 0 に近く、その角は雑音なので、大きい 2 つの角を main とする
  行きと帰りの塊の場所は 1 歩ごとに入れ替わるので、大きいほうを読む（最初の版は入れ替えを忘れ、奇数歩で粒の外を読んでいた）
  log2g : |Tri(T)|/|T|³ の log2（trajectory.tsv。無傷の粒は −3）
比べる相手: phase0（単位 1, i | j, k）。その積からは単位 j を外す。
出力: runs/one_pair_3_controls_6000_steps_20261223/readout_form_units1_phase0.txt
"""
import csv, importlib
import numpy as np
R6 = importlib.import_module("readout_6_one_pair_form_phase_strength_outside_20261222"); B = R6.RUN.HERE / "runs" / "one_pair_3_controls_6000_steps_20261223"; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


for c, E in (("units1", np.eye(4)), ("phase0", R6.E2)):
    d = B / f"none__{c}"; q = list(csv.DictReader(open(d / "trajectory.tsv"), delimiter="\t")); k, n = (np.array([float(x[a]) for x in q]) for a in ("k_tri", "norm_log2")); g = k[1:] + n[1:] - 3 * n[:-1]; say(f"\n{c}"); ts = sorted(int(p.stem[-6:]) for p in (d / "states").glob("*.tri2")); mv = []
    for t in ts:
        M = R6.st(d, t); f, b = M[:4, 0:4, 4:8], M[:4, 4:8, 0:4]; f, b = (f, b) if np.linalg.norm(f[0]) > np.linalg.norm(b[0]) else (b, f); w = np.linalg.svd(f[0], compute_uv=False) ** 2; u = lambda a, z: min(np.linalg.norm(a / np.linalg.norm(a) - s * z / np.linalg.norm(z)) for s in (1, -1))
        A = f[0] @ b[2] @ E.T; e = np.sort(np.degrees(np.angle(np.linalg.eigvals(A)))); v = np.linalg.eigvals(A); v = v[np.argsort(-np.abs(v))][:2]; mv.append((t, float(np.degrees(np.abs(np.angle(v))).max())))
        if t in (0, 1, 5, 10, 12, 14, 16, 18, 20, 30, 50, 100, 101, 1000, 1001, 3000, 3001, 5000, 5001) or t > 5994:
            say(f"  {t:5d}: sv " + " ".join(f"{x:.4f}" for x in w / w.sum()) + f"  plates {u(f[0], f[1]):.1e} {u(b[2], b[3]):.1e}  eig " + " ".join(f"{x:8.3f}" for x in e) + f"  main {mv[-1][1]:.3f}" + (f"  log2g {g[t]:.5f}" if t < len(g) else ""))
    D = dict(mv); fold = lambda x: abs((x + 180) % 360 - 180); h = [(t, min(abs(fold(3 * D[t] + s) - D[t + 1]) for s in (0, 180))) for t in D if t + 1 in D]; z = [D[t] for t in D if t > 5900]
    for a, b_ in ((0, 10), (20, 101), (100, 3000), (3000, 6000)):
        v = [x for t, x in h if a <= t < b_]; say(f"  angle(t+1) against 3 x angle(t) (up to the sign of the whole, 180 deg), steps {a}..{b_}: {len(v)} pairs, largest difference {max(v):.2e} deg")
    say(f"  last 100 steps: angle {min(z):.2f}..{max(z):.2f}, distinct values (0.01 deg) {len({round(x, 2) for x in z})} of {len(z)}, mean change in 2 steps {np.abs(np.array(z[2:]) - np.array(z[:-2])).mean():.1f}")
(B / "readout_form_units1_phase0.txt").write_text("\n".join(TXT) + "\n")
