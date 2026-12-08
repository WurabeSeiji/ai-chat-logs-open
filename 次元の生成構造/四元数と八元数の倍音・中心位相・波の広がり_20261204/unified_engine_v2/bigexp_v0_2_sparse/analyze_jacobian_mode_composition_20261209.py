#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""O8^{⊗K} まわりの 2 歩ヤコビアンの不安定モードの中身を調べる（2026-12-09、Claude Code、助手として）。

Antigravity の analyze_o8_kron_jacobian_20261209.py と同じ行列 J_K を、同じ関数を import して作る
（基底・制限・テンソル積の作り方は一切変えない）。そのうえで、|λ| > 1 の固有モードについて次を出す。

  1. 外側の各段（K = 2 は 1 段、K = 3 は外側と中間の 2 段）が、一様（O8 の向き）か一様でないかの重み。
     K = 3 では「両方一様 UU」「外側だけ一様でない NU」「中間だけ一様でない UN」「両方一様でない NN」の 4 つ。
  2. 外側の各段で、G2 不変な 5 つの型（A0, B1, B2, B3, Phi）に乗る重み。
     一様な O8 の向きでは、重みは 1/64, 7/64, 7/64, 7/64, 42/64。
  3. 内側が ℂ だけ（a, b, c < 2）の重み。

固有値が重なっている（縮退している）ときは、固有ベクトルの取り方が一意でないので、
同じ固有値の組ごとに重みを平均し、組の中の最小と最大も出す。

出力：runs/jacobian_o8_kron_20261209/mode_composition_20261209.tsv / .json
実行：/usr/bin/python3 -B analyze_jacobian_mode_composition_20261209.py
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import platform
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_o8_kron_jacobian_20261209 as aj  # noqa: E402

OUT = HERE / "runs" / "jacobian_o8_kron_20261209"
TYPES = ["A0", "B1", "B2", "B3", "Phi"]


def sha256(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build_JK(K, Lm_out_0, Lm_out_1, Lm_in_0, Lm_in_1):
    """Antigravity のスクリプトの main() と同じ式。"""
    scale1 = 6.0 ** K
    mats0, mats1 = [], []
    for m in (1, 2, 3):
        mats0.append(aj.kron_list([Lm_out_0[m]] * (K - 1) + [Lm_in_0[m]]))
        mats1.append(aj.kron_list([Lm_out_1[m]] * (K - 1) + [Lm_in_1[m]]))
    L0 = sum(mats0) / scale1
    L1 = sum(mats1) / scale1
    return L1 @ L0


def main():
    O8, O8_tilde = aj.build_o8_and_tilde()
    names, B_out = aj.build_g2_outer_basis(O8)
    B_in = aj.build_inner_closed_basis(O8, O8_tilde)
    d_out, d_in = B_out.shape[1], B_in.shape[1]
    Lm_out_0, Lm_out_1, Lm_in_0, Lm_in_1 = {}, {}, {}, {}
    for m in (1, 2, 3):
        Lm_out_0[m], _ = aj.restrict_Lm(O8, B_out, m)
        Lm_out_1[m], _ = aj.restrict_Lm(O8_tilde, B_out, m)
        Lm_in_0[m], _ = aj.restrict_Lm(O8, B_in, m)
        Lm_in_1[m], _ = aj.restrict_Lm(O8_tilde, B_in, m)

    u = B_out.T @ O8.reshape(-1)
    u = u / np.linalg.norm(u)                      # 一様な向き（5 次元の中）
    uniform_type_weights = (u ** 2).tolist()       # 1/64, 7/64, 7/64, 7/64, 42/64

    mask = np.zeros(512)
    for i in range(2):
        for j in range(2):
            for k in range(2):
                mask[64 * i + 8 * j + k] = 1.0
    P_C = B_in.T @ (mask[:, None] * B_in)

    res = {"python": platform.python_version(), "platform": platform.platform(),
           "script_sha256": sha256(pathlib.Path(__file__)),
           "source_script_sha256": sha256(HERE / "analyze_o8_kron_jacobian_20261209.py"),
           "d_out": d_out, "d_in": d_in, "type_names": TYPES,
           "uniform_type_weights": uniform_type_weights, "K": {}}
    head = ["K", "rate_per_step", "eig_abs", "multiplicity", "class_weights(mean)",
            "class_weights(min..max of dominant)", "inner_pureC(mean)",
            "outer_type_w(A0,B1,B2,B3,Phi)", "middle_type_w(A0,B1,B2,B3,Phi)"]
    lines = ["\t".join(head)]

    for K in (2, 3):
        J = build_JK(K, Lm_out_0, Lm_out_1, Lm_in_0, Lm_in_1)
        w, V = np.linalg.eig(J)
        shape = (d_out,) * (K - 1) + (d_in,)
        idx_unst = [i for i in range(len(w)) if abs(w[i]) > 1.0 + 1e-6]
        # 同じ |λ|（6 桁）の組にまとめる
        groups = {}
        for i in idx_unst:
            groups.setdefault(round(abs(w[i]), 6), []).append(i)
        out_groups = []
        for lam in sorted(groups, reverse=True):
            members = groups[lam]
            cls_all, pc_all, tw_all = [], [], []
            for i in members:
                v = V[:, i]
                v = v / np.linalg.norm(v)
                T = v.reshape(shape)
                # 段ごとに一様（u の向き）と一様でない部分に分ける
                if K == 2:
                    Tu = np.tensordot(u, T, axes=(0, 0))          # (d_in,)
                    wU = float(np.sum(np.abs(Tu) ** 2))
                    cls = {"U": wU, "N": 1.0 - wU}
                    tws = [np.sum(np.abs(T) ** 2, axis=1).real.tolist()]
                else:
                    Tuu = np.tensordot(u, np.tensordot(u, T, axes=(0, 0)), axes=(0, 0))
                    wUU = float(np.sum(np.abs(Tuu) ** 2))
                    Tu_ = np.tensordot(u, T, axes=(0, 0))          # 外側一様、(中間, 内側)
                    wU_ = float(np.sum(np.abs(Tu_) ** 2))
                    T_u = np.tensordot(T, u, axes=(1, 0))          # 中間一様、(外側, 内側)
                    w_U = float(np.sum(np.abs(T_u) ** 2))
                    cls = {"UU": wUU, "UN": wU_ - wUU, "NU": w_U - wUU, "NN": 1.0 - wU_ - w_U + wUU}
                    tws = [np.sum(np.abs(T) ** 2, axis=(1, 2)).real.tolist(),
                           np.sum(np.abs(T) ** 2, axis=(0, 2)).real.tolist()]
                Pfull = aj.kron_list([np.eye(d_out)] * (K - 1) + [P_C])
                pc = float(np.real(np.vdot(v, Pfull @ v)))
                cls_all.append(cls); pc_all.append(pc); tw_all.append(tws)
            keys = list(cls_all[0].keys())
            mean = {k: float(np.mean([c[k] for c in cls_all])) for k in keys}
            dom = max(mean, key=mean.get)
            rng = (float(min(c[dom] for c in cls_all)), float(max(c[dom] for c in cls_all)))
            tw_mean = np.mean(np.array(tw_all), axis=0).tolist()
            g = {"eig_abs": lam, "rate_per_step": float(np.sqrt(lam)), "multiplicity": len(members),
                 "eig_values": [[float(np.real(w[i])), float(np.imag(w[i]))] for i in members],
                 "class_weights_mean": mean, "dominant_class": dom, "dominant_class_range": rng,
                 "inner_pureC_mean": float(np.mean(pc_all)), "level_type_weights_mean": tw_mean}
            out_groups.append(g)
            fmt = lambda xs: ",".join(f"{x:.4f}" for x in xs)
            lines.append("\t".join([
                str(K), f"{np.sqrt(lam):.6f}", f"{lam:.6f}", str(len(members)),
                " ".join(f"{k}={mean[k]:.4f}" for k in keys),
                f"{dom}:{rng[0]:.4f}..{rng[1]:.4f}", f"{np.mean(pc_all):.4f}",
                fmt(tw_mean[0]), fmt(tw_mean[1]) if K == 3 else ""]))
        res["K"][str(K)] = {"N": 8 ** K, "dim": int(J.shape[0]), "n_unstable": len(idx_unst),
                            "groups": out_groups}

    (OUT / "mode_composition_20261209.json").write_text(
        json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    (OUT / "mode_composition_20261209.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("uniform type weights (A0,B1,B2,B3,Phi):", ",".join(f"{x:.4f}" for x in uniform_type_weights))
    print("\n".join(lines))
    print("SAVED", OUT / "mode_composition_20261209.tsv")


if __name__ == "__main__":
    main()
