#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""種 (0,1,0) から育った状態の対称性を確かめる（2026-12-08）。

理屈：Tri(T)_{ijk} = Σ T_ipq T_qjr T_rpk は、3 本の添字すべてに同じ直交行列 Q をかける操作と交換する
（縮約の添字 p, q, r はそれぞれ Q と Qᵀ の対で消える）。したがって初期値と種がある直交変換の群で不変なら、
Tri を何回かけても不変のまま（厳密な計算では）。
  - 八元数の積表 C（bm_product_algebra_tables_v0.make_mult_table(8)、初期値と同じもの）は、その導分
    （Leibniz 則を満たす反対称の 8×8 行列 D、D e0 = 0）が作る群 G2 で不変。
  - 種 e(0,1,0) は e0 と e1 だけでできているので、D e1 = 0 となる導分（su(3)）で不変。
  - N = 64 の初期値 C⊗C（i = 8 i1 + i2）と種（外側 (0,0,0)、内側 (0,1,0)）は、外側の g2 全体と内側の su(3) で不変。

確かめること：
  (1) 積表から導分の空間を解いて、次元 14（g2）と、D e1 = 0 の部分の次元 8（su(3)）を得る。
  (2) 保存した状態（N = 8、N = 64、512 ビット、τ = 0, 1, 2, 10, 36, 50, 100）に生成子を作用させ、
      ‖D·M‖ / (‖D‖·‖M‖) が丸めの水準かを見る（D·M は 3 本の脚への作用の和）。
      比較のため、外側に su(3) でなく g2 全体、内側に g2 全体をかけたとき（破れているはずの向き）も出す。
  (3) N = 8 で、su(3) で不変な 3 階テンソルの空間を求め、その中に d = i⊕j⊕k = 1 かつ「異なる 2 対の間」
      （⌊i/2⌋ ≠ ⌊j/2⌋、どちらも 0 でない）のマスに成分を持つものがあるかを調べる。あれば、ゼロのマスは
      su(3) 不変性だけでは説明できない。
出力：runs/seed_state_symmetry_20261208/summary.json
"""
import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
REF_DIR = HERE.parents[2] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(REF_DIR))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

OLD = HERE.parent / "bigexp_v0_1" / "runs"
OUT = HERE / "runs" / "seed_state_symmetry_20261208"
STATES = {
    8: OLD / "n8_control_bigexp_v0_1" / "I1_prec512" / "states",
    64: OLD / "n64_control_bigexp_500" / "I1_prec512" / "states",
}
TAUS = (0, 1, 2, 10, 36, 50, 100)


def octonion_table() -> np.ndarray:
    T = make_mult_table(8)
    C = np.zeros((8, 8, 8))
    for i in range(8):
        for j in range(8):
            for k in range(8):
                C[i, j, k] = float(T[i][j][k])
    return C


def derivations(C: np.ndarray) -> np.ndarray:
    """D(e_i) = Σ_a D[a,i] e_a。Leibniz：Σ_k C[i,j,k] D[a,k] = Σ_b D[b,i] C[b,j,a] + Σ_b D[b,j] C[i,b,a]。"""
    n = 8
    rows = []
    for i in range(n):
        for j in range(n):
            for a in range(n):
                row = np.zeros(n * n)
                for k in range(n):
                    row[a * n + k] += C[i, j, k]
                for b in range(n):
                    row[b * n + i] -= C[b, j, a]
                    row[b * n + j] -= C[i, b, a]
                rows.append(row)
    A = np.array(rows)
    _, s, vt = np.linalg.svd(A)
    null = vt[np.sum(s > 1e-9):]
    return np.array([v.reshape(n, n) for v in null])


def restrict(basis: np.ndarray, vecs: list) -> np.ndarray:
    """basis の 1 次結合で、D e_v = 0（v ∈ vecs）となるものの基底。"""
    cons = np.vstack([np.array([B[:, v] for B in basis]).T for v in vecs])  # 行：D の成分、列：基底
    _, s, vt = np.linalg.svd(cons)
    null = vt[np.sum(s > 1e-9):]
    return np.einsum("kb,bij->kij", null, basis)


def load_state(path: pathlib.Path, N: int) -> np.ndarray:
    """BIGEXP_HEX の状態を、最大の成分で割った倍精度の配列にする（log2 で扱ってから戻す）。"""
    ent = []
    fmt = None
    with open(path) as f:
        for ln in f:
            s = ln.split()
            if not s:
                continue
            if s[0] == "FORMAT":
                fmt = s[1]
                continue
            if fmt != "BIGEXP_HEX":
                continue
            m = s[3]
            neg = m.startswith("-")
            body, _, ex = m.lstrip("-").partition("@")
            ex = int(ex) if ex else 0
            ip, _, fp = body.partition(".")
            lead = (ip or "0") + fp[:13]
            mant = int(lead, 16) / 16 ** (len(lead) - len(ip or "0"))
            lg = np.log2(mant) + 4 * ex + int(s[4])
            ent.append((int(s[0]), int(s[1]), int(s[2]), -1.0 if neg else 1.0, lg))
    top = max(e[4] for e in ent)
    M = np.zeros((N, N, N))
    for i, j, k, sg, lg in ent:
        d = lg - top
        if d > -1000:
            M[i, j, k] = sg * 2.0 ** d
    return M


def act(D_leg: np.ndarray, M: np.ndarray) -> np.ndarray:
    """3 本の脚への作用の和（D_leg は N×N）。"""
    return (np.einsum("ai,ijk->ajk", D_leg, M) + np.einsum("aj,ijk->iak", D_leg, M)
            + np.einsum("ak,ijk->ija", D_leg, M))


def rel_violation(gens_N: list, M: np.ndarray) -> float:
    nm = np.linalg.norm(M)
    return max(np.linalg.norm(act(D, M)) / (np.linalg.norm(D) * nm) for D in gens_N)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    C = octonion_table()
    g2 = derivations(C)
    su3 = restrict(g2, [1])
    res = {"dim_g2": len(g2), "dim_su3_fixing_e1": len(su3)}
    print("dim g2 =", len(g2), " dim su3 (D e1 = 0) =", len(su3), flush=True)
    # 導分であることの確認：D は反対称で D e0 = 0
    res["g2_antisymmetric_max"] = float(max(np.abs(D + D.T).max() for D in g2))
    res["g2_kills_e0_max"] = float(max(np.abs(D[:, 0]).max() for D in g2))

    I8 = np.eye(8)
    for N, sd in STATES.items():
        if N == 8:
            groups = {"su3(e1)": list(su3), "g2_full": list(g2)}
        else:
            groups = {
                "outer_g2 + inner_su3": [np.kron(D, I8) for D in g2] + [np.kron(I8, D) for D in su3],
                "inner_g2_full (expected broken)": [np.kron(I8, D) for D in g2],
            }
        for tau in TAUS:
            f = sd / f"state_tau_{tau:06d}.tri2"
            if not f.exists():
                continue
            M = load_state(f, N)
            row = {g: rel_violation(gs, M) for g, gs in groups.items()}
            res[f"N{N}_tau{tau}"] = row
            print(N, tau, {k: f"{v:.2e}" for k, v in row.items()}, flush=True)

    # (3) N = 8：su(3) 不変な 3 階テンソルの空間
    n = 8
    A = np.vstack([np.kron(np.kron(D, I8), I8) + np.kron(np.kron(I8, D), I8) + np.kron(np.kron(I8, I8), D)
                   for D in su3])
    _, s, vt = np.linalg.svd(A)
    inv = vt[np.sum(s > 1e-9):]
    res["N8_dim_su3_invariant_3tensors"] = int(len(inv))
    cross = [i * 64 + j * 8 + k for i in range(n) for j in range(n) for k in range(n)
             if (i ^ j ^ k) == 1 and i // 2 != j // 2 and i // 2 != 0 and j // 2 != 0]
    d1 = [i * 64 + j * 8 + k for i in range(n) for j in range(n) for k in range(n) if (i ^ j ^ k) == 1]
    res["N8_invariant_weight_on_d1_crosspair_cells"] = float(np.linalg.norm(inv[:, cross]))
    res["N8_invariant_weight_on_d1_cells"] = float(np.linalg.norm(inv[:, d1]))
    # 不変な空間のうち d ∈ {0,1} に台を持つ部分の次元と、そのうち cross に成分を持つ方向の数
    other = [x for x in range(512) if x not in set(i * 64 + j * 8 + k for i in range(n) for j in range(n)
                                                       for k in range(n) if (i ^ j ^ k) in (0, 1))]
    B = inv[:, other]  # 係数 c（長さ = 不変な空間の次元）で c @ B = 0 となるもの
    _, s2, vt2 = np.linalg.svd(B.T, full_matrices=True)
    r2 = int(np.sum(s2 > 1e-9))
    sub = vt2[r2:] @ inv
    res["N8_dim_su3_invariant_supported_on_d01"] = int(len(sub))
    if len(sub):
        _, s3, _ = np.linalg.svd(sub[:, cross])
        res["N8_rank_of_those_on_d1_crosspair"] = int(np.sum(s3 > 1e-9))
    print({k: v for k, v in res.items() if k.startswith("N8_")}, flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
