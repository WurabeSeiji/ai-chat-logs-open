#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact integers (no run of the engine): in one Tri step, how strongly does every cell of the 64x64x64 state
enter the update of one chosen cell ?  State: the period-2 sign array (+1,+1,+1,-1,-1,-1,+1,-1) on the inner cells
i, k in {6,7}, j in {0,1} of every one of the 8x8x8 = 512 blocks (the start of the N = 64 run of 2026-12-16,
place ik_67__j_01).  Index = 8 * block + inner index.

Coupling = the derivative of the new value of the target cell (i, j, k) with respect to the value of a source cell
(i', j', k'):  Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk  gives three terms, one for each factor that the source cell
can be:
  first factor  (source = T_ipq, needs i' = i):  sum_r T_{k' j r} T_{r j' k}
  second factor (source = T_qjr, needs j' = j):  sum_p T_{i p i'} T_{k' p k}
  third factor  (source = T_rpk, needs k' = k):  sum_q T_{i j' q} T_{q j i'}
A source cell that shares none of the three indices with the target has coupling exactly 0 (for any state).
This script counts, for chosen target cells, the couplings of all 262144 source cells: by value, by the number of
shared full indices, by the number of shared block numbers, and by whether the source cell is one of the 4096
nonzero cells.  The check sum_source coupling * T_source = 3 * Tri(T)_target (Tri is of degree 3) is printed.
Output: results/<this name>.txt
"""
import collections
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
N = 64
ARRAY = (1, 1, 1, -1, -1, -1, 1, -1)
P = (6, 7)


def main():
    T = np.zeros((N, N, N), dtype=np.int64)
    for I in range(8):
        for J in range(8):
            for K in range(8):
                for a in range(2):
                    for b in range(2):
                        for c in range(2):
                            T[8 * I + P[a], 8 * J + b, 8 * K + P[c]] = ARRAY[4 * a + 2 * b + c]
    tri = np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)
    out = [f"state: N = {N}, nonzero cells {int((T != 0).sum())}; Tri: nonzero cells {int((tri != 0).sum())}, "
           f"values {sorted(set(int(v) for v in tri.ravel()))}"]
    targets = {"nonzero cell, block (0,0,0), inner (6,0,6)": (6, 0, 6),
               "nonzero cell, block (3,5,2), inner (7,1,6)": (8 * 3 + 7, 8 * 5 + 1, 8 * 2 + 6),
               "zero cell inside the pair space of a block is not possible (all 8 are nonzero); zero cell, block (0,0,0), inner (0,0,0)": (0, 0, 0),
               "zero cell, block (0,0,0), inner (6,2,6) (index j outside the pair {0,1})": (6, 2, 6)}
    for name, (i, j, k) in targets.items():
        Cp = np.zeros((N, N, N), dtype=np.int64)
        Cp[i, :, :] += np.einsum("ar,rb->ba", T[:, j, :], T[:, :, k])          # [j', k'] = sum_r T[k',j,r] T[r,j',k]
        Cp[:, j, :] += np.einsum("pa,bp->ab", T[i, :, :], T[:, :, k])          # [i', k'] = sum_p T[i,p,i'] T[k',p,k]
        Cp[:, :, k] += np.einsum("bq,qa->ab", T[i, :, :], T[:, j, :])          # [i', j'] = sum_q T[i,j',q] T[q,j,i']
        out.append("")
        out.append(f"target: {name}; value of the cell {int(T[i, j, k])}, new value {int(tri[i, j, k])}")
        out.append(f"  check: sum of coupling * value over all cells = {int((Cp * T).sum())} ; 3 * new value = {3 * int(tri[i, j, k])}")
        ii, jj, kk = np.indices((N, N, N))
        shared_full = (ii == i).astype(int) + (jj == j) + (kk == k)
        shared_block = (ii // 8 == i // 8).astype(int) + (jj // 8 == j // 8) + (kk // 8 == k // 8)
        nonzero_src = T != 0
        out.append("  couplings by value: " + str(dict(sorted(collections.Counter(int(v) for v in Cp.ravel()).items()))))
        out.append("  shared full indices | cells | cells with coupling not 0 | values of the coupling there")
        for n in range(4):
            m = shared_full == n
            vals = collections.Counter(int(v) for v in Cp[m] if v != 0)
            out.append(f"    {n} | {int(m.sum())} | {int((Cp[m] != 0).sum())} | {dict(sorted(vals.items()))}")
        out.append("  only the 4096 nonzero source cells: shared block numbers | cells | coupling not 0 | |coupling| values")
        for n in range(4):
            m = (shared_block == n) & nonzero_src
            vals = collections.Counter(abs(int(v)) for v in Cp[m] if v != 0)
            out.append(f"    {n} | {int(m.sum())} | {int((Cp[m] != 0).sum())} | {dict(sorted(vals.items()))}")
        m = (Cp != 0) & ~nonzero_src
        out.append(f"  source cells that are 0 in the state but have coupling not 0: {int(m.sum())}, |coupling| values "
                   f"{dict(sorted(collections.Counter(abs(int(v)) for v in Cp[m]).items()))}")
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
