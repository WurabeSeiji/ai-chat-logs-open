#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact integers (no run of the engine): the values of the coupling of one cell to every other cell in one Tri
step, for N = 8, 64, 128, 256, 512.  State: the period-2 sign array (+1,+1,+1,-1,-1,-1,+1,-1) on the inner cells
i, k in {6,7}, j in {0,1} of every one of the (N/8)^3 blocks.  Index = 8 * block + inner index.
Target: the cell with inner index (6,0,6) in block (0,0,0).

Same definition as
check_n64_coupling_of_one_cell_to_every_other_cell_in_one_tri_step_state_with_period_2_array_in_all_512_blocks_exact_integers_20261216.py
(coupling = derivative of the new value of the target with respect to the source cell), computed only on the three
planes i' = i, j' = j, k' = k where it can differ from 0, so that N = 512 needs no array of 512^3 integers of 64 bit:
  plane i' = i : A1[j', k'] = sum_r T[k', j, r] T[r, j', k]
  plane j' = j : A2[i', k'] = sum_p T[i, p, i'] T[k', p, k]
  plane k' = k : A3[i', j'] = sum_q T[i, j', q] T[q, j, i']
On the lines where two planes meet the two values add; at the target itself the three add.
For N = 64 the counts must equal those of the script named above (printed there: {-16: 128, 16: 240, 32: 8}).
Check: sum of coupling * value = 3 * (new value of the target), new value = sum_pqr T_ipq T_qjr T_rpk computed directly.
Output: results/<this name>.txt
"""
import collections
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ARRAY = (1, 1, 1, -1, -1, -1, 1, -1)
P = (6, 7)


def main():
    out = ["N | blocks per index | cells | cells with coupling not 0 | couplings by value | sum coupling*value | 3 * new value"]
    for N in (8, 64, 128, 256, 512):
        B = N // 8
        T = np.zeros((N, N, N), dtype=np.int8)
        blk = 8 * np.arange(B)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    T[np.ix_(blk + P[a], blk + b, blk + P[c])] = ARRAY[4 * a + 2 * b + c]
        i, j, k = 6, 0, 6
        f = lambda x: x.astype(np.int64)
        A1 = f(T[:, j, :]).dot(f(T[:, :, k])).T            # [j', k']
        A2 = f(T[i, :, :]).T.dot(f(T[:, :, k]).T)          # [i', k'] = sum_p T[i,p,i'] T[k',p,k]
        A3 = f(T[:, j, :]).T.dot(f(T[i, :, :]).T)          # [i', j'] = sum_q T[q,j,i'] T[i,j',q]
        new = int(np.einsum("pq,qr,rp->", f(T[i, :, :]), f(T[:, j, :]), f(T[:, :, k])))
        count = collections.Counter()
        total = 0
        # plane i' = i (all j', k')
        C1 = A1.copy()
        C1[j, :] += A2[i, :]
        C1[:, k] += A3[i, :]
        count.update(int(v) for v in C1.ravel())
        total += int((C1 * f(T[i, :, :])).sum())
        # plane j' = j, i' != i
        C2 = A2.copy()
        C2[:, k] += A3[:, j]
        m = np.arange(N) != i
        count.update(int(v) for v in C2[m].ravel())
        total += int((C2[m] * f(T[:, j, :])[m]).sum())
        # plane k' = k, i' != i, j' != j
        mj = np.arange(N) != j
        C3 = A3[np.ix_(m, mj)]
        count.update(int(v) for v in C3.ravel())
        total += int((C3 * f(T[:, :, k])[np.ix_(m, mj)]).sum())
        nonzero = {v: n for v, n in sorted(count.items()) if v != 0}
        out.append(f"{N} | {B} | {N ** 3} | {sum(nonzero.values())} | {nonzero} | {total} | {3 * new}")
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
