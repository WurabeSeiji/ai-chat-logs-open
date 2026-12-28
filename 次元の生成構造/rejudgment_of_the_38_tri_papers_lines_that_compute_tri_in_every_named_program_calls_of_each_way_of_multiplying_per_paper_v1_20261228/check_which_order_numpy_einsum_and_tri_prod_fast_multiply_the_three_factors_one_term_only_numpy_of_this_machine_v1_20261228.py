#!/usr/bin/env python3
"""numpy の einsum("ipq,qjr,rpk->ijk")（optimize なし・あり）と tri_prod_fast が、3 つの因子をどの順に掛けるかを、
この Mac の numpy で確かめる。v1、2026-12-28

方法: 配列 T（N×N×N、ほかは 0）に 3 つの値だけを置く。T[0,1,2] = a（1 番目の因子 T_ipq の席）、T[2,3,4] = b（2 番目 T_qjr）、
T[4,1,5] = c（3 番目 T_rpk）。このとき出力 (0,3,5) は項が a b c の 1 つだけで、ほかの項は 0 である（0 を足しても値は変わらない）。
a, b, c は、倍精度で (a b) c、a (b c)、(a c) b の 3 つが全部違う値になる 1/m（m は奇数）の組を、小さい順に探して決める。乱数は使わない。
出力 (0,3,5) のビット列が 3 つのどれと同じかで、掛けた順が分かる。
三角形ループ積の走行ではない。3 つの数の積を 1 個計算するだけである。
確かめられるのは、この Mac の numpy の版での順番だけである。公開時の版については何も言えない。
出力: logs/numpy_order_check.txt、results/numpy_order_check.tsv
使い方: python3 -B このファイル"""
import itertools, platform, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
OUT = []
def say(s): OUT.append(s); print(s, flush=True)

def tri_prod_fast(T):  # tri_loop_large_crystal_v0.py の 24〜34 行を写したもの
    N = T.shape[0]
    X = (T.reshape(N * N, N) @ T.reshape(N, N * N)).reshape(N, N, N, N)
    X_ijrp = np.ascontiguousarray(X.transpose(0, 2, 3, 1)).reshape(N * N, N * N)
    return (X_ijrp @ T.reshape(N * N, N)).reshape(N, N, N)

def find_abc():
    odd = range(3, 60, 2)
    for ma, mb, mc in itertools.product(odd, repeat=3):
        if len({ma, mb, mc}) < 3: continue
        a, b, c = 1.0 / ma, 1.0 / mb, 1.0 / mc
        v = {(a * b) * c, a * (b * c), (a * c) * b}
        if len(v) == 3: return (ma, mb, mc), (a, b, c)
    raise SystemExit("no triple found")

def main():
    say(time.strftime("%Y-%m-%d %H:%M:%S") + f"  python {sys.version.split()[0]}  numpy {np.__version__}  {platform.machine()}")
    (ma, mb, mc), (a, b, c) = find_abc()
    ref = {"(12)3": (a * b) * c, "1(23)": a * (b * c), "(13)2": (a * c) * b}
    say(f"a = 1/{ma}, b = 1/{mb}, c = 1/{mc}")
    for k, v in ref.items(): say(f"   {k}: {v.hex()}")
    rows = []
    def which(x): return [k for k, v in ref.items() if v == x] or ["none of the three"]
    for N in (8, 64):
        T = np.zeros((N, N, N)); T[0, 1, 2] = a; T[2, 3, 4] = b; T[4, 1, 5] = c
        ways = [("tri_prod_fast", lambda: tri_prod_fast(T))]
        if N == 8: ways.append(("einsum without optimize", lambda: np.einsum("ipq,qjr,rpk->ijk", T, T, T)))
        for opt in (True, "greedy", "optimal"):
            ways.append((f"einsum optimize={opt!r}", lambda opt=opt: np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=opt)))
        for name, f in ways:
            R = f(); x = float(R[0, 3, 5]); nz = int(np.count_nonzero(R))
            path = ""
            if name.startswith("einsum optimize"):
                opt = eval(name.split("=", 1)[1]); path = str(np.einsum_path("ipq,qjr,rpk->ijk", T, T, T, optimize=opt)[0])
            w = "/".join(which(x))
            say(f"N = {N}: {name}: output (0,3,5) = {x.hex()} -> {w}; cells not zero in the output: {nz}" + (f"; path {path}" if path else ""))
            rows.append((N, name, x.hex(), w, nz, path))
    (HERE / "logs").mkdir(exist_ok=True); (HERE / "results").mkdir(exist_ok=True)
    (HERE / "logs" / "numpy_order_check.txt").write_text("\n".join(OUT) + "\n")
    with open(HERE / "results" / "numpy_order_check.tsv", "w") as f:
        f.write("N\tway\toutput_hex\tsame_as\tcells_not_zero\teinsum_path\n")
        for r in rows: f.write("\t".join(map(str, r)) + "\n")

if __name__ == "__main__":
    main()
