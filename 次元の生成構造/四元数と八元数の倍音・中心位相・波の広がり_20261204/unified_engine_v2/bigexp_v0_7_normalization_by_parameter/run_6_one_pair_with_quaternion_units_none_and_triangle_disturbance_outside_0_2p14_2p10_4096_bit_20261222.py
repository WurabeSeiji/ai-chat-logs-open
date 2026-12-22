#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ（四元数の単位を付けた、向かい合う 1 組の塊）を、正式なエンジン v0_7 で取り直す。正規化 none / triangle × 乱れ 0 / 2^-14 / 2^-10 = 6 本。2026-12-22
粒（同日午後の 10.1 節 b と同じ）: 位置 0, 1 に粒、位置 2 は空き（1 位置 = 番号 4 個。i と k は 0..11）。板 j = 0, 1 の (0→1) に単位 1, i、板 2, 3 の (1→0) に単位 j, k × (3/5 + 4/5 R)。R は右掛けの i。
  エンジンは立方体だけを扱うので N = 12。使う板は j = 0..3 と空の板 j = 4。j = 5..11 は 0 のまま。
  マスの値は 1, 3/5, 4/5 の符号つき（全体の二乗和 16、R = 4）。
乱れ: 粒の外の 656 マス（板 0..4 の 720 マスから粒の塊 64 マスを除く）に 2^e × 4 × cos(√2 n)。n は 720 マスの通し番号（午後と同じ式と、大きさ 1 にそろえたときに同じ強さ）。乱数なし。
精度と歩数: 4,096 ビット、2,000 歩。位相の誤差は毎歩 3 倍に育つので 2,000 歩で約 3,170 ビットを使う。
保存: 0..100、20 歩ごとの 4 歩（t, t+1, t+2, t+3）、最後の 100 歩。
出力: runs/one_pair_6_runs_20261222/<正規化>__<乱れ>/、init_<乱れ>.tri2、summary.tsv
"""
import hashlib, json, pathlib, subprocess
from fractions import Fraction as F
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent; EXE = HERE / "tri_normalization_by_parameter_engine"; OUT = HERE / "runs" / "one_pair_6_runs_20261222"
PREC, STEPS, N = 4096, 2000, 12; DIST = {"none": None, "2p14": -14, "2p10": -10}; mp.mp.prec = PREC + 128


def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return [a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0]


U = [[int(i == j) for j in range(4)] for i in range(4)]


def pair():
    """{(i, j, k): 有理数}。塊の成分 (r, c) は、単位 e_c を右から cos + sin i、左から単位 e_p で掛けたときの e_r の係数"""
    T = {}
    for p in range(4):
        for c in range(4):
            v = U[c] if p < 2 else [F(3, 5) * a + F(4, 5) * b for a, b in zip(U[c], qmul(U[c], U[1]))]; w = qmul(U[p], v)
            for r in range(4):
                if w[r]:
                    T[(r, p, 4 + c) if p < 2 else (4 + r, p, c)] = F(w[r])
    return T


def inside(i, j, k):
    return j < 4 and (i // 4, k // 4) == ((0, 1) if j < 2 else (1, 0))


def hexa(x):
    """mpf → 0.H@0 e（最上位のビットが 1、x = 0.H × 2^e）"""
    s, m, e, bc = mp.mpf(x)._mpf_; m = int(m); keep = PREC + 64
    if bc > keep:
        m >>= bc - keep; e += bc - keep; bc = keep
    w = -(-bc // 4) * 4; h = f"{m << (w - bc):0{w // 4}x}".rstrip("0"); return ("-" if s else "") + f"0.{h}@0 {e + bc}"


def init(name, e):
    T = {q: mp.mpf(v.numerator) / v.denominator for q, v in pair().items()}; assert sum(v * v for v in pair().values()) == 16 and all(inside(*q) for q in T)
    if e is not None:
        a, r2 = mp.ldexp(mp.mpf(4), e), mp.sqrt(2)
        for n in range(720):
            q = (n // 12 % 12, n // 144, n % 12)
            if not inside(*q):
                T[q] = a * mp.cos(r2 * n)
    L = [f"{i} {j} {k} {hexa(v)}" for (i, j, k), v in sorted(T.items())]; p = OUT / f"init_{name}.tri2"
    p.write_text("\n".join(["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(L)}", "FORMAT BIGEXP_HEX"] + L) + "\n", encoding="ascii"); return p


def main():
    OUT.mkdir(parents=True, exist_ok=True); save = sorted(set(range(101)) | {t + d for t in range(100, STEPS - 3, 20) for d in range(4)} | set(range(STEPS - 100, STEPS + 1))); R = []
    for nm, e in DIST.items():
        p = init(nm, e)
        for m in ("none", "triangle"):
            d = OUT / f"{m}__{nm}"; f = d / "done.json"
            if not f.exists():
                d.mkdir(exist_ok=True); r = subprocess.run([str(EXE), "--normalize", m, "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", ",".join(map(str, save)), "--threads", "8", "--init-file", str(p), "--out-dir", str(d)], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-500:]
                q = json.loads((d / "run_meta.json").read_text()); rec = dict(normalize=m, disturbance=nm, N=N, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(list((d / "states").glob("*.tri2"))), sec=q["elapsed_sec"], init_sha256=hashlib.sha256(p.read_bytes()).hexdigest(), engine_sha256=hashlib.sha256(EXE.with_suffix(".cpp").read_bytes()).hexdigest()); f.write_text(json.dumps(rec, indent=1))
                print(m, nm, rec["final_tau"], rec["stopped"], rec["sec"], flush=True)
            R.append(json.loads(f.read_text()))
    (OUT / "summary.tsv").write_text("\t".join(R[0]) + "\n" + "\n".join("\t".join(map(str, r.values())) for r in R) + "\n"); print("ALL DONE", len(R))


if __name__ == "__main__":
    main()
