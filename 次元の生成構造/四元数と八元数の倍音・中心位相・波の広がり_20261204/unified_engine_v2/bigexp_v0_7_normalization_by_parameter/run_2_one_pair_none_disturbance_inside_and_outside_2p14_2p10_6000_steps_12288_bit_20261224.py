#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ、塊の「中」と外の両方に乱れ（2^-14 と 2^-10）。正規化なし、6,000 歩、12,288 ビット。2026-12-24
run_2_one_pair_none_disturbance_…_20261222.py（乱れは粒の塊の外の 656 マスだけ）との違いは 1 点だけ：同じ式の乱れ 2^e × 4 × cos(√2 n) を、板 0..4 の 720 マス全部に足す（粒の塊の中の 64 マスでは、粒の値に足す）。
粒・精度・歩数・保存する歩は同じ。乱数なし。割り算なし。
走らせる前の予想（1 次の計算から）: 塊の中の崩れは育たず、外の割合も育ち続けず、位相は動き続ける。外れるなら、2 次以上の効き方がある。
確認: 0・1 歩目を、定義どおりの和（倍精度）と比べる。塊の外の席の初期値が、12/22 の走行の初期値と文字列で同じこと。
出力: runs/one_pair_inside_and_outside_6000_steps_20261224/none__<乱れ>/、init_<乱れ>.tri2、summary.tsv
"""
import hashlib, importlib, json, shutil, subprocess
import mpmath as mp
import numpy as np
R3 = importlib.import_module("run_3_controls_of_the_one_pair_phase_zero_all_units_one_two_pairs_on_other_plates_none_2p14_6000_steps_12288_bit_20261223"); R6 = R3.R6; H = R6.HERE; ROOT = next(p for p in H.parents if (p / ".git").exists()); OUT = H / "runs/one_pair_inside_and_outside_6000_steps_20261224"; PAST = H / "runs/one_pair_none_6000_steps_20261222"
PREC, STEPS, N = 12288, 6000, 12; DIST = {"2p14": -14, "2p10": -10}; sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest(); SAVE = sorted(set(range(101)) | {t + d for t in range(100, STEPS, 10) for d in (0, 1)} | set(range(STEPS - 100, STEPS + 1)))


def init(nm, e):
    T = {q: mp.mpf(v.numerator) / v.denominator for q, v in R6.pair().items()}; a, r2 = mp.ldexp(mp.mpf(4), e), mp.sqrt(2)
    for n in range(720):
        q = (n // 12 % 12, n // 144, n % 12); T[q] = T.get(q, mp.mpf(0)) + a * mp.cos(r2 * n)
    L = [f"{i} {j} {k} {R6.hexa(v)}" for (i, j, k), v in sorted(T.items())]; p = OUT / f"init_{nm}.tri2"; p.write_text("\n".join(["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(L)}", "FORMAT BIGEXP_HEX"] + L) + "\n", encoding="ascii")
    f = lambda x: {tuple(map(int, l.split()[:3])): l for l in x.read_text().splitlines() if l[:1].isdigit()}; new, old = f(p), f(PAST / p.name); out = [q for q in new if not R6.inside(*q)]; assert len(new) == 720 and len(out) == 656 and all(new[q] == old[q] for q in out); assert sum(new[q] != old.get(q) for q in new if R6.inside(*q)) == 64
    D = np.zeros((N,) * 3)
    for q, v in T.items():
        D[q] = float(v)
    return p, D


def main():
    OUT.mkdir(parents=True, exist_ok=True); R6.PREC = PREC; mp.mp.prec = PREC + 128; R = []
    for nm, e in DIST.items():
        d = OUT / f"none__{nm}"; f = d / "done.json"
        if not f.exists():
            assert shutil.disk_usage(OUT).free > 8e9, "less than 8 GB free"; p, D = init(nm, e); d.mkdir(exist_ok=True)
            def go(o, steps, sv):
                r = subprocess.run([str(R6.EXE), "--normalize", "none", "--prec", str(PREC), "--steps", str(steps), "--save-steps", ",".join(map(str, sv)), "--threads", "8", "--init-file", str(p.relative_to(ROOT)), "--out-dir", str(o.relative_to(ROOT))], capture_output=True, text=True, cwd=ROOT); assert r.returncode == 0, r.stderr[-500:]
            c = OUT / f"check_first_step__{nm}"; go(c, 1, [0, 1]); x = R3.first_step_check(c, D); print(nm, "first step against the definition", x, flush=True); assert max(x) < 1e-13
            go(d, STEPS, SAVE); q = json.loads((d / "run_meta.json").read_text()); S = sorted((d / "states").glob("*.tri2")); assert len(S) == len(SAVE); (d / "states_sha256.tsv").write_text("file\tsha256\n" + "".join(f"{s.name}\t{sha(s)}\n" for s in S))
            rec = dict(normalize="none", disturbance_inside_and_outside=nm, N=N, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(S), check_step_0=x[0], check_step_1=x[1], sec=q["elapsed_sec"], init_sha256=sha(p), engine_source_sha256=sha(R6.EXE.with_suffix(".cpp"))); f.write_text(json.dumps(rec, indent=1) + "\n"); print(rec, flush=True)
        R.append(json.loads(f.read_text()))
    (OUT / "summary.tsv").write_text("\t".join(R[0]) + "\n" + "\n".join("\t".join(map(str, r.values())) for r in R) + "\n"); print("ALL DONE", len(R))


if __name__ == "__main__":
    main()
