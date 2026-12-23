#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""対照：粒 2 つ（同じ 2 つの位置、板 0..3 と 4..7）を、乱れなしで走らせる。正規化なし、6,000 歩、12,288 ビット。2026-12-23
run_3_controls_…py の two_pairs と、乱れを入れないことだけが違う（粒の外の席は全部、厳密に 0。値が 0 の席は保存形式の都合で書かれない）。保存する歩も同じ。
確認: 0・1 歩目を、定義どおりの和（倍精度）と比べる。
出力: runs/one_pair_3_controls_6000_steps_20261223/none__two_pairs_no_disturbance/、init_two_pairs_no_disturbance.tri2
"""
import hashlib, importlib, json, subprocess
import mpmath as mp
import numpy as np

R3 = importlib.import_module("run_3_controls_of_the_one_pair_phase_zero_all_units_one_two_pairs_on_other_plates_none_2p14_6000_steps_12288_bit_20261223"); R6, OUT, PREC, STEPS, N = R3.R6, R3.OUT, R3.PREC, R3.STEPS, R3.N


def main():
    R6.PREC = PREC; mp.mp.prec = PREC + 128; c = "two_pairs_no_disturbance"; d = OUT / f"none__{c}"; p = OUT / f"init_{c}.tri2"; P = R3.cells("two_pairs"); assert sum(v * v for v in P.values()) == 32
    T = {q: mp.mpf(v.numerator) / v.denominator for q, v in P.items()}; L = [f"{i} {j} {k} {R6.hexa(v)}" for (i, j, k), v in sorted(T.items())]
    p.write_text("\n".join(["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(L)}", "FORMAT BIGEXP_HEX"] + L) + "\n", encoding="ascii")
    D = np.zeros((N,) * 3)
    for q, v in T.items():
        D[q] = float(v)
    save = sorted(set(range(101)) | {t + e for t in range(100, STEPS, 50) for e in (0, 1)} | set(range(STEPS - 100, STEPS + 1))); d.mkdir(exist_ok=True)
    r = subprocess.run([str(R6.EXE), "--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", ",".join(map(str, save)), "--threads", "8", "--init-file", str(p), "--out-dir", str(d)], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-500:]
    e = R3.first_step_check(d, D); assert max(e) < 1e-13; q = json.loads((d / "run_meta.json").read_text())
    rec = dict(normalize="none", case=c, disturbance="none", N=N, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(list((d / "states").glob("*.tri2"))), check_step_0=e[0], check_step_1=e[1], sec=q["elapsed_sec"], init_sha256=hashlib.sha256(p.read_bytes()).hexdigest(), engine_sha256=hashlib.sha256(R6.EXE.with_suffix(".cpp").read_bytes()).hexdigest())
    (d / "done.json").write_text(json.dumps(rec, indent=1)); print(rec)


if __name__ == "__main__":
    main()
