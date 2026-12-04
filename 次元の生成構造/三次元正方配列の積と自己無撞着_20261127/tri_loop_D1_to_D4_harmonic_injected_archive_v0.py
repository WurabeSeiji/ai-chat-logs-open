#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
対照台帳 ②：最新実験（速報 K の直交 4 スロット注入 6 ケース、1,000 歩）の
初期値 (t=0) およびチェックポイント (t=100, 250, 500, 750, 1000) 状態保存・0-diff 検証スクリプト v0。

厳守事項：
- 既存の tri_loop_D1_to_D4_harmonic_injected_v0.py と完全同一の初期状態生成 (build_injected_state)
  および完全同一のステップ更新 (step_tri) を使用。乱数ゼロ・圧縮ゼロ。
- 唯一の変更は、t in (0, 100, 250, 500, 750, 1000) の状態 U.copy() を新規 .npz へ保存し、
  既存の results/tri_loop_D1_to_D4_harmonic_injected_v0.json と全ケース全チェックポイントの
  ||P|| およびスロットエネルギー E が一致することを自動検証する点のみ。
- 既存ファイルは一切上書きしない。

使い方:
  /usr/bin/python3 tri_loop_D1_to_D4_harmonic_injected_archive_v0.py
"""
import json
import os
import sys
import time
import numpy as np

from tri_loop_large_crystal_v0 import tri_prod_fast
from tri_loop_case2_harmonic_channel_injection_v0 import (
    build_injected_state,
    extract_slot_complex,
)

NPZ_IN = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
REF_JSON = "results/tri_loop_D1_to_D4_harmonic_injected_v0.json"
OUT_NPZ = "results/tri_loop_D1_to_D4_harmonic_injected_control_states.npz"
OUT_TXT = "results/tri_loop_D1_to_D4_harmonic_injected_archive_check.txt"

N_STEPS = 1000
SAVE_STEPS = (0, 100, 250, 500, 750, 1000)


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    if not os.path.exists(NPZ_IN):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_IN}")

    data = np.load(NPZ_IN)
    U_s2 = data["U_tau1000"]
    U_s3 = data["U_tau5000"]

    cases = [
        ("S2_ctrl", U_s2.copy()),
        ("S2_PatA_eps1.00", build_injected_state(U_s2, [(2, 1.0, 0.25, "same_outer"), (3, 1.0, 0.50, "same_outer"), (4, 1.0, 0.75, "same_outer")])),
        ("S2_PatC_windowed", build_injected_state(U_s2, [(2, 0.375, 0.25, "same_outer"), (3, 0.250, 0.50, "same_outer"), (4, 0.125, 0.75, "same_outer")])),
        ("S2_PatB1_outer_mod", build_injected_state(U_s2, [(2, 0.20, 0.25, "outer_axis_weight"), (3, 0.20, 0.50, "outer_axis_weight"), (4, 0.20, 0.75, "outer_axis_weight")])),
        ("S3_ctrl", U_s3.copy()),
        ("S3_PatC_windowed", build_injected_state(U_s3, [(2, 0.375, 0.25, "same_outer"), (3, 0.250, 0.50, "same_outer"), (4, 0.125, 0.75, "same_outer")])),
    ]

    if not os.path.exists(REF_JSON):
        raise FileNotFoundError(f"参照 JSON が存在しません（対照検証不可）: {REF_JSON}")
    ref_data = json.load(open(REF_JSON, "r", encoding="utf-8"))
    ref_map = {r["label"]: r for r in ref_data["results"]}

    saved = {}
    lines = []
    max_nrm_diff = 0.0
    max_e_diff = 0.0

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 80)
    log("対照台帳 ②：直交 4 スロット注入 6 ケース状態保存 ＆ 0-diff 検証 (t=0..1000)")
    log("=" * 80)

    for label, U0 in cases:
        U = U0.copy()
        saved[f"{label}__t0"] = U.copy()
        cp_rec = {}
        nrm_first = None

        for t in range(1, N_STEPS + 1):
            U, nrm = step_tri(U)
            if t == 1:
                nrm_first = nrm
            if t in SAVE_STEPS:
                saved[f"{label}__t{t}"] = U.copy()
                e_cur, _, _, _ = extract_slot_complex(U)
                cp_rec[t] = (nrm, list(e_cur))

        if label in ref_map:
            ref = ref_map[label]
            max_nrm_diff = max(max_nrm_diff, abs(nrm_first - ref["nrm_start"]))
            for cp in ref["checkpoints"]:
                st = cp["step"]
                rnrm, re_vec = cp_rec[st]
                max_nrm_diff = max(max_nrm_diff, abs(rnrm - cp["nrm"]))
                for a, b in zip(re_vec, cp["E"]):
                    max_e_diff = max(max_e_diff, abs(a - b))

        n1000, e1000 = cp_rec[1000]
        log(f"  {label:20s} | ||P||_1={nrm_first:.6f} -> ||P||_1000={n1000:.6f} | E_1000={[round(x, 4) for x in e1000]}")

    log("-" * 80)
    log(f"既存 JSON 照合 ({REF_JSON}): max_nrm_diff={max_nrm_diff:.3e}, max_E_diff={max_e_diff:.3e}")
    if max_nrm_diff > 1e-15 or max_e_diff > 1e-15:
        log("[FAIL] 既存結果との不一致を検出したため .npz は保存しません（基準: <= 1e-15）。")
        with open(OUT_TXT, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        sys.exit(1)

    log("[PASS] 0-diff 完全一致を確認しました（<= 1e-15）。")
    np.savez_compressed(OUT_NPZ, **saved)
    log(f"保存完了: {OUT_NPZ} ({len(saved)} 状態, 所要時間 {time.time() - t0:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
