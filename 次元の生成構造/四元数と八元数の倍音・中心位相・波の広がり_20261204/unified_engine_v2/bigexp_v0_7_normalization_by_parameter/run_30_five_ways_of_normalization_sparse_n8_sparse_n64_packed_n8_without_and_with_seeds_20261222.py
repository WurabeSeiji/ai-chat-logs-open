#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""対照実験：正規化のしかた 5 つ × 状態 3 つ × 種なし・種あり = 30 本。2026-12-22
正規化（エンジン v0_7 の --normalize）: none, whole, block8, cell, triangle
状態（2×2×2 の安定な配列 (+1 +1 +1 −1 −1 −1 +1 −1)）:
  sparse_n8  : N = 8、マス i,k ∈ {6,7}、j ∈ {0,1} の 8 マス
  sparse_n64 : N = 64、512 個の 8×8×8 区画全部の、同じ 8 マス（基点の状態）
  packed_n8  : N = 8、全部のマス
種あり: 1 つのマスの、i・j・k の方向の隣の 3 マスを (1 + 1/16) 倍。
  packed_n8 = マス (0,0,0) の隣 (1,0,0)(0,1,0)(0,0,1)。sparse_n64 = 区画 (0,0,0) のマス (6,0,6) の隣 (7,0,6)(6,1,6)(6,0,7)（どちらも過去の走行の初期値そのもの）。
  sparse_n8 = 同じ (7,0,6)(6,1,6)(6,0,7)（過去の走行は無い。none が基準）。
歩数: 過去の走行と同じ。種なし 40,000、種あり packed_n8 40,000・sparse_n64 5,000。過去の無い sparse_n8 の種ありは 40,000。
512 ビット、乱数なし。保存する歩は過去と同じ。
対照: none は、過去の走行の状態ファイルと全部の保存歩でバイト単位で照合する（過去のある 5 本）。違えば止まる。
出力: runs/five_ways_20261222/<正規化>/<状態>__<noseed|seed>/、summary.tsv
"""
import hashlib, json, pathlib, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
V4 = HERE.parent / "bigexp_v0_4_sparse_seed_every_step" / "runs"; EXE = HERE / "tri_normalization_by_parameter_engine"
OUT = HERE / "runs" / "five_ways_20261222"; MODES = ("none", "whole", "block8", "cell", "triangle")
PK = V4 / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
S8 = V4 / "n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216" / "ik_67__j_01__array_1"
CASES = {
    "sparse_n8__noseed": (S8, 40000), "sparse_n8__seed": (None, 40000), "packed_n8__noseed": (PK / "reference_no_change", 40000), "packed_n8__seed": (PK / "equal_eps_1over16_on_i_j_k", 40000),
    "sparse_n64__seed": (V4 / "n64_base_point_state_with_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_20261219" / "equal_eps_1over16_on_i_j_k", 5000),
    "sparse_n64__noseed": (V4 / "n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216" / "all_512_blocks__ik_67__j_01__array_1", 40000)}
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest(); first = lambda old: old / "states" / "state_tau_000000.tri2"


def seeded_sparse_n8():
    """過去の種なしの初期値の 3 マスだけを 17/16 倍（0.5 × 17/16 = 16 進の 0.88）にしたファイル"""
    p = OUT / "init_sparse_n8__seed.tri2"; out, n = [], 0
    for l in first(S8).read_text().splitlines():
        a = l.split()
        if len(a) == 5 and tuple(a[:3]) in {("7", "0", "6"), ("6", "1", "6"), ("6", "0", "7")}:
            m, x = a[3].lstrip("-").split("@"); assert m[2:].rstrip("0") == "8" and x == "0", l; n += 1; a[3] = ("-" if a[3][0] == "-" else "") + "0.88@0"; l = " ".join(a)
        out.append(l)
    assert n == 3; OUT.mkdir(parents=True, exist_ok=True); p.write_text("\n".join(out) + "\n", encoding="ascii"); return p


def main():
    rows = []
    for name, (old, last) in CASES.items():
        init = first(old) if old else seeded_sparse_n8()
        save = sorted(int(p.stem[-6:]) for p in ((old or S8) / "states").glob("*.tri2")); assert save[-1] == last
        for m in MODES:
            d = OUT / m / name; f = d / "done.json"
            if not f.exists():
                d.mkdir(parents=True, exist_ok=True)
                r = subprocess.run([str(EXE), "--normalize", m, "--prec", "512", "--steps", str(last), "--save-steps", ",".join(map(str, save)), "--threads", "8", "--init-file", str(init), "--out-dir", str(d)], capture_output=True, text=True); assert r.returncode == 0, (name, m, r.stderr)
                q = json.loads((d / "run_meta.json").read_text()); new = sorted((d / "states").glob("*.tri2"))
                rec = dict(normalize=m, state=name, init_sha256=sha(init), engine_sha256=sha(EXE.with_suffix(".cpp")), steps=last, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(new), sec=q["elapsed_sec"])
                if m == "none" and old:
                    rec["same_bytes_as_the_past_run"] = sum(sha(p) == sha(old / "states" / p.name) for p in new); assert rec["same_bytes_as_the_past_run"] == len(save) == len(new), rec
                f.write_text(json.dumps(rec, indent=1), encoding="utf-8"); print(m, name, {k: rec.get(k) for k in ("final_tau", "stopped", "saved", "same_bytes_as_the_past_run", "sec")}, flush=True)
            rows.append(json.loads(f.read_text()))
    k = ["normalize", "state", "steps", "final_tau", "stopped", "saved", "same_bytes_as_the_past_run", "sec"]
    (OUT / "summary.tsv").write_text("\t".join(k) + "\n" + "\n".join("\t".join(str(r.get(x, "-")) for x in k) for r in rows) + "\n", encoding="utf-8"); print("ALL DONE", len(rows))


main()
