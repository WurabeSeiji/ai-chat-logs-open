#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""最初の確認：2×2×2 の安定な配列（配列 1）を置いたスカスカの状態とギチギチの状態は、板ごとに正規化した系 R でも、種なしで保たれるか。2026-12-22
これが保たれなければ、系 R のほかの走行は読めない。過去に系 0 と同じ規則で走らせた 4 本と、同じ初期値・同じ歩・512 ビット。
  sparse_n8   : N = 8、1 区画の 8 マス（i,k ∈ {6,7}、j ∈ {0,1}）    40,000 歩
  packed_n8   : N = 8、64 か所全部                                     40,000 歩
  sparse_n64  : N = 64、512 区画の同じ 8 マス（基点の状態）            40,000 歩
  packed_n64  : N = 64、32,768 か所全部                                    100 歩
初期値は過去の走行の state_tau_000000.tri2 そのもの。系 R は --set-plates-to-1-at-start（板の大きさは全部等しいので、形は変わらない）。
判定（保存した全部の歩。文字列のまま比べ、丸めを入れない）:
  1. 0 でないマスの集合が、過去の走行（系 0）の同じ歩と同じ
  2. 符号が、過去の走行の同じ歩と全部同じ
  3. |値| が、全部のマスで 1 ビットも違わない（仮数の文字列と指数が 1 種類）
1〜3 が全部の歩で成り立てば「保たれる」。
系 0 も同じ歩で走らせ、過去の状態とバイト単位で照合する（--system-0 を付けたとき）。
使い方: python3 このファイル [--system-0] 名前 ...    出力: runs/first_check_2x2x2_20261222/
"""
import hashlib, json, pathlib, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
V4 = HERE.parent / "bigexp_v0_4_sparse_seed_every_step" / "runs"
OUT = HERE / "runs" / "first_check_2x2x2_20261222"
CASES = {
    "sparse_n8": (V4 / "n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216" / "ik_67__j_01__array_1", 40000),
    "packed_n8": (V4 / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219" / "reference_no_change", 40000),
    "sparse_n64": (V4 / "n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216" / "all_512_blocks__ik_67__j_01__array_1", 40000),
    "packed_n64": (V4 / "n64_all_32768_positions_filled_reference_and_cell_000_times_1_plus_eps_to_100_steps_20261218" / "reference", 100),
}
ENG = {"system_R": HERE / "system_R_every_plate_size_1" / "tri_system_R_engine", "system_0": HERE / "system_0_tri_only" / "tri_system_0_engine"}
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def cells(p):
    d = {}
    for l in open(p, encoding="ascii"):
        if l[0] == "#" or l[0].isalpha():
            continue
        a = l.split(); d[tuple(a[:3])] = (a[3][0] == "-", a[3].lstrip("-"), a[4])
    return d


def main():
    s0 = "--system-0" in sys.argv; sysn = "system_0" if s0 else "system_R"
    for name in [a for a in sys.argv[1:] if not a.startswith("--")] or list(CASES):
        old, last = CASES[name]; d = OUT / sysn / name
        if (d / "verdict.json").exists():
            print("skip", sysn, name); continue
        olds = sorted((old / "states").glob("*.tri2")); t = [int(p.stem[-6:]) for p in olds]; assert t[-1] == last
        d.mkdir(parents=True, exist_ok=True)
        cmd = [str(ENG[sysn]), "--prec", "512", "--steps", str(last), "--save-steps", ",".join(map(str, t)), "--threads", "8", "--out-dir", str(d), "--init-file", str(olds[0])] + ([] if s0 else ["--set-plates-to-1-at-start"])
        r = subprocess.run(cmd, capture_output=True, text=True); assert r.returncode == 0, r.stderr
        new = sorted((d / "states").glob("*.tri2")); assert [p.name for p in new] == [p.name for p in olds]
        v = {"system": sysn, "engine_sha256": sha(ENG[sysn].with_suffix(".cpp")), "init_sha256": sha(olds[0]), "steps": last, "saved": len(new), "sec": json.loads((d / "run_meta.json").read_text())["elapsed_sec"]}
        if s0:
            v["same_bytes_as_the_past_run"] = sum(sha(a) == sha(b) for a, b in zip(new, olds)); v["kept"] = v["same_bytes_as_the_past_run"] == len(new)
        else:
            c = s = m = 0; bad = None
            for a, b in zip(new, olds):
                A, B = cells(a), cells(b); x = A.keys() == B.keys(); y = x and all(A[k][0] == B[k][0] for k in A); z = len({(w[1], w[2]) for w in A.values()}) == 1
                c += x; s += y; m += z
                if bad is None and not (x and y and z):
                    bad = int(a.stem[-6:])
            v.update(cells=len(A), same_cells=c, same_signs=s, one_size=m, first_step_that_differs=bad, kept=bad is None)
        (d / "verdict.json").write_text(json.dumps(v, indent=1), encoding="utf-8"); print(name, v, flush=True)
        if s0 or name == "packed_n64":      # 系 0 は過去と同じなので消す。N = 64 のギチギチは 1 個 4.5 MB なので最初と最後の 2 歩だけ残す
            keep = set() if s0 else {0, 1, 99, 100}
            for p in new:
                if int(p.stem[-6:]) not in keep:
                    p.unlink()


main()
