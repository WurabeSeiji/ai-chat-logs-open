#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""対照実験：性質の分かっている過去の代表的な走行 12 通りを、系 0（Tri のまま）と系 R（板ごとに大きさ 1）で、同じ初期値・同じ歩で走らせる。2026-12-22
目的: 正規化を入れたことだけで何が変わるかを、過去の走行を原点にして測る。新しい初期値は使わない。
1. 系 0 は、保存する全部の歩の状態ファイルを、過去の走行（bigexp_v0_3, v0_4）の状態ファイルとバイト単位で照合する。違えば止まる。
2. 系 R は、同じ初期値を --set-plates-to-1-at-start で始める。割った量は divided_sizes.tsv に全桁残る。
精度 512 ビット。初期値・種・歩は過去の run_meta.json から読む。乱数なし。
照合が済んだ系 0 の状態ファイルは、過去のものと同じなので消し、sha256 の一覧（states_sha256.tsv）を残す。
使い方: python3 このファイル [名前 ...]   （名前なしは全部。終わっているものは飛ばす）
出力: runs/control_past_runs_20261222/{system_0,system_R}/<名前>/、summary.tsv
"""
import hashlib, json, pathlib, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
UE = HERE.parent
OUT = HERE / "runs" / "control_past_runs_20261222"
V3, V4 = UE / "bigexp_v0_3_sparse_fullsave" / "runs", UE / "bigexp_v0_4_sparse_seed_every_step" / "runs"
PK = V4 / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
CY = V4 / "n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_with_reference_20261219"
CASES = {  # 名前: (過去の走行, 歩)
    "n8_table_no_seed": (V3 / "n8_n64_no_seed_tau5000_20261214" / "n8_no_seed", 5000),
    "n8_table_seed_1over10000": (V3 / "n8_n64_same_form_series_tau5000_20261214" / "n8_form_of_n64_eps_1over10000", 5000),
    "n8_packed_no_seed": (PK / "reference_no_change", 10000),
    "n8_packed_equal_seeds": (PK / "equal_eps_1over16_on_i_j_k", 10000),
    "n8_packed_different_seeds": (PK / "different_eps_i_1over16__j_1over32__k_1over64", 10000),
    "n64_32_pairs_diagonal": (V4 / "n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_swap_3_cycle_and_32_cycle_20261218" / "diagonal", 5000),
    "n64_32_cycle_no_seed": (CY / "reference_no_change", 5000),
    "n64_32_cycle_equal_seeds": (CY / "equal_eps_1over16_on_i_j_k", 5000),
    "n64_table_no_seed": (V3 / "n8_n64_no_seed_tau5000_20261214" / "n64_no_seed", 5000),
    "n64_table_thin_seed": (V3 / "n8_n64_same_form_series_tau5000_20261214" / "n64_form_of_n512_eps_1over640000", 5000),
    "n64_base_point_no_seed": (V4 / "n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216" / "all_512_blocks__ik_67__j_01__array_1", 5000),
    "n64_base_point_one_cell_17over16": (V4 / "n64_base_point_state_with_one_cell_times_1_plus_1over16_rerun_to_16000_every_step_saved_from_15000_to_16000_20261218" / "block_000_one_cell_606_times_1_plus_1over16", 16000),
}
ENG = {"system_0": HERE / "system_0_tri_only" / "tri_system_0_engine", "system_R": HERE / "system_R_every_plate_size_1" / "tri_system_R_engine"}
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def steps_to_save(old, last):
    t = sorted(int(p.stem[-6:]) for p in (old / "states").glob("state_tau_*.tri2"))
    # N = 8 の詰めた状態は 20 歩おきに保存されている。全部使う。N = 64 の 15000〜16000 は 15400〜15440 だけ毎歩、ほかは 20 歩おき
    return [x for x in t if x <= last and not (15000 < x < 16000 and not 15400 <= x <= 15440 and x % 20)]


def main():
    names = sys.argv[1:] or list(CASES)
    for name in names:
        old, last = CASES[name]; meta = json.loads((old / "run_meta.json").read_text(encoding="utf-8")); save = steps_to_save(old, last)
        assert meta["is_pure_tri"] and meta["prec_bits_requested"] == 512 and meta["tau_start"] == 0, name
        for sysn, exe in ENG.items():
            d = OUT / sysn / name
            if (d / "done.json").exists():
                print("skip", sysn, name); continue
            d.mkdir(parents=True, exist_ok=True)
            cmd = [str(exe), "--prec", "512", "--steps", str(last), "--save-steps", ",".join(map(str, save)), "--threads", "8", "--out-dir", str(d)]
            if meta["init_file"]:
                f = pathlib.Path(meta["init_file"])
                if not f.exists():
                    c = [p for p in (old / f.name, old.parent / f.name, old.parent / "init" / f.name) if p.exists()]; assert c, (name, f.name); f = c[0]
                cmd += ["--init-file", str(f)]
            else:
                cmd += ["--init", meta["init_builtin"]]
            for s in meta["seeds"]:
                cmd += ["--seed", f"{s['i']},{s['j']},{s['k']},{s['val']}"]
            if sysn == "system_R":
                cmd.append("--set-plates-to-1-at-start")
            r = subprocess.run(cmd, capture_output=True, text=True)
            (d / "stdout.txt").write_text(r.stdout + r.stderr, encoding="utf-8")
            assert r.returncode == 0, (name, sysn, r.stderr[-300:])
            m = json.loads((d / "run_meta.json").read_text(encoding="utf-8"))
            new = sorted((d / "states").glob("*.tri2")); same = 0
            rec = {"old_run": str(old.relative_to(UE)), "engine_sha256": sha(exe.with_suffix(".cpp")), "stopped": m["stopped_reason"], "final_tau": m["final_tau"], "sec": m["elapsed_sec"], "states": len(new)}
            if sysn == "system_0":
                L = []
                for p in new:
                    a, b = sha(p), sha(old / "states" / p.name); L.append(f"{p.name}\t{a}\t{a == b}"); same += a == b
                (d / "states_sha256.tsv").write_text("file\tsha256\tsame_as_old_run\n" + "\n".join(L) + "\n", encoding="utf-8")
                rec["states_same_as_old"] = same
                # 軌跡も同じ列を行ごとに比べる
                ta = (d / "trajectory.tsv").read_text().splitlines(); tb = (old / "trajectory.tsv").read_text().splitlines()[:len(ta)]
                rec["trajectory_rows"], rec["trajectory_rows_same"] = len(ta), sum(x == y for x, y in zip(ta, tb))
                assert same == len(new) == len(save) and rec["trajectory_rows"] == rec["trajectory_rows_same"], (name, "system 0 differs from the old run", rec)
                for p in new:
                    p.unlink()
            (d / "done.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
            print(sysn, name, rec, flush=True)
    rows = ["system\tname\t" + "\t".join(("final_tau", "stopped", "states", "states_same_as_old", "trajectory_rows", "trajectory_rows_same", "sec"))]
    for sysn in ENG:
        for name in CASES:
            f = OUT / sysn / name / "done.json"
            if f.exists():
                q = json.loads(f.read_text()); rows.append(f"{sysn}\t{name}\t" + "\t".join(str(q.get(k, "-")) for k in ("final_tau", "stopped", "states", "states_same_as_old", "trajectory_rows", "trajectory_rows_same", "sec")))
    (OUT / "summary.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")


main()
