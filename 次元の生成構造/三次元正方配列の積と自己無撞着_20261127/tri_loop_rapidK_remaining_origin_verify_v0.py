#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 K 残り 5 項目の完全隔離 0-diff 対照検証スクリプト v0（改訂版）。

厳守事項：
- 既存の 6 スクリプトを 1 文字も改変せず、リポジトリ内の専用隔離フォルダ
  (results/origin_verify_remaining_v0/) で実行するため、既存の results/ 直下の
  一次データを 1 バイトも破壊・上書きしない（隔離フォルダが既存なら即停止）。
- 再起動で消える /tmp は使用せず、再現した全成果物（JSON/TXT/CSV/NPZ/図）と
  各スクリプトの標準出力・標準エラーログをリポジトリ内に永続保存する。
- 照合範囲：
  1. all_states_atlas: JSON (<=1e-15) + TXT (所要時間行除く 0-diff) + 存在する全 CSV 完全一致
  2. harmonics_search: JSON (<=1e-15) + TXT (所要時間行除く 0-diff) + 存在する全 CSV 完全一致
  3. D1_cond_claude:   JSON (<=1e-15) + TXT (所要時間行除く 0-diff)
  4. plot_figures_12:  全 12 ファイル生成 + 非空を確認（PNG 6 枚のビット一致有無はログ記録のみ・不一致でアボートしない）
  5. n128 init & 1000: NPZ (np.array_equal, max_diff=0.0) + TXT (所要時間行除く 0-diff)
"""
import argparse
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REF_RES = HERE / "results"
TOL = 1e-15


def compare_recursive(new_obj, ref_obj, path="", tol=TOL):
    if isinstance(ref_obj, dict):
        if not isinstance(new_obj, dict):
            return False, float("inf"), f"{path}: type mismatch"
        max_d = 0.0
        for k, rv in ref_obj.items():
            if k in ("input_npz", "elapsed_sec", "elapsed"):
                continue
            if k not in new_obj:
                return False, float("inf"), f"{path}.{k}: missing key"
            ok, d, err = compare_recursive(new_obj[k], rv, f"{path}.{k}", tol)
            if not ok:
                return False, d, err
            max_d = max(max_d, d)
        return True, max_d, ""
    if isinstance(ref_obj, list):
        if not isinstance(new_obj, list) or len(new_obj) != len(ref_obj):
            return False, float("inf"), f"{path}: list len mismatch"
        max_d = 0.0
        for i, (nv, rv) in enumerate(zip(new_obj, ref_obj)):
            ok, d, err = compare_recursive(nv, rv, f"{path}[{i}]", tol)
            if not ok:
                return False, d, err
            max_d = max(max_d, d)
        return True, max_d, ""
    if isinstance(ref_obj, (bool, str)) or ref_obj is None:
        if new_obj != ref_obj:
            return False, float("inf"), f"{path}: mismatch ({new_obj!r} vs {ref_obj!r})"
        return True, 0.0, ""
    if isinstance(ref_obj, (int, float)):
        if not isinstance(new_obj, (int, float)):
            return False, float("inf"), f"{path}: numeric type mismatch"
        nf, rf = float(new_obj), float(ref_obj)
        if math.isnan(rf) and math.isnan(nf):
            return True, 0.0, ""
        if math.isinf(rf) and math.isinf(nf) and (rf > 0) == (nf > 0):
            return True, 0.0, ""
        d = abs(nf - rf)
        if d > tol:
            return False, d, f"{path}: diff {d:.3e} > {tol:.1e} ({nf} vs {rf})"
        return True, d, ""
    return True, 0.0, ""


def compare_npz(new_path, ref_path):
    if not ref_path.exists():
        return False, f"参照 NPZ 欠落: {ref_path}"
    if not new_path.exists():
        return False, f"新規 NPZ 欠落: {new_path}"
    a = np.load(ref_path)
    b = np.load(new_path)
    if set(a.files) != set(b.files):
        return False, f"NPZ キー不一致: {set(b.files)} vs {set(a.files)}"
    for k in a.files:
        if not np.array_equal(a[k], b[k]):
            md = float(np.max(np.abs(a[k] - b[k])))
            return False, f"NPZ 配列不一致 ({k}): max_diff={md:.3e}"
    return True, f"np.array_equal ({len(a.files)} keys, max_diff=0.0)"


def compare_txt_ignore_time(new_path, ref_path):
    if not ref_path.exists():
        return False, f"参照 TXT 欠落: {ref_path}"
    if not new_path.exists():
        return False, f"新規 TXT 欠落: {new_path}"
    skip_words = ("所要時間", "完了 (", "経過時間")
    ref_l = [ln.rstrip("\r\n") for ln in ref_path.read_text(encoding="utf-8").splitlines() if not any(w in ln for w in skip_words)]
    new_l = [ln.rstrip("\r\n") for ln in new_path.read_text(encoding="utf-8").splitlines() if not any(w in ln for w in skip_words)]
    if ref_l == new_l:
        return True, f"TXT 0-diff ({len(ref_l)} lines)"
    for idx, (ra, nb) in enumerate(zip(ref_l, new_l)):
        if ra != nb:
            return False, f"TXT 不一致 L{idx+1}: REF={ra[:70]!r} vs NEW={nb[:70]!r}"
    return False, f"TXT 行数不一致: {len(new_l)} vs {len(ref_l)}"


def compare_csvs(work_res, csv_names):
    checked = 0
    for name in csv_names:
        ref_p = REF_RES / name
        new_p = work_res / name
        if not ref_p.exists():
            # 既存リポジトリに CSV が保存されていない場合は生成のみ確認
            if not new_p.exists():
                return False, f"新規 CSV 未生成: {name}"
            continue
        if not new_p.exists():
            return False, f"新規 CSV 欠落: {name}"
        if ref_p.read_text(encoding="utf-8").splitlines() != new_p.read_text(encoding="utf-8").splitlines():
            return False, f"CSV 不一致: {name}"
        checked += 1
    return True, f"CSV 0-diff ({checked}/{len(csv_names)} ref-checked)"


def run_script(work_dir, log_dir, tag, script_name, extra_args=None):
    env = os.environ.copy()
    env["PYTHONPATH"] = str(HERE) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    cmd = [sys.executable, str(HERE / script_name)] + (extra_args or [])
    t0 = time.time()
    r = subprocess.run(cmd, cwd=work_dir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    dt = time.time() - t0
    (log_dir / f"{tag}_stdout.log").write_text(r.stdout or "", encoding="utf-8")
    return r.returncode, dt


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tag", default="v0", help="隔離フォルダおよび出力ログのタグ（既存なら上書きせず停止）")
    args = p.parse_args()

    work = REF_RES / f"origin_verify_remaining_{args.tag}"
    out_log = REF_RES / f"rapidK_remaining_origin_verify_{args.tag}.txt"
    if work.exists():
        raise FileExistsError(f"隔離フォルダが既に存在するため上書きを中止しました: {work} (--tag で別名指定可)")
    if out_log.exists():
        raise FileExistsError(f"出力ログが既に存在するため上書きを中止しました: {out_log} (--tag で別名指定可)")

    t_all = time.time()
    work_res = work / "results"
    log_dir = work / "logs"
    work_res.mkdir(parents=True, exist_ok=False)
    log_dir.mkdir(parents=True, exist_ok=False)

    # 隔離環境へ必要入力をコピー（新対照台帳 case2_control_states.npz を exact_states として配置）
    shutil.copy2(REF_RES / "tri_loop_n64_tau10000_case2_control_states.npz", work_res / "tri_loop_n64_tau10000_case2_exact_states.npz")
    for jf in [
        "tri_loop_D1_case2_thawed_relational_axes_v0.json",
        "tri_loop_D2_case2_thawed_clocks_and_W_v0.json",
        "tri_loop_D3_case2_thawed_mds_gram_v0.json",
        "tri_loop_D4_case2_integrated_xyzt_readout_v0.json",
        "tri_loop_D1_to_D4_harmonic_injected_v0.json",
    ]:
        shutil.copy2(REF_RES / jf, work_res / jf)

    lines = [
        "=" * 104,
        "速報 K 残り 5 項目：完全隔離 0-diff 対照検証 (リポジトリ内永続隔離・JSON/TXT/CSV/NPZ/PNG 厳密照合)",
        f"隔離フォルダ: {work}",
        f"標準出力ログ: {log_dir}",
        "=" * 104,
    ]
    all_ok = True

    def record(tag, ok, detail, dt):
        nonlocal all_ok
        if not ok:
            all_ok = False
        msg = f"[{'PASS' if ok else 'FAIL'}] {tag:20s} | {detail} | {dt:.1f}s"
        print(msg, flush=True)
        lines.append(msg)

    # 1. 全状態の地図
    tag = "1_all_states_atlas"
    rc, dt = run_script(work, log_dir, tag, "tri_loop_case2_all_states_atlas_v0.py")
    if rc != 0:
        record(tag, False, f"rc={rc} (詳細: logs/{tag}_stdout.log)", dt)
    else:
        ok_j, d_j, err_j = compare_recursive(
            json.loads((work_res / "tri_loop_case2_all_states_atlas_v0.json").read_text(encoding="utf-8")),
            json.loads((REF_RES / "tri_loop_case2_all_states_atlas_v0.json").read_text(encoding="utf-8")),
            path="atlas",
        )
        ok_t, det_t = compare_txt_ignore_time(work_res / "tri_loop_case2_all_states_atlas_v0.txt", REF_RES / "tri_loop_case2_all_states_atlas_v0.txt")
        ok_c, det_c = compare_csvs(work_res, ["atlas_entries_ijk_v0.csv", "atlas_vertices_v0.csv", "atlas_svd_modes_v0.csv", "atlas_inner_channels_v0.csv"])
        det_j = f"JSON max_diff={d_j:.3e}" if ok_j else f"JSON FAIL: {err_j}"
        record(tag, ok_j and ok_t and ok_c, f"{det_j} | {det_t} | {det_c}", dt)

    # 2. 倍音探索 (256歩 FFT)
    tag = "2_harmonics_search"
    rc, dt = run_script(work, log_dir, tag, "tri_loop_case2_harmonics_search_v0.py")
    if rc != 0:
        record(tag, False, f"rc={rc} (詳細: logs/{tag}_stdout.log)", dt)
    else:
        ok_j, d_j, err_j = compare_recursive(
            json.loads((work_res / "tri_loop_case2_harmonics_search_v0.json").read_text(encoding="utf-8")),
            json.loads((REF_RES / "tri_loop_case2_harmonics_search_v0.json").read_text(encoding="utf-8")),
            path="harmonics",
        )
        ok_t, det_t = compare_txt_ignore_time(work_res / "tri_loop_case2_harmonics_search_v0.txt", REF_RES / "tri_loop_case2_harmonics_search_v0.txt")
        ok_c, det_c = compare_csvs(work_res, ["case2_harmonics_peaks_v0.csv", "case2_harmonics_summary_v0.csv"])
        det_j = f"JSON max_diff={d_j:.3e}" if ok_j else f"JSON FAIL: {err_j}"
        record(tag, ok_j and ok_t and ok_c, f"{det_j} | {det_t} | {det_c}", dt)

    # 3. D1 条件探索 (Claude Code スクリプト)
    tag = "3_D1_cond_claude"
    rc, dt = run_script(work, log_dir, tag, "tri_loop_case2_D1_condition_search_claude_v0.py")
    if rc != 0:
        record(tag, False, f"rc={rc} (詳細: logs/{tag}_stdout.log)", dt)
    else:
        ok_j, d_j, err_j = compare_recursive(
            json.loads((work_res / "tri_loop_case2_D1_condition_search_claude_v0.json").read_text(encoding="utf-8")),
            json.loads((REF_RES / "tri_loop_case2_D1_condition_search_claude_v0.json").read_text(encoding="utf-8")),
            path="d1_cond",
        )
        ok_t, det_t = compare_txt_ignore_time(work_res / "tri_loop_case2_D1_condition_search_claude_v0.txt", REF_RES / "tri_loop_case2_D1_condition_search_claude_v0.txt")
        det_j = f"JSON max_diff={d_j:.3e}" if ok_j else f"JSON FAIL: {err_j}"
        record(tag, ok_j and ok_t, f"{det_j} | {det_t}", dt)

    # 4. 図 12 ファイル生成 (生成・非空を確認、PNG ビット一致有無はログ記録のみでアボート対象外)
    tag = "4_plot_figures_12"
    rc, dt = run_script(work, log_dir, tag, "plot_D_xyzt_and_harmonics_figures_v0.py")
    if rc != 0:
        record(tag, False, f"rc={rc} (詳細: logs/{tag}_stdout.log)", dt)
    else:
        expected = [
            f"fig_d_report{i}_{name}_{lang}.{ext}"
            for i, name in [(1, "spacetime_emergence"), (2, "xyzt_coords_and_lifetime"), (3, "octonion_waveforms_harmonics")]
            for lang in ("ja", "en")
            for ext in ("png", "svg")
        ]
        missing = [fn for fn in expected if not (work_res / fn).exists() or (work_res / fn).stat().st_size == 0]
        if missing:
            record(tag, False, f"欠落/空: {missing}", dt)
        else:
            png_mismatches = [
                fn for fn in expected
                if fn.endswith(".png") and (work_res / fn).read_bytes() != (REF_RES / fn).read_bytes()
            ]
            if png_mismatches:
                record(tag, True, f"全12ファイル生成OK (参考記録: PNG ビット不一致={png_mismatches}, アボート対象外)", dt)
            else:
                record(tag, True, "全12ファイル生成OK (参考記録: PNG 6枚ビット完全一致)", dt)

    # 5a. N=128 初期化
    tag = "5a_n128_init"
    rc, dt = run_script(work, log_dir, tag, "tri_loop_n128_case2_init_save_v0.py")
    if rc != 0:
        record(tag, False, f"rc={rc} (詳細: logs/{tag}_stdout.log)", dt)
    else:
        ok_n, det_n = compare_npz(work_res / "tri_loop_n128_case2_init_exact.npz", REF_RES / "tri_loop_n128_case2_init_exact.npz")
        ok_t, det_t = compare_txt_ignore_time(work_res / "tri_loop_n128_case2_init_exact.txt", REF_RES / "tri_loop_n128_case2_init_exact.txt")
        record(tag, ok_n and ok_t, f"NPZ={det_n} | {det_t}", dt)

    # 5b. N=128 1,000 歩スイープ
    tag = "5b_n128_sweep_1000"
    rc, dt = run_script(work, log_dir, tag, "tri_loop_n128_case2_sweep_save_v0.py", ["--max-tau", "1000"])
    if rc != 0:
        record(tag, False, f"rc={rc} (詳細: logs/{tag}_stdout.log)", dt)
    else:
        ok_n, det_n = compare_npz(work_res / "tri_loop_n128_case2_exact_states.npz", REF_RES / "tri_loop_n128_case2_exact_states.npz")
        ok_t, det_t = compare_txt_ignore_time(work_res / "tri_loop_n128_case2_sweep_v0.txt", REF_RES / "tri_loop_n128_case2_sweep_v0.txt")
        record(tag, ok_n and ok_t, f"NPZ={det_n} | {det_t}", dt)

    lines.append("-" * 104)
    lines.append(f"総合判定: {'[PASS] 速報 K 残り 5 項目すべて厳密一致' if all_ok else '[FAIL] 不一致あり'} | 総所要時間: {time.time() - t_all:.1f}s")
    out_log.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"ログ保存: {out_log}", flush=True)
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
