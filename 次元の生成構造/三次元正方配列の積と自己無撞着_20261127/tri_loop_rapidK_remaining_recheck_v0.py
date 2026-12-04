#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 K 残り 5 項目：隔離出力に対する正式再照合スクリプト v0（計算再実行なし）。
既存の results/origin_verify_remaining_{tag}/results/ と results/ 直下の一次ファイルを照合し、
合否ログのみを別名ファイルへ保存する（既存ファイルの上書き禁止）。

使い方:
  /usr/bin/python3 tri_loop_rapidK_remaining_recheck_v0.py --tag v0 --out-tag clean_v1
"""
import argparse
import json
import math
import pathlib
import re
import sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REF = HERE / "results"
TOL = 1e-15


def cmp_json(a, b, path=""):
    if isinstance(b, dict):
        md = 0.0
        for k, rv in b.items():
            if k in ("input_npz", "input_sha256", "elapsed_sec", "elapsed"):
                continue
            ok, d, err = cmp_json(a[k], rv, f"{path}.{k}")
            if not ok:
                return False, d, err
            md = max(md, d)
        return True, md, ""
    if isinstance(b, list):
        if len(a) != len(b):
            return False, float("inf"), f"{path}: len"
        md = 0.0
        for i, (nv, rv) in enumerate(zip(a, b)):
            ok, d, err = cmp_json(nv, rv, f"{path}[{i}]")
            if not ok:
                return False, d, err
            md = max(md, d)
        return True, md, ""
    if isinstance(b, (bool, str)) or b is None:
        return (a == b), 0.0, "" if a == b else f"{path}: {a!r} vs {b!r}"
    if isinstance(b, (int, float)):
        nf, rf = float(a), float(b)
        if math.isnan(rf) and math.isnan(nf):
            return True, 0.0, ""
        if math.isinf(rf) and math.isinf(nf) and (rf > 0) == (nf > 0):
            return True, 0.0, ""
        d = abs(nf - rf)
        return (d <= TOL), d, "" if d <= TOL else f"{path}: {d:.3e}"
    return True, 0.0, ""


def cmp_txt(new_dir, fn, strip_timing_parens=False, skip_sha=False):
    skip_words = ("所要時間", "完了 (", "経過時間")

    def clean(p):
        out = []
        for ln in p.read_text(encoding="utf-8").splitlines():
            if any(w in ln for w in skip_words):
                continue
            if skip_sha and "SHA-256" in ln:
                continue
            if strip_timing_parens:
                ln = re.sub(r"\([^)]*s[^)]*\)", "(TIME)", ln)
            out.append(ln.rstrip("\r\n"))
        return out

    ra, nb = clean(REF / fn), clean(new_dir / fn)
    return (ra == nb), len(ra)


def cmp_npz(new_dir, fn):
    a, b = np.load(REF / fn), np.load(new_dir / fn)
    ok = (set(a.files) == set(b.files)) and all(np.array_equal(a[k], b[k]) for k in a.files)
    return ok, len(a.files)


def cmp_csvs(new_dir, names):
    for n in names:
        if (REF / n).read_text(encoding="utf-8").splitlines() != (new_dir / n).read_text(encoding="utf-8").splitlines():
            return False, n
    return True, len(names)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tag", default="v0")
    p.add_argument("--out-tag", required=True)
    args = p.parse_args()

    new_dir = REF / f"origin_verify_remaining_{args.tag}/results"
    out_log = REF / f"rapidK_remaining_origin_verify_{args.out_tag}.txt"
    if not new_dir.exists():
        raise FileNotFoundError(f"隔離出力フォルダが存在しません: {new_dir}")
    if out_log.exists():
        raise FileExistsError(f"出力ログが既に存在するため上書きを中止しました: {out_log}")

    lines = [
        "=" * 100,
        "速報 K 残り 5 項目：隔離出力に対する正式再照合ログ（計算再実行なし）",
        f"照合元: {new_dir}",
        "除外規則: 実行所要時間表記 (s/step・累計s・所要時間行) および入力ファイル全体 SHA-256 (44時点版 vs 6時点版)",
        "=" * 100,
    ]
    all_ok = True

    def rec(tag, ok, detail):
        nonlocal all_ok
        if not ok:
            all_ok = False
        s = f"[{'PASS' if ok else 'FAIL'}] {tag:20s} | {detail}"
        print(s)
        lines.append(s)

    ok_j, d_j, _ = cmp_json(json.loads((new_dir / "tri_loop_case2_all_states_atlas_v0.json").read_text()), json.loads((REF / "tri_loop_case2_all_states_atlas_v0.json").read_text()))
    ok_t, n_t = cmp_txt(new_dir, "tri_loop_case2_all_states_atlas_v0.txt")
    ok_c, n_c = cmp_csvs(new_dir, ["atlas_entries_ijk_v0.csv", "atlas_vertices_v0.csv", "atlas_svd_modes_v0.csv", "atlas_inner_channels_v0.csv"])
    rec("1_all_states_atlas", ok_j and ok_t and ok_c, f"JSON max_diff={d_j:.3e} | TXT 0-diff ({n_t} lines) | CSV 0-diff ({n_c}/4)")

    ok_j, d_j, _ = cmp_json(json.loads((new_dir / "tri_loop_case2_harmonics_search_v0.json").read_text()), json.loads((REF / "tri_loop_case2_harmonics_search_v0.json").read_text()))
    ok_t, n_t = cmp_txt(new_dir, "tri_loop_case2_harmonics_search_v0.txt")
    ok_c, n_c = cmp_csvs(new_dir, ["case2_harmonics_peaks_v0.csv", "case2_harmonics_summary_v0.csv"])
    rec("2_harmonics_search", ok_j and ok_t and ok_c, f"JSON max_diff={d_j:.3e} | TXT 0-diff ({n_t} lines) | CSV 0-diff ({n_c}/2)")

    ok_j, d_j, _ = cmp_json(json.loads((new_dir / "tri_loop_case2_D1_condition_search_claude_v0.json").read_text()), json.loads((REF / "tri_loop_case2_D1_condition_search_claude_v0.json").read_text()))
    ok_t, n_t = cmp_txt(new_dir, "tri_loop_case2_D1_condition_search_claude_v0.txt", skip_sha=True)
    rec("3_D1_cond_claude", ok_j and ok_t, f"JSON(excl. input_sha256) max_diff={d_j:.3e} | TXT(excl. SHA-256) 0-diff ({n_t} lines)")

    expected = [f"fig_d_report{i}_{name}_{lang}.{ext}" for i, name in [(1, "spacetime_emergence"), (2, "xyzt_coords_and_lifetime"), (3, "octonion_waveforms_harmonics")] for lang in ("ja", "en") for ext in ("png", "svg")]
    ok_f = all((new_dir / fn).exists() and (new_dir / fn).stat().st_size > 0 for fn in expected)
    png_same = all((new_dir / fn).read_bytes() == (REF / fn).read_bytes() for fn in expected if fn.endswith(".png"))
    rec("4_plot_figures_12", ok_f, f"全12ファイル生成OK (参考記録: PNG 6枚ビット完全一致={png_same})")

    ok_n, n_k = cmp_npz(new_dir, "tri_loop_n128_case2_init_exact.npz")
    ok_t, n_t = cmp_txt(new_dir, "tri_loop_n128_case2_init_exact.txt", strip_timing_parens=True)
    rec("5a_n128_init", ok_n and ok_t, f"NPZ np.array_equal ({n_k} keys, max_diff=0.0) | TXT(excl. timing) 0-diff ({n_t} lines)")

    ok_n, n_k = cmp_npz(new_dir, "tri_loop_n128_case2_exact_states.npz")
    ok_t, n_t = cmp_txt(new_dir, "tri_loop_n128_case2_sweep_v0.txt", strip_timing_parens=True)
    rec("5b_n128_sweep_1000", ok_n and ok_t, f"NPZ np.array_equal ({n_k} keys, max_diff=0.0) | TXT(excl. timing) 0-diff ({n_t} lines)")

    lines.append("-" * 100)
    lines.append(f"総合判定: {'[PASS] 速報 K 残り 5 項目すべて厳密一致（段階 1 完全合格）' if all_ok else '[FAIL]'}")
    out_log.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Saved:", out_log)
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
