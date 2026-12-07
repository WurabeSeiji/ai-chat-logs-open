#!/usr/bin/env python3
"""
Reproduction test (2026-12-07): does run_paper1_s3_localization_precision_20261207.py (rev 3)
reproduce exactly the results of the rev 2 run kept in runs/paper1_s3_precision_v1 ?

What this script does (no randomness, engine binary unmodified):
  1. Runs the rev 3 measurement script as it is (its own main()) for the selected series,
     with only the output directory redirected to runs/repro_test_paper1_rev3_vs_v1_20261207/.
     Initial states, engine arguments, precisions and steps are those of the measurement script.
  2. Compares every value of the rev 2 summary.json (v1) with the new summary_<series>.json:
     exact equality of every number / string / list element. Keys that exist only in the new
     output (fields added in rev 3) are listed separately and are not part of the comparison.
     The key "path" (absolute file path string) is excluded.
  3. Compares, byte for byte (sha256), every .tri2 state / init file and every trajectory.tsv that
     exists in both the v1 run directory and the new run directory.
  4. Writes comparison.json, report.txt, a copy of the programs used (and of the rev 2 originals
     with their diffs, if given by --baseline-dir), and a Markdown result note generated only from
     the comparison data.

Usage:
  /usr/bin/python3 test_repro_paper1_rev3_vs_v1_20261207.py --series 1A 1C 1D [--baseline-dir DIR]
  /usr/bin/python3 test_repro_paper1_rev3_vs_v1_20261207.py --compare-only   (re-run steps 2-4 on existing outputs)
"""

from __future__ import annotations
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

V1_DIR = os.path.join(SCRIPT_DIR, "runs", "paper1_s3_precision_v1")
TEST_DIR = os.path.join(SCRIPT_DIR, "runs", "repro_test_paper1_rev3_vs_v1_20261207")
NOTE_MD = os.path.normpath(os.path.join(
    SCRIPT_DIR, "..", "..", "実験結果_第1論文測定スクリプトrev3の再現テスト_rev2出力との一致確認_20261207.md"))
RUN_SCRIPT = "run_paper1_s3_localization_precision_20261207.py"
PLOT_SCRIPT = "plot_paper1_figures_20261207.py"
SERIES_DIRS = {
    "1A": "series_1A_hurwitz",
    "1B": "series_1B_strong_coupling",
    "1C": "series_1C_asym_matrix",
    "1D": "series_1D_3axis",
}
EXCLUDED_KEYS = {"path"}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compare_values(old, new, where: str, stats: dict) -> None:
    """Exact comparison of the rev 2 value `old` against the rev 3 value `new`."""
    if isinstance(old, dict):
        if not isinstance(new, dict):
            stats["mismatches"].append({"where": where, "old": "dict", "new": type(new).__name__})
            return
        for k in old:
            if k in EXCLUDED_KEYS:
                stats["excluded"] += 1
                continue
            if k not in new:
                stats["missing_in_new"].append(f"{where}/{k}")
                continue
            compare_values(old[k], new[k], f"{where}/{k}", stats)
        for k in new:
            if k not in old:
                stats["only_in_new"].append(f"{where}/{k}")
    elif isinstance(old, list):
        if not isinstance(new, list) or len(old) != len(new):
            stats["mismatches"].append({"where": where, "old": f"list[{len(old)}]",
                                        "new": f"list[{len(new)}]" if isinstance(new, list) else type(new).__name__})
            return
        for idx, (a, b) in enumerate(zip(old, new)):
            compare_values(a, b, f"{where}[{idx}]", stats)
    else:
        stats["leaves"] += 1
        same = (old == new) and (type(old) is type(new) or (isinstance(old, (int, float)) and isinstance(new, (int, float))))
        if not same:
            stats["mismatches"].append({"where": where, "old": repr(old), "new": repr(new)})


def compare_files(series: str) -> dict:
    sub = SERIES_DIRS[series]
    old_root = os.path.join(V1_DIR, sub)
    new_root = os.path.join(TEST_DIR, sub)
    res = {"compared": 0, "identical": 0, "different": [], "missing_in_new": [], "by_kind": {}}
    for dirpath, _, files in os.walk(old_root):
        for fn in sorted(files):
            if not (fn.endswith(".tri2") or fn == "trajectory.tsv"):
                continue
            rel = os.path.relpath(os.path.join(dirpath, fn), old_root)
            new_p = os.path.join(new_root, rel)
            kind = "trajectory.tsv" if fn == "trajectory.tsv" else ("init .tri2" if fn.startswith("init_") else "state .tri2")
            if not os.path.exists(new_p):
                res["missing_in_new"].append(rel)
                continue
            res["compared"] += 1
            kd = res["by_kind"].setdefault(kind, {"compared": 0, "identical": 0})
            kd["compared"] += 1
            if sha256_file(os.path.join(dirpath, fn)) == sha256_file(new_p):
                res["identical"] += 1
                kd["identical"] += 1
            else:
                res["different"].append(rel)
    return res


def run_series(series_list: list[str]) -> dict:
    import run_paper1_s3_localization_precision_20261207 as R
    R.OUT_BASE = TEST_DIR  # only the output directory is redirected; everything else is the script as it is
    timings = {}
    for s in series_list:
        t0 = time.time()
        sys.argv = [RUN_SCRIPT, "--series", s]
        R.main()
        timings[s] = round(time.time() - t0, 2)
    return timings


def save_program_snapshot(baseline_dir: str | None) -> dict:
    snap = os.path.join(TEST_DIR, "programs_snapshot")
    os.makedirs(snap, exist_ok=True)
    info = {}
    for fn in (RUN_SCRIPT, PLOT_SCRIPT, os.path.basename(__file__)):
        src = os.path.join(SCRIPT_DIR, fn)
        shutil.copy2(src, os.path.join(snap, fn))
        info[fn] = sha256_file(src)
    if baseline_dir and os.path.isdir(baseline_dir):
        bdir = os.path.join(snap, "rev2_original")
        os.makedirs(bdir, exist_ok=True)
        for fn in (RUN_SCRIPT, PLOT_SCRIPT):
            src = os.path.join(baseline_dir, fn)
            if os.path.exists(src):
                shutil.copy2(src, os.path.join(bdir, fn))
                info[f"rev2_original/{fn}"] = sha256_file(src)
                d = subprocess.run(["diff", "-u", os.path.join(bdir, fn), os.path.join(snap, fn)],
                                   capture_output=True, text=True).stdout
                with open(os.path.join(snap, fn.replace(".py", "_rev2_to_rev3.diff")), "w", encoding="utf-8") as f:
                    f.write(d)
    return info


def write_note(result: dict) -> None:
    L = []
    L.append("# 実験結果：第 1 論文測定スクリプト rev 3 の再現テスト（rev 2 出力との一致確認）")
    L.append("")
    L.append(f"- 作成日：2026-12-07（本ファイルは `{os.path.basename(__file__)}` が比較結果から自動生成した。数値の手入力はない）")
    L.append("- 目的：中心位相の読出しを追加した測定スクリプト rev 3 が、Antigravity による rev 2 の走行結果（`runs/paper1_s3_precision_v1/`）を厳密に再現するかを確かめる。")
    L.append("- 条件：背景・初期値・振幅・精度（256/512 ビット）・歩数・エンジンは rev 2 と同じ。テストでは出力先だけを `runs/repro_test_paper1_rev3_vs_v1_20261207/` に向けた。")
    L.append(f"- 走らせた系列：{', '.join(result['series'])}（rev 2 の全 4 系列 1A・1B・1C・1D のうち）")
    L.append(f"- 実行環境：{result['env']['platform']}、Python {result['env']['python']}")
    L.append(f"- エンジン `tri_bigexp_mp_engine` の sha256：`{result['env']['engine_sha256']}`")
    L.append(f"- 背景の元ファイル `state_tau_000400.tri2` の sha256：`{result['env']['h_src_sha256']}`")
    L.append("")
    L.append("## 1. 判定")
    L.append("")
    L.append("| 系列 | summary の値（比較した数 / 不一致） | ファイル（比較した数 / 不一致） | rev 2 にあって rev 3 に無い項目 | 所要時間（秒） | 判定 |")
    L.append("| --- | ---: | ---: | ---: | ---: | --- |")
    for s in result["series"]:
        r = result["per_series"][s]
        ok = (not r["summary"]["mismatches"] and not r["summary"]["missing_in_new"]
              and not r["files"]["different"] and not r["files"]["missing_in_new"])
        L.append("| %s | %d / %d | %d / %d | %d | %s | %s |" % (
            s, r["summary"]["leaves"], len(r["summary"]["mismatches"]),
            r["files"]["compared"], len(r["files"]["different"]),
            len(r["summary"]["missing_in_new"]) + len(r["files"]["missing_in_new"]),
            result["timings"].get(s, "—"), "完全一致" if ok else "**不一致あり**"))
    L.append("")
    L.append("- 「summary の値」は、rev 2 の `summary.json` に入っている数値・文字列を 1 個ずつ、rev 3 の `summary_<系列>.json` の同じ場所の値と厳密な等号で比べた数である（ファイルパスの文字列 `path` は除く）。")
    L.append("- 「ファイル」は、両方の出力フォルダにある初期値ファイル（`init_*.tri2`）、状態ファイル（`state_tau_*.tri2`）、`trajectory.tsv` を sha256 で比べた数である。")
    L.append("")
    L.append("## 2. ファイル比較の内訳")
    L.append("")
    L.append("| 系列 | 種類 | 比較した数 | 一致した数 |")
    L.append("| --- | --- | ---: | ---: |")
    for s in result["series"]:
        for kind, kd in sorted(result["per_series"][s]["files"]["by_kind"].items()):
            L.append(f"| {s} | {kind} | {kd['compared']} | {kd['identical']} |")
    L.append("")
    L.append("## 3. 不一致・欠落の一覧")
    L.append("")
    any_bad = False
    for s in result["series"]:
        r = result["per_series"][s]
        for m in r["summary"]["mismatches"][:50]:
            any_bad = True
            L.append(f"- {s} summary 不一致：`{m['where']}` rev 2 = `{m['old']}`、rev 3 = `{m['new']}`")
        if len(r["summary"]["mismatches"]) > 50:
            L.append(f"- {s} summary 不一致：ほか {len(r['summary']['mismatches']) - 50} 件（全件は `comparison.json`）")
        for w in r["summary"]["missing_in_new"]:
            any_bad = True
            L.append(f"- {s} summary：rev 3 に無い項目 `{w}`")
        for w in r["files"]["different"]:
            any_bad = True
            L.append(f"- {s} ファイル不一致：`{w}`")
        for w in r["files"]["missing_in_new"]:
            any_bad = True
            L.append(f"- {s} ファイル：rev 3 側に無い `{w}`")
    if not any_bad:
        L.append("- なし。")
    L.append("")
    L.append("## 4. rev 3 で増えた出力項目（比較の対象外）")
    L.append("")
    for s in result["series"]:
        names = sorted(set(w.split("/")[-1] for w in result["per_series"][s]["summary"]["only_in_new"]))
        L.append(f"- {s}：{('`' + '`、`'.join(names) + '`') if names else 'なし'}（{len(result['per_series'][s]['summary']['only_in_new'])} か所）")
    L.append("")
    L.append("## 5. 保存したもの（すべて `unified_engine_v2/bigexp_v0_1/` 配下）")
    L.append("")
    L.append(f"- テストのプログラム：`{os.path.basename(__file__)}`")
    L.append("- テストの出力：`runs/repro_test_paper1_rev3_vs_v1_20261207/`（各系列の初期値・状態・`trajectory.tsv`・`summary_<系列>.json`・`report_<系列>.txt`、比較結果 `comparison.json`、`report.txt`）")
    L.append("- 使ったプログラムの写しと sha256：同フォルダの `programs_snapshot/`")
    for fn, h in sorted(result["programs_sha256"].items()):
        L.append(f"  - `{fn}`：`{h}`")
    L.append("- 比較の相手：`runs/paper1_s3_precision_v1/`（rev 2 の出力、変更なし）")
    L.append("")
    L.append("## 6. 再現手順")
    L.append("")
    L.append("```bash")
    L.append("cd 次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1")
    L.append(f"/usr/bin/python3 {os.path.basename(__file__)} --series {' '.join(result['series'])}")
    L.append("```")
    L.append("")
    L.append("比較だけをやり直す場合は `--compare-only` を付ける。")
    L.append("")
    with open(NOTE_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--series", nargs="+", default=["1A", "1C", "1D"], choices=["1A", "1B", "1C", "1D"])
    ap.add_argument("--compare-only", action="store_true")
    ap.add_argument("--baseline-dir", default=None, help="directory holding the rev 2 original scripts (optional)")
    args = ap.parse_args()
    series_list = list(args.series)
    os.makedirs(TEST_DIR, exist_ok=True)

    result_path = os.path.join(TEST_DIR, "comparison.json")
    timings = {}
    if args.compare_only and os.path.exists(result_path):
        with open(result_path, "r", encoding="utf-8") as f:
            prev = json.load(f)
        timings = prev.get("timings", {})
        series_list = prev.get("series", series_list)
    else:
        timings = run_series(series_list)

    with open(os.path.join(V1_DIR, "summary.json"), "r", encoding="utf-8") as f:
        old_all = json.load(f)

    import run_paper1_s3_localization_precision_20261207 as R
    result = {
        "series": series_list,
        "timings": timings,
        "env": {
            "platform": platform.platform(),
            "python": platform.python_version(),
            "engine_sha256": sha256_file(R.ENGINE),
            "h_src_sha256": sha256_file(R.H_SRC),
        },
        "per_series": {},
    }
    for s in series_list:
        with open(os.path.join(TEST_DIR, f"summary_{s}.json"), "r", encoding="utf-8") as f:
            new_s = json.load(f)
        stats = {"leaves": 0, "excluded": 0, "mismatches": [], "missing_in_new": [], "only_in_new": []}
        compare_values(old_all[f"series_{s}"], new_s[f"series_{s}"], f"series_{s}", stats)
        result["per_series"][s] = {"summary": stats, "files": compare_files(s)}

    result["programs_sha256"] = save_program_snapshot(args.baseline_dir)
    with open(result_path, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, ensure_ascii=False)

    lines = []
    for s in series_list:
        r = result["per_series"][s]
        lines.append("%s | summary leaves=%d mismatches=%d missing_in_new=%d only_in_new=%d | files compared=%d identical=%d different=%d missing_in_new=%d | %ss" % (
            s, r["summary"]["leaves"], len(r["summary"]["mismatches"]), len(r["summary"]["missing_in_new"]),
            len(r["summary"]["only_in_new"]), r["files"]["compared"], r["files"]["identical"],
            len(r["files"]["different"]), len(r["files"]["missing_in_new"]), timings.get(s, "-")))
    with open(os.path.join(TEST_DIR, "report.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)
    write_note(result)
    print(f"Saved -> {result_path}\nSaved -> {NOTE_MD}", flush=True)


if __name__ == "__main__":
    main()
