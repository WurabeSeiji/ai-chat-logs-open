#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""疎表現エンジン v0_2（tri_bigexp_sparse_engine）が、元のエンジン v0_1（tri_bigexp_mp_engine）と
バイト単位で同じ結果を出すかを、N = 64 で確かめる（2026-12-08）。

元のフォルダ bigexp_v0_1 のプログラムとデータには書き込まない。元のスクリプトは読み込むだけで、
エンジンの場所と出力先だけを差し替えて呼ぶ（バイトコードも書かない）。開始時と終了時に bigexp_v0_1 の
全ファイルの sha256 を取り、変わっていないことも確かめる。

段階（--stage で選ぶ。既定は all）:
  0  元フォルダの全ファイルの sha256 を記録する（開始時）
  1  背景の生成：run_and_analyze_n64_control.py（I0/I1 × 256/512 ビット、500 歩）を新エンジンで走らせ、
     元の runs/n64_control_bigexp_500 と照合する
  2  論文 1 の全系列：run_paper1_s3_localization_precision_20261207.py（1A・1B・1C・1D）を新エンジンで
     走らせ、元の runs/paper1_s3_precision_v2 と照合する。背景 H は段階 1 で新エンジンが作ったものを使う
  3  スレッド数を変えても同じか：基準条件 (0.16, 0.08, 90°) を 512 ビットで 100 歩、スレッド数 1・2・4・8・10
  4  論文 1 で使っていない経路（kappa < 1、sign-align、antisym、複素数の種）を、新旧 2 つのエンジンで
     同じ引数で走らせて照合する（O8・H4xO8・O8xO8）
  5  元フォルダの全ファイルの sha256 を取り直し、段階 0 と同じことを確かめる（終了時）
  6  参考：段階 3 と同じ引数を元のエンジンでも走らせ、時間とメモリの最大を新旧で比べる（--stage 6 で指定）

出力：runs/equivalence_n64_20261208/（各段階の走行結果と、照合結果 equivalence_report.json）
"""
import argparse
import hashlib
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True  # 元フォルダに __pycache__ を作らない

HERE = pathlib.Path(__file__).resolve().parent
OLD_DIR = HERE.parent / "bigexp_v0_1"
NEW_ENGINE = HERE / "tri_bigexp_sparse_engine"
OLD_ENGINE = OLD_DIR / "tri_bigexp_mp_engine"
OUT = HERE / "runs" / "equivalence_n64_20261208"
REPORT = OUT / "equivalence_report.json"

# 照合しないファイル（時間・エンジン名を含むもの、新エンジンだけが書くもの、作図・読出しの出力）
SKIP_NAMES = {"run_meta.json", "step_times.tsv", "console_all_20261207.log", "report.txt", "run_log.txt",
              "summary.json", "analysis_report.json", ".DS_Store"}
TIME_KEYS = {"generated_utc", "elapsed_sec", "elapsed", "wall_sec", "timings"}


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_report() -> dict:
    if REPORT.exists():
        return json.loads(REPORT.read_text(encoding="utf-8"))
    return {}


def save_report(rep: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(rep, indent=1, ensure_ascii=False), encoding="utf-8")


def tree_hashes(root: pathlib.Path) -> dict:
    res = {}
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.name != ".DS_Store" and "__pycache__" not in p.parts:
            res[str(p.relative_to(root))] = sha256(p)
    return res


def compare_trees(old_root: pathlib.Path, new_root: pathlib.Path, skip_dirs=()) -> dict:
    """old_root にある照合対象のファイルを new_root の同じ場所と比べる。"""
    same, diff, missing = [], [], []
    for p in sorted(old_root.rglob("*")):
        if not p.is_file() or p.name in SKIP_NAMES:
            continue
        rel = p.relative_to(old_root)
        if any(part in skip_dirs for part in rel.parts):
            continue
        q = new_root / rel
        if not q.exists():
            missing.append(str(rel))
        elif sha256(p) == sha256(q):
            same.append(str(rel))
        else:
            diff.append(str(rel))
    only_new = []
    for q in sorted(new_root.rglob("*")):
        if q.is_file() and q.name not in SKIP_NAMES and not (old_root / q.relative_to(new_root)).exists():
            only_new.append(str(q.relative_to(new_root)))
    kinds = {}
    for rel in same:
        k = pathlib.Path(rel).suffix or pathlib.Path(rel).name
        kinds[k] = kinds.get(k, 0) + 1
    return {"identical": len(same), "identical_by_kind": kinds, "different": diff,
            "missing_in_new": missing, "only_in_new": only_new}


def json_diff(a, b, where="", out=None):
    """数値は == で比べる（丸めの許容なし）。時間のキーだけ除く。"""
    if out is None:
        out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in TIME_KEYS:
                continue
            if k not in a or k not in b:
                out.append(f"{where}/{k}: missing on one side")
            else:
                json_diff(a[k], b[k], f"{where}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{where}: length {len(a)} vs {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                json_diff(x, y, f"{where}[{i}]", out)
    elif isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        pass
    elif a != b:
        if isinstance(a, str) and isinstance(b, str) and ("/" in a or "/" in b):
            return out  # パスの文字列（元と新で場所が違う）
        out.append(f"{where}: {a!r} vs {b!r}")
    return out


def import_old(module_name: str):
    sys.path.insert(0, str(OLD_DIR))
    sys.path.insert(0, str(OLD_DIR.parents[2] / "三次元正方配列の積と自己無撞着_20261127"))
    return __import__(module_name)


# ----------------------------------------------------------------------------- stages
def stage0(rep):
    t = time.time()
    h = tree_hashes(OLD_DIR)
    (OUT / "old_tree_sha256_before.json").write_text(json.dumps(h, indent=0, ensure_ascii=False), encoding="utf-8")
    rep["stage0"] = {"files": len(h), "sec": round(time.time() - t, 1)}
    print(f"[0] bigexp_v0_1: {len(h)} files hashed", flush=True)


def stage1(rep):
    C = import_old("run_and_analyze_n64_control")
    out_base = OUT / "stage1_n64_control_bigexp_500"
    if out_base.exists():
        shutil.rmtree(out_base)
    C.ENGINE = str(NEW_ENGINE)
    C.OUT_BASE = str(out_base)
    t = time.time()
    C.main()
    sec = time.time() - t
    cmp = compare_trees(OLD_DIR / "runs" / "n64_control_bigexp_500", out_base)
    j_old = json.loads((OLD_DIR / "runs" / "n64_control_bigexp_500" / "analysis_report.json").read_text(encoding="utf-8"))
    j_new = json.loads((out_base / "analysis_report.json").read_text(encoding="utf-8"))
    cmp["analysis_report_json_differences"] = json_diff(j_old, j_new)
    cmp["sec"] = round(sec, 1)
    rep["stage1"] = cmp
    print(f"[1] background: identical {cmp['identical']}, different {len(cmp['different'])}, "
          f"missing {len(cmp['missing_in_new'])}, json diffs {len(cmp['analysis_report_json_differences'])}", flush=True)


def stage2(rep):
    S = import_old("run_and_analyze_n64_stage2_3_probes")
    R = import_old("run_paper1_s3_localization_precision_20261207")
    out_base = OUT / "stage2_paper1_s3_precision_v2"
    if out_base.exists():
        shutil.rmtree(out_base)
    new_h = OUT / "stage1_n64_control_bigexp_500" / "I1_prec512" / "states" / "state_tau_000400.tri2"
    assert new_h.exists(), "段階 1 を先に走らせる"
    assert sha256(new_h) == sha256(pathlib.Path(S.H_SRC)), "新エンジンの背景 H が元と一致しない"
    for mod in (S, R):
        mod.ENGINE = str(NEW_ENGINE)
        mod.H_SRC = str(new_h)
    R.OUT_BASE = str(out_base)
    # エンジンを呼んだ引数をすべて記録する（段階 3 で基準条件の引数をそのまま使う）
    calls = []
    orig_run_engine = R.run_engine

    def logged_run_engine(args):
        calls.append(list(args))
        return orig_run_engine(args)

    R.run_engine = logged_run_engine
    argv = sys.argv
    sys.argv = ["run_paper1_s3_localization_precision_20261207.py", "--series", "all"]
    t = time.time()
    try:
        R.main()
    finally:
        sys.argv = argv
        R.run_engine = orig_run_engine
        (OUT / "stage2_engine_calls.json").write_text(json.dumps(calls, indent=0, ensure_ascii=False), encoding="utf-8")
    sec = time.time() - t
    old_base = OLD_DIR / "runs" / "paper1_s3_precision_v2"
    cmp = compare_trees(old_base, out_base, skip_dirs=("figures",))
    j_old = json.loads((old_base / "summary.json").read_text(encoding="utf-8"))
    j_new = json.loads((out_base / "summary.json").read_text(encoding="utf-8"))
    cmp["summary_json_differences"] = json_diff(j_old, j_new)
    cmp["sec"] = round(sec, 1)
    rep["stage2"] = cmp
    print(f"[2] paper 1: identical {cmp['identical']}, different {len(cmp['different'])}, "
          f"missing {len(cmp['missing_in_new'])}, summary diffs {len(cmp['summary_json_differences'])}", flush=True)


def run(engine, args, out_dir):
    if out_dir.exists():
        shutil.rmtree(out_dir)
    p = subprocess.run([str(engine)] + args + ["--out-dir", str(out_dir)], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"{engine.name} failed: {p.stderr}")
    return p.stdout.strip()


def stage3(rep):
    """段階 2 で記録した 1C 基準条件の 512 ビット走行の引数を使い、歩数と保存歩とスレッド数だけ変える。"""
    calls = json.loads((OUT / "stage2_engine_calls.json").read_text(encoding="utf-8"))
    # 400 歩・毎歩保存の 512 ビット走行（4,000 歩の長期走行は除く）
    base = [c for c in calls if any(x.endswith("init_amp_base_2to1_p90.tri2") for x in c) and "512" in c
            and "--save-every" in c]
    assert len(base) == 1, f"基準条件の 512 ビット走行が 1 本に定まらない: {len(base)}"
    args = list(base[0])
    out_i = args.index("--out-dir"); del args[out_i:out_i + 2]
    for flag in ("--threads", "--save-every", "--steps"):
        k = args.index(flag); del args[k:k + 2]
    res = {"base_args_without_steps_threads_out": args, "threads": {}}
    base_dir = OUT / "stage3_threads"
    for T in (1, 2, 4, 8, 10):
        od = base_dir / f"threads_{T:02d}"
        t = time.time()
        run(NEW_ENGINE, args + ["--steps", "100", "--threads", str(T), "--save-steps", "0,10,40,100"], od)
        meta = json.loads((od / "run_meta.json").read_text(encoding="utf-8"))
        res["threads"][T] = {"sec": round(time.time() - t, 2), "peak_rss_bytes": meta.get("peak_rss_bytes"),
                             "trajectory_sha256": sha256(od / "trajectory.tsv"),
                             "states_sha256": {f.name: sha256(f) for f in sorted((od / "states").glob("*.tri2"))}}
    ref = res["threads"][1]
    res["all_threads_identical"] = all(v["trajectory_sha256"] == ref["trajectory_sha256"] and
                                       v["states_sha256"] == ref["states_sha256"] for v in res["threads"].values())
    # 元の 512 ビット走行（400 歩、毎歩保存のうち 0・10・40・100 歩が残っている）とも照合する
    old_states = OLD_DIR / "runs" / "paper1_s3_precision_v2" / "series_1C_asym_matrix" / "amp_base_2to1_p90_1step_p512" / "states"
    res["vs_old_states"] = {f.name: (sha256(f) == ref["states_sha256"].get(f.name))
                            for f in sorted(old_states.glob("*.tri2")) if f.name in ref["states_sha256"]}
    old_traj = (old_states.parent / "trajectory.tsv").read_text(encoding="utf-8").split("\n")[:102]
    new_traj = (base_dir / "threads_01" / "trajectory.tsv").read_text(encoding="utf-8").split("\n")[:102]
    res["vs_old_trajectory_first_100_steps_identical"] = old_traj == new_traj
    rep["stage3"] = res
    print(f"[3] threads 1..10 identical: {res['all_threads_identical']}, vs old states: {res['vs_old_states']}, "
          f"vs old trajectory: {res['vs_old_trajectory_first_100_steps_identical']}", flush=True)


def stage4(rep):
    cases = [
        ("O8_kappa_half", ["--init", "O8", "--kappa", "1/2", "--prec", "256", "--steps", "60", "--save-every", "10"]),
        ("O8_kappa_0.3_signalign", ["--init", "O8", "--seed", "0,1,2,1/1000", "--kappa", "3/10", "--sign-align",
                                    "--prec", "256", "--steps", "60", "--save-every", "10"]),
        ("O8_antisym_kappa_3_4", ["--init", "O8", "--seed", "1,2,3,1/100", "--kappa", "3/4", "--antisym",
                                  "--prec", "256", "--steps", "40", "--save-every", "10"]),
        ("O8_antisym_kappa1", ["--init", "O8", "--antisym", "--prec", "512", "--steps", "40", "--save-every", "10"]),
        ("H4xO8_seed_imag", ["--init", "H4xO8", "--seed-imag", "0,1,0,1/1000", "--seed", "2,3,1,-1/500",
                             "--prec", "256", "--steps", "80", "--save-every", "20"]),
        ("O8xO8_complex_flag", ["--init", "O8xO8", "--complex", "--seed", "0,1,0,1/10000",
                                "--prec", "256", "--steps", "60", "--save-every", "20"]),
        ("O8xO8_seed_cancel", ["--init", "O8xO8", "--seed", "0,0,0,-1", "--seed", "0,1,0,1/10000",
                               "--prec", "256", "--steps", "60", "--save-every", "20"]),
    ]
    res = {}
    for name, args in cases:
        d_old = OUT / "stage4_modes" / name / "old"
        d_new = OUT / "stage4_modes" / name / "new"
        run(OLD_ENGINE, args + ["--threads", "4"], d_old)
        run(NEW_ENGINE, args + ["--threads", "4"], d_new)
        cmp = compare_trees(d_old, d_new)
        res[name] = {"args": args, "identical": cmp["identical"], "different": cmp["different"],
                     "missing_in_new": cmp["missing_in_new"]}
        print(f"[4] {name}: identical {cmp['identical']}, different {cmp['different']}, "
              f"missing {cmp['missing_in_new']}", flush=True)
    rep["stage4"] = res


def stage5(rep):
    before = json.loads((OUT / "old_tree_sha256_before.json").read_text(encoding="utf-8"))
    after = tree_hashes(OLD_DIR)
    changed = sorted(k for k in before if k in after and before[k] != after[k])
    removed = sorted(k for k in before if k not in after)
    added = sorted(k for k in after if k not in before)
    rep["stage5"] = {"files_before": len(before), "files_after": len(after),
                     "changed": changed, "removed": removed, "added": added}
    print(f"[5] bigexp_v0_1 unchanged: {not (changed or removed or added)} "
          f"(changed {len(changed)}, removed {len(removed)}, added {len(added)})", flush=True)


def stage6(rep):
    """参考：段階 3 と同じ引数（10 スレッド、100 歩）を元のエンジンでも走らせ、時間とメモリの最大を比べる。
    メモリは /usr/bin/time -l の maximum resident set size（macOS、バイト）。"""
    args = rep["stage3"]["base_args_without_steps_threads_out"] + ["--steps", "100", "--threads", "10",
                                                                   "--save-steps", "0,10,40,100"]
    res = {}
    for name, eng in (("old_v0_1", OLD_ENGINE), ("new_v0_2", NEW_ENGINE)):
        od = OUT / "stage6_old_vs_new_cost" / name
        if od.exists():
            shutil.rmtree(od)
        t = time.time()
        p = subprocess.run(["/usr/bin/time", "-l", str(eng)] + args + ["--out-dir", str(od)],
                           capture_output=True, text=True)
        sec = time.time() - t
        rss = None
        for line in p.stderr.splitlines():
            if "maximum resident set size" in line:
                rss = int(line.split()[0])
        res[name] = {"sec": round(sec, 2), "max_rss_bytes": rss, "trajectory_sha256": sha256(od / "trajectory.tsv")}
    res["trajectory_identical"] = res["old_v0_1"]["trajectory_sha256"] == res["new_v0_2"]["trajectory_sha256"]
    rep["stage6"] = res
    print(f"[6] old {res['old_v0_1']['sec']} s / {res['old_v0_1']['max_rss_bytes']} B, "
          f"new {res['new_v0_2']['sec']} s / {res['new_v0_2']['max_rss_bytes']} B, identical {res['trajectory_identical']}",
          flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", help="all or a comma list of 0..5")
    a = ap.parse_args()
    stages = [0, 1, 2, 3, 4, 5] if a.stage == "all" else [int(x) for x in a.stage.split(",")]
    OUT.mkdir(parents=True, exist_ok=True)
    rep = load_report()
    rep.setdefault("env", {})
    rep["env"].update({
        "new_engine_sha256": sha256(NEW_ENGINE), "new_source_sha256": sha256(HERE / "tri_bigexp_sparse_engine.cpp"),
        "old_engine_sha256": sha256(OLD_ENGINE), "old_source_sha256": sha256(OLD_DIR / "tri_bigexp_mp_engine.cpp"),
        "compiler": subprocess.run(["clang++", "--version"], capture_output=True, text=True).stdout.split("\n")[0],
        "machine": subprocess.run(["uname", "-a"], capture_output=True, text=True).stdout.strip(),
    })
    for s in stages:
        globals()[f"stage{s}"](rep)
        save_report(rep)
    print(f"report -> {REPORT}")


if __name__ == "__main__":
    main()
