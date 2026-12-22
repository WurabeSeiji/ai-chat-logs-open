#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""「三角形ごと」に正規化した走行（エンジン v0_7）の状態を、Unity の公開ビューアの新しいタブ用に書き出す。2026-12-23
書式と変換は export_states_for_unity_viewer_20261212.py の convert をそのまま使う（最大から 2,048 ビットまで、gzip）。
今のタブ（正規化なし）と同じボタンに、同じ初期値の走行だけを当てる。当てはまる走行が無いボタンはデータを作らず、画面で押せなくなる。
確認: 0 歩目のマスの集合・符号・大きさ（d の差 1e-3 ビット以内）が、同じボタンの正規化なしの表示データと同じこと。違えば止まる。
出力: Unity/Assets/StreamingAssets/tri_states/<今のフォルダ名>_tri/（Git には入れない）
"""
import gzip, importlib.util, json, pathlib, struct, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; B = HERE.parent.parent; REPO = B.parent.parent
sp = importlib.util.spec_from_file_location("ex", HERE / "export_states_for_unity_viewer_20261212.py"); ex = importlib.util.module_from_spec(sp); sp.loader.exec_module(ex)
RUNS = B / "unified_engine_v2" / "bigexp_v0_7_normalization_by_parameter" / "runs"; P, F = RUNS / "past_37_runs_triangle_20261222", RUNS / "five_ways_20261222" / "triangle"
DST = REPO / "Unity" / "Assets" / "StreamingAssets" / "tri_states"
CASES = {   # 今のタブのフォルダ名 -> 三角形ごとの走行
    "n8_noseed": P / "n8_40000__tau0_table__no_seed", "n8_seed1": P / "n8_same_form__n8_form_of_n64_eps_1over10000", "n8_seed2": P / "n8_same_form__n8_form_of_n512_eps_1over640000", "n8_noseed2": F / "sparse_n8__noseed",
    "n64_noseed": P / "n64_no_seed__n64_no_seed", "n64": P / "n64_one_seed__I1_prec512", "n64_seed2": P / "n64_same_form__n64_form_of_n512_eps_1over640000", "n64_noseed2": F / "sparse_n64__noseed"}


def work(a):
    p, q = a; N, tau, c, dm, tot = ex.convert(str(p), str(q), max_d=2048, gz=True)
    return dict(tau=tau, file=q.name, count=c, count_total=tot, dmax=dm, source_sha256=ex.sha256_file(p)), N


def cells(p):
    b = gzip.open(p, "rb").read(); N, tau, n = struct.unpack("<iii", b[4:16]); q = np.frombuffer(b, "<u2", 3 * n, 20).reshape(n, 3).astype(int); d = np.frombuffer(b, "<f4", n, 20 + 6 * n); s = np.frombuffer(b, "i1", n, 20 + 10 * n)
    o = np.lexsort(q.T); return N, tau, q[o], d[o], s[o]


def main():
    for name, r in CASES.items():
        m = json.loads((r / "run_meta.json").read_text(encoding="utf-8")); assert m["normalize"] == "triangle" and m["prec_bits_requested"] == 512, name
        ps = sorted((r / "states").glob("*.tri2")); d = DST / f"{name}_tri"; d.mkdir(parents=True, exist_ok=True)
        with ProcessPoolExecutor(6) as pool:
            res = list(pool.map(work, [(p, d / f"frame_{int(p.stem[-6:]):06d}.trz") for p in ps]))
        a, b = cells(DST / name / "frame_000000.trz"), cells(d / "frame_000000.trz")
        assert a[:2] == b[:2] and np.array_equal(a[2], b[2]) and np.array_equal(a[4], b[4]) and np.abs(a[3] - b[3]).max() < 1e-3, f"step 0 differs: {name}"
        fr = [x[0] for x in res]
        (d / "index.json").write_text(json.dumps(dict(N=res[0][1], name=f"{name}_tri", desc=f"same initial value as {name}, every triangle normalized (engine v0_7 --normalize triangle), 512 bit", source_states=(r / "states").relative_to(B).as_posix(), dmax=max(x["dmax"] for x in fr), frames=fr), indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"{name}_tri: {len(fr)} frames, tau {fr[0]['tau']}..{fr[-1]['tau']}, cells {fr[0]['count_total']} -> {fr[-1]['count_total']}, step 0 same as {name}, {sum(f.stat().st_size for f in d.glob('*')) // 1024} KB", flush=True)


if __name__ == "__main__":
    main()
