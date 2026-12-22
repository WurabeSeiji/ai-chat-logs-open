#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""「三角形ごと」に正規化した走行（エンジン v0_7）の状態を、Unity の公開ビューアの新しいタブ用に書き出す。2026-12-23
書式と変換は export_states_for_unity_viewer_20261212.py の convert をそのまま使う（最大から 2,048 ビットまで、gzip）。
今のタブ（正規化なし）と同じボタンに、同じ初期値の走行だけを当てる。当てはまる走行が無いボタンはデータを作らず、画面で押せなくなる。
確認: 0 歩目のマスの集合・符号・大きさ（d の差 1e-3 ビット以内）が、同じボタンの正規化なしの表示データと同じこと。違えば止まる。
種ありの 2×2×2（同じ日に追加。今のタブには無いボタン）: スカスカ N = 8・64 とギチギチ N = 8。1 つのマスの i・j・k 方向の隣の 3 マスを 17/16 倍して始めたもの。
  確認: 0 歩目が、種なしの同じ状態と、マスの集合と符号が同じで、指定の 3 マスだけ log2(17/16) ビット大きいこと。
  ギチギチは保存した歩が 4,181 と多いので、0〜20 の毎歩と、200 歩ごとの 2 歩（t, t+1）だけを書き出す。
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

SEEDED = {   # 新しいフォルダ名 -> (種ありの走行, 種なしの走行, 17/16 倍した 3 マス, 書き出す歩)
    "n8_seeded2_tri": (F / "sparse_n8__seed", F / "sparse_n8__noseed", {(7, 0, 6), (6, 1, 6), (6, 0, 7)}, lambda t: True),
    "n64_seeded2_tri": (F / "sparse_n64__seed", F / "sparse_n64__noseed", {(7, 0, 6), (6, 1, 6), (6, 0, 7)}, lambda t: True),
    "n8_packed_seeded2_tri": (F / "packed_n8__seed", F / "packed_n8__noseed", {(1, 0, 0), (0, 1, 0), (0, 0, 1)}, lambda t: t <= 20 or t % 200 in (0, 1))}


def work(a):
    p, q = a; N, tau, c, dm, tot = ex.convert(str(p), str(q), max_d=2048, gz=True)
    return dict(tau=tau, file=q.name, count=c, count_total=tot, dmax=dm, source_sha256=ex.sha256_file(p)), N


def cells(p):
    b = gzip.open(p, "rb").read(); N, tau, n = struct.unpack("<iii", b[4:16]); q = np.frombuffer(b, "<u2", 3 * n, 20).reshape(n, 3).astype(int); d = np.frombuffer(b, "<f4", n, 20 + 6 * n); s = np.frombuffer(b, "i1", n, 20 + 10 * n)
    o = np.lexsort(q.T); return N, tau, q[o], d[o], s[o]


def export(name, r, keep, desc):
    m = json.loads((r / "run_meta.json").read_text(encoding="utf-8")); assert m["normalize"] == "triangle" and m["prec_bits_requested"] == 512, name
    ps = [p for p in sorted((r / "states").glob("*.tri2")) if keep(int(p.stem[-6:]))]; d = DST / name; d.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(6) as pool:
        res = list(pool.map(work, [(p, d / f"frame_{int(p.stem[-6:]):06d}.trz") for p in ps]))
    fr = [x[0] for x in res]
    (d / "index.json").write_text(json.dumps(dict(N=res[0][1], name=name, desc=desc + ", every triangle normalized (engine v0_7 --normalize triangle), 512 bit", source_states=(r / "states").relative_to(B).as_posix(), dmax=max(x["dmax"] for x in fr), frames=fr), indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"{name}: {len(fr)} frames, tau {fr[0]['tau']}..{fr[-1]['tau']}, cells {fr[0]['count_total']} -> {fr[-1]['count_total']}, dmax at the end {fr[-1]['dmax']:.4f} bits, {sum(f.stat().st_size for f in d.glob('*')) // 1024} KB", flush=True); return d


def main():
    for name, r in CASES.items():
        d = export(f"{name}_tri", r, lambda t: True, f"same initial value as {name}")
        a, b = cells(DST / name / "frame_000000.trz"), cells(d / "frame_000000.trz")
        assert a[:2] == b[:2] and np.array_equal(a[2], b[2]) and np.array_equal(a[4], b[4]) and np.abs(a[3] - b[3]).max() < 1e-3, f"step 0 differs: {name}"
        print(f"  step 0 same as {name}")
    for name, (r, r0, three, keep) in SEEDED.items():
        d = export(name, r, keep, f"stable period-2 sign array of the 2x2x2 system, {r.name}, the three cells {sorted(three)} times 17/16"); q = DST / f".step0_{name}.trz"; work((r0 / "states" / "state_tau_000000.tri2", q)); a, b = cells(q), cells(d / "frame_000000.trz"); q.unlink()
        big = {tuple(map(int, c)) for c, x in zip(b[2], b[3]) if x < 1e-6}; rest = b[3][b[3] > 1e-6]
        assert a[:2] == b[:2] and np.array_equal(a[2], b[2]) and np.array_equal(a[4], b[4]) and a[3].max() < 1e-6 and big == three and np.abs(rest - np.log2(17 / 16)).max() < 1e-5, f"step 0 differs: {name}"
        print(f"  step 0: same cells and signs as {r0.name}, only {sorted(big)} are 17/16 times larger")


if __name__ == "__main__":
    main()
