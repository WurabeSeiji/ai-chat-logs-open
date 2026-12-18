#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 64×64×64 で、マス (0,0,0) だけ (1+ε) 倍にした走行の、基準の走行からの変位。走行と並べて 1 歩ずつ読む。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_all_32768_positions_of_the_64x64x64_filled_with_the_stable_2x2x2_array_reference_and_cell_000_times_1_plus_eps_to_100_steps_20261218.py
  （基準と、ε = 1/16、1/1024、1/640000。τ = 0〜100 の全ての歩を保存、512 ビット）
計算は N = 8 の読出しと同じ関数をそのまま使う（変えたのは N と走行の場所だけ。木原さんの指示：走行系を変えない）:
  readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py
  の load（物差しのマス (7,7,7) との比を読む）、cls（各添字を s：値 0、p：値 1、o：それ以外 に分けた 27 類）。
  変位 u_c(τ) = [x_c / x_r]（変更した走行） ÷ [x_c / x_r]（基準の走行） − 1。割り算はこの読出しの中だけ。
  ビューア用のコマも同じ形式（d = −log2|u|、sign = u の符号、u = 0 と d > 2048 のマスは書かない、gzip）。
N = 8 の読出しとの違い（計算ではなく出力の違い）:
  - 全マスの u の表（N = 8 では τ = 0〜12 を tsv に書いた）は書かない（1 歩 26 万行になるため）。マスごとの値はコマにある。
  - 走行が進むのを待ちながら 1 歩ずつ読み、類ごとの行を tsv に追記し、要約を 1 行ずつ progress の txt に追記する。
    ある歩を読むのは、その次の歩の状態ファイルができた後か、走行が終わった後（書きかけのファイルを読まないため）。
出力:
  results/<このファイル名>.tsv            : 走行 × 歩 × 類ごとの、マスの数、u の最大・最小、|u| の最大、u の種類の数（40 桁）
  results/<このファイル名>_progress.txt   : 歩ごとの要約
  results/<このファイル名>_frames/<走行>/ : ビューア用のコマと index.json（走行ごとに、最後の歩を読んだ後に書く）
使い方: python3 このファイル [走行名のカンマ区切り。既定は 3 本を順に]
"""
import collections
import gzip
import importlib.util
import json
import pathlib
import struct
import sys
import time
from array import array

import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "readout_n8",
    HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(Q)          # load、cls、sha256、RULER、MAX_D

RUNS = (HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
        / "n64_all_32768_positions_filled_reference_and_cell_000_times_1_plus_eps_to_100_steps_20261218")
NAMES = ["cell_000_times_1_plus_1over16", "cell_000_times_1_plus_1over1024", "cell_000_times_1_plus_1over640000"]
OUT = HERE / "results" / pathlib.Path(__file__).stem
STEPS = 100
HEAD = "run\ttau\tclass\tcells\tu_max\tu_min\tabs_u_max\tdistinct_u_40_digits\n"


def state(run, tau):
    return RUNS / run / "states" / f"state_tau_{tau:06d}.tri2"


def ready(run, tau):
    if not state(run, tau).exists():
        return False
    return state(run, tau + 1).exists() or (RUNS / run / "E_final.txt").exists()


def note(line):
    with open(str(OUT) + "_progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")
    print(line, flush=True)


def main():
    names = sys.argv[1].split(",") if len(sys.argv) > 1 else NAMES
    OUT.parent.mkdir(exist_ok=True)
    tsv = pathlib.Path(str(OUT) + ".tsv")
    done = set()
    if tsv.exists():
        for ln in tsv.read_text(encoding="utf-8").splitlines()[1:]:
            a = ln.split("\t")
            done.add((a[0], int(a[1])))
    else:
        tsv.write_text(HEAD, encoding="utf-8")
    for name in names:
        fdir = pathlib.Path(str(OUT) + "_frames") / name
        fdir.mkdir(parents=True, exist_ok=True)
        for tau in range(STEPS + 1):
            if (name, tau) in done:
                continue
            while not (ready("reference", tau) and ready(name, tau)):
                time.sleep(20)
            t0 = time.time()
            ref, _, _ = Q.load(state("reference", tau))
            ch, _, _ = Q.load(state(name, tau))
            assert set(ref) == set(ch) and len(ref) == 262144
            u = {idx: ch[idx] / ref[idx] - 1 for idx in ref}
            del ref, ch
            by = collections.defaultdict(list)
            for idx, v in u.items():
                by[Q.cls(idx)].append(v)
            with open(tsv, "a", encoding="utf-8") as f:
                for c in sorted(by):
                    v = by[c]
                    f.write("\t".join(str(x) for x in (
                        name, tau, c, len(v), mpmath.nstr(max(v), 20), mpmath.nstr(min(v), 20),
                        mpmath.nstr(max(abs(x) for x in v), 20), len({mpmath.nstr(x, 40) for x in v}))) + "\n")
            keep = [(idx, v) for idx, v in sorted(u.items()) if v != 0 and -mpmath.log(abs(v), 2) <= Q.MAX_D]
            ijk = array("H", (x for idx, _ in keep for x in idx))
            d = array("f", (float(-mpmath.log(abs(v), 2)) for _, v in keep))
            sg = array("b", (1 if v > 0 else -1 for _, v in keep))
            dmax = max(d) if len(d) else 0.0
            fn = f"frame_{tau:06d}.trz"
            with gzip.GzipFile(fdir / fn, "wb", compresslevel=9, mtime=0) as g:
                g.write(b"TRIV")
                g.write(struct.pack("<iiif", 64, tau, len(keep), dmax))
                if sys.byteorder != "little":
                    ijk.byteswap(); d.byteswap()
                g.write(ijk.tobytes()); g.write(d.tobytes()); g.write(sg.tobytes())
            (fdir / f"frame_{tau:06d}.json").write_text(json.dumps(dict(
                tau=tau, file=fn, count=len(keep), count_total=262144, dmax=float(dmax),
                source_sha256=Q.sha256(state(name, tau)))), encoding="utf-8")
            far = by["i:o j:o k:o"]
            nzc = sum(1 for v in u.values() if v != 0)
            big = sorted(((max(abs(x) for x in v), c, len(v)) for c, v in by.items()), reverse=True)[:6]
            note("%s  %s tau %3d  cells with u != 0: %6d  in the frame: %6d | i:o j:o k:o (%d cells): max %s min %s | largest |u| by class: %s | read in %.0f s" % (
                time.strftime("%H:%M:%S"), name, tau, nzc, len(keep), len(far), mpmath.nstr(max(far), 6), mpmath.nstr(min(far), 6),
                "; ".join(f"{c} ({n}) {mpmath.nstr(a, 6)}" for a, c, n in big), time.time() - t0))
        frames = [json.loads((fdir / f"frame_{t:06d}.json").read_text(encoding="utf-8")) for t in range(STEPS + 1)]
        (fdir / "index.json").write_text(json.dumps(dict(
            N=64, name="n64_packed_" + name,
            desc="displacement from the reference run (packed 64x64x64), d = -log2|u|, sign = sign of u, ruler cell (7,7,7); " + name,
            source_states=str((RUNS / name / "states").relative_to(HERE)), dmax=max(f["dmax"] for f in frames), frames=frames),
            indent=1, ensure_ascii=False), encoding="utf-8")
        note(f"{name}: index.json written")


if __name__ == "__main__":
    main()
