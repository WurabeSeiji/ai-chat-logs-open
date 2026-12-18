#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 8×8×8 で、マス (0,0,0) だけ (1+ε) 倍にした走行の、基準の走行からの変位（全マス・全歩）。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  基準  run_n8_all_64_positions_of_the_8x8x8_filled_with_the_stable_2x2x2_array_to_100_steps_20261218.py
  変更  run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_the_cell_000_times_1_plus_eps_to_100_steps_20261218.py
        （ε = 1/16、1/1024、1/640000。τ = 0〜100 の全ての歩を保存、512 ビット）
変位の定義（割り算はこの読出しの中だけ。走行には入っていない）:
  物差しのマス r = (7,7,7)（(0,0,0) と添字の値も対も共有しないマス）を決め、同じ歩 τ で
      u_c(τ) = [x_c / x_r]（変更した走行） ÷ [x_c / x_r]（基準の走行） − 1
  基準の走行では x_c / x_r は ±1 なので、u_c は「基準の大きさ 1 からのずれ」である。
  全マスに共通にかかる倍率の違いは、物差しとの比で消える。読めるのはマス同士の比のずれだけで、
  物差しのマス自身は定義から u = 0 になる。物差しの選び方による違いを見るため、(0,0,0) と値も対も共有しない
  マス（i,j,k とも 2〜7、216 個）の u の最大と最小も書く。
マスの類：各添字について s（値が 0＝変えたマスと同じ値）、p（値が 1＝同じ対のもう片方）、o（2〜7）で分けた 27 類。
出力:
  results/<このファイル名>.tsv                : 走行 × 歩 × 類ごとの、マスの数、u の最大・最小（符号つき）、|u| の最大、u の種類の数（40 桁）
  results/<このファイル名>_cells_tau_0_to_12.tsv : τ = 0〜12 の全マスの u（30 桁）
  results/<このファイル名>.txt                : 要約
  results/<このファイル名>_frames/<走行>/     : Unity のビューアの形式（tools の export と同じ並び）
      frame_<tau>.trz（gzip。Web 版のビューアと同じ） : 'TRIV' | int32 N | int32 tau | int32 count | float32 dmax | uint16 ijk[count*3] | float32 d[count] | int8 sign[count]
      d = −log2|u|（基準の大きさ 1 から何ビット下のずれか）、sign = u の符号（＋：基準より大きい、−：小さい）。
      マスそのものの符号ではない。u = 0 のマスと d > 2048 のマスは書かない。index.json も同じ形。
使い方: python3 このファイル
"""
import collections
import gzip
import hashlib
import json
import pathlib
import struct
import sys
from array import array

import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402

mpmath.mp.prec = 1024
RUNS_DIR = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
REF = RUNS_DIR / "n8_all_64_positions_filled_with_the_stable_2x2x2_array_to_100_steps_20261218" / "all_64_positions" / "states"
CH = RUNS_DIR / "n8_all_64_positions_filled_and_the_cell_000_times_1_plus_eps_to_100_steps_20261218"
NAMES = ["cell_000_times_1_plus_1over16", "cell_000_times_1_plus_1over1024", "cell_000_times_1_plus_1over640000"]
OUT = HERE / "results" / pathlib.Path(__file__).stem
RULER = (7, 7, 7)
MAX_D = 2048.0
TXT_TAUS = (0, 1, 2, 3, 4, 5, 6, 8, 10, 20, 30, 50, 75, 100)


def load(path):
    st = tbio.load_bigexp_state_mpmath(str(path), prec_bits=1024)
    ent = st["entries"]
    mr, er = ent[RULER]
    return {idx: mpmath.ldexp(m, e - er) / mr for idx, (m, e) in ent.items()}, st["E"], ent[RULER]


def cls(idx):
    return " ".join(n + ":" + ("s" if v == 0 else "p" if v == 1 else "o") for n, v in zip("ijk", idx))


def sha256(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def main():
    rows, cellrows, txt = [], [], []
    ref_abs = []
    for name in NAMES:
        fdir = pathlib.Path(str(OUT) + "_frames") / name
        fdir.mkdir(parents=True, exist_ok=True)
        frames = []
        txt.append(f"== {name}")
        for tau in range(101):
            ref, E_ref, (mr, er) = load(REF / f"state_tau_{tau:06d}.tri2")
            if name == NAMES[0]:
                ref_abs.append(mpmath.log(abs(mr), 2) + er + E_ref)
            sp = CH / name / "states" / f"state_tau_{tau:06d}.tri2"
            ch, _, _ = load(sp)
            assert set(ref) == set(ch) and len(ref) == 512
            u = {idx: ch[idx] / ref[idx] - 1 for idx in ref}
            by = collections.defaultdict(list)
            for idx, v in u.items():
                by[cls(idx)].append(v)
            for c in sorted(by):
                v = by[c]
                rows.append((name, tau, c, len(v), mpmath.nstr(max(v), 20), mpmath.nstr(min(v), 20),
                             mpmath.nstr(max(abs(x) for x in v), 20), len({mpmath.nstr(x, 40) for x in v})))
            if tau <= 12:
                for idx in sorted(u):
                    cellrows.append((name, tau, idx[0], idx[1], idx[2], cls(idx), mpmath.nstr(u[idx], 30)))
            keep = [(idx, v) for idx, v in sorted(u.items()) if v != 0 and -mpmath.log(abs(v), 2) <= MAX_D]
            ijk = array("H", (x for idx, _ in keep for x in idx))
            d = array("f", (float(-mpmath.log(abs(v), 2)) for _, v in keep))
            sg = array("b", (1 if v > 0 else -1 for _, v in keep))
            dmax = max(d) if len(d) else 0.0
            fn = f"frame_{tau:06d}.trz"
            with gzip.GzipFile(fdir / fn, "wb", compresslevel=9, mtime=0) as g:
                g.write(b"TRIV")
                g.write(struct.pack("<iiif", 8, tau, len(keep), dmax))
                if sys.byteorder != "little":
                    ijk.byteswap(); d.byteswap()
                g.write(ijk.tobytes()); g.write(d.tobytes()); g.write(sg.tobytes())
            frames.append(dict(tau=tau, file=fn, count=len(keep), count_total=512, dmax=float(dmax), source_sha256=sha256(sp)))
            if tau in TXT_TAUS:
                far = by["i:o j:o k:o"]
                nzc = sum(1 for v in u.values() if v != 0)
                big = sorted(((max(abs(x) for x in v), c, len(v)) for c, v in by.items()), reverse=True)[:6]
                txt.append("  tau %3d  cells with u != 0: %3d  shown in the frame: %3d | i:o j:o k:o (216 cells): max %s min %s | largest |u| by class: %s" % (
                    tau, nzc, len(keep), mpmath.nstr(max(far), 6), mpmath.nstr(min(far), 6),
                    "; ".join(f"{c} ({n}) {mpmath.nstr(a, 6)}" for a, c, n in big)))
        (fdir / "index.json").write_text(json.dumps(dict(
            N=8, name="n8_packed_" + name, desc="displacement from the reference run (packed 8x8x8), d = -log2|u|, sign = sign of u, ruler cell (7,7,7); " + name,
            source_states=str((CH / name / "states").relative_to(HERE)), dmax=max(f["dmax"] for f in frames), frames=frames),
            indent=1, ensure_ascii=False), encoding="utf-8")
        print(name, "done", flush=True)
    txt.append("== reference run: log2 of the absolute magnitude of the cells (mantissa, exponent and the common exponent E), tau 0..5: "
               + ", ".join(mpmath.nstr(x, 12) for x in ref_abs[:6]))
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("run\ttau\tclass\tcells\tu_max\tu_min\tabs_u_max\tdistinct_u_40_digits\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    with open(str(OUT) + "_cells_tau_0_to_12.tsv", "w", encoding="utf-8") as f:
        f.write("run\ttau\ti\tj\tk\tclass\tu\n")
        for r in cellrows:
            f.write("\t".join(str(x) for x in r) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
