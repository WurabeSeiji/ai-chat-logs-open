#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""状態ファイル（.tri2、BIGEXP_HEX）を、Unity の 3D 表示用の小さいバイナリに書き出す（2026-12-12）。

対象（2026-12-14 に 7 つに増やした。N と種の入れ方の組み合わせ）:
  種なし = 表だけ。種 1 = 表 ＋ 種を (0,1,0) の 1 か所に 1/10000（N = 64 の 12/12 の走行の形）。
  種 2 = 8×8×8 の区画ごとに種 (0,1,0) を 1/640000（N = 512 の走行の形。N = 8 では 1 個、N = 64 では 64 個）。
    名前          書き出すフォルダ  入力の走行
    n8_noseed     n8_noseed         N = 8 、種なし（12/14、エンジン v0_3）
    n8_seed1      n8_seed1          N = 8 、種 1  （12/14、エンジン v0_3）
    n8_seed2      n8_seed2          N = 8 、種 2  （12/14、エンジン v0_3）
    n64_noseed    n64_noseed        N = 64、種なし（12/14、エンジン v0_3）
    n64_seed1     n64               N = 64、種 1  （12/12、エンジン v0_1。フォルダ名は 12/12 のまま）
    n64_seed2     n64_seed2         N = 64、種 2  （12/14、エンジン v0_3）
    n512_seed2    n512              N = 512、種 2 （12/12〜14、エンジン v0_3。フォルダ名は 12/12 のまま）
  どれも 512 ビット、τ = 0..5000 の保存した 89 歩。
  2026-12-16 に、全てのマスに毎歩種を足す走行（12/15、エンジン v0_4、512 ビット、表から）の 8 つを足した。
    n8_every_plus_a / _b / _c    N = 8 、毎歩 ＋ε、ε = 1/10000 / 1/640000 / 1/40960000。s = 0..40000 の保存した 159 歩
    n8_every_alt_a / _b / _c     N = 8 、＋ε と −ε を 1 歩ごとに入れ替え、ε は同じ 3 通り。同じ 159 歩
    n64_every_plus_a             N = 64、毎歩 ＋ε、ε = 1/10000。s = 0..400 の保存した 12 歩
    n64_every_alt_a              N = 64、交互、ε = 1/10000。同じ 12 歩
  これらの状態ファイルは、その歩の種を足す前の状態である（エンジン v0_4 の保存の仕様）。
  2026-12-17 に、「種なし 2」の 3 つを足した（12/16〜17 の走行、エンジン v0_4、512 ビット、種なし）。
  初期値は、2×2×2 の安定な周期 2 の符号配列 (+1 +1 +1 -1 -1 -1 +1 -1) を、全ての 8×8×8 区画の
  i,k ∈ {6,7}、j ∈ {0,1} の 8 マスに置いたもの（積表ではない）。3 つとも同じ位置・同じ配列。
    n8_noseed2     N = 8 、1 区画。  s = 0..40000 の保存した 160 歩
    n64_noseed2    N = 64、512 区画。s = 0..40000 の保存した 160 歩
    n512_noseed2   N = 512、262,144 区画。s = 0..100 の保存した 16 歩（走行は 3 つのフォルダに分かれている）
  2026-12-18 に、「基点＋ε」の 3 つを足した（12/18 の走行、エンジン v0_4、512 ビット、種なし）。
  初期値は「種なし 2」の N = 64 の状態（基点）で、区画 (0,0,0) のマス (6,0,6) だけ (1+ε) 倍。
    n64_base_eps_1 / _2 / _3    ε = 1/16 / 1/1024 / 1/640000。s = 0..100000 の保存した 184 歩
  n64_base_eps_1 だけ、s = 15300..15500 の毎歩（201 歩）を、同じ初期値・同じ設定で 16,000 歩まで走り直した走行
  （共通の保存歩 100 個はバイト一致）から足す。1 歩ごとの増分 c が −2 から 0 に移る s = 15414〜15423 を映すため。
  12/12 の版にあった「N = 8 の τ = 0 だけ」（フォルダ n8、bigexp_v0_1/runs/n8_control_bigexp_v0_1）は、
  n8_seed1 に置き換えた（同じ初期値で τ = 5000 まで走らせたもの）。

読出しだけの変換（申告）:
  各状態ファイルの各マス (i,j,k) の値 x について、
      d = log2(その状態で最大の |x|) - log2|x|     （最大から何ビット下か。d >= 0）
  と符号を書き出す。状態ファイルには触らない。全体に共通の指数（E_DEC）は差で消えるので使わない。
  log2|x| は、指数（整数、桁落ちなし）の差を先に整数で取り、仮数の上位 13 桁（16 進）の log2 を足す。
  d は float32 で保存するので、有効なのは 7 桁程度（表示用）。
  d が 1e30 ビットを超えるマスは 1e30 に止める（実数で表せなくなるため。表示の上限は 2,048 ビット）。

出力（--out で指定。既定は ../Assets/StreamingAssets/tri_states）:
  <フォルダ>/index.json     : N、名前、歩の一覧、各歩の成分数、d の最大、入力ファイルの sha256
  <フォルダ>/frame_<tau>.bin     : 'TRIV'(4) | int32 N | int32 tau | int32 count | float32 dmax
                              | uint16 ijk[count*3] | float32 d[count] | int8 sign[count]   （little endian）
使い方: python3 export_states_for_unity_viewer_20261212.py [--only 名前 ...] [--out DIR] [--max-d 2048]
  Web 版（Unity/ の公開プロジェクト）用:
    python3 export_states_for_unity_viewer_20261212.py --max-d 2048 --gzip --out <repo>/Unity/Assets/StreamingAssets/tri_states
"""
import argparse
import gzip
import hashlib
import json
import math
import os
import re
import struct
import sys
import time
from array import array

HERE = os.path.dirname(os.path.abspath(__file__))
ENG = os.path.normpath(os.path.join(HERE, "..", "..", "unified_engine_v2"))
V03 = os.path.join(ENG, "bigexp_v0_3_sparse_fullsave", "runs")
SEEDED = os.path.join(V03, "n8_n64_same_form_series_tau5000_20261214")
NOSEED = os.path.join(V03, "n8_n64_no_seed_tau5000_20261214")
SOURCES = {
    "n8_noseed": dict(N=8, folder="n8_noseed", states=os.path.join(NOSEED, "n8_no_seed", "states"),
                      desc="O8 table only, no seed, 512 bit"),
    "n8_seed1": dict(N=8, folder="n8_seed1", states=os.path.join(SEEDED, "n8_form_of_n64_eps_1over10000", "states"),
                     desc="O8 + seed (0,1,0)=1/10000, 512 bit"),
    "n8_seed2": dict(N=8, folder="n8_seed2", states=os.path.join(SEEDED, "n8_form_of_n512_eps_1over640000", "states"),
                     desc="O8 + eps*E(0,1,0), eps=1/640000, 512 bit"),
    "n64_noseed": dict(N=64, folder="n64_noseed", states=os.path.join(NOSEED, "n64_no_seed", "states"),
                       desc="O8xO8 table only, no seed, 512 bit"),
    "n64_seed1": dict(N=64, folder="n64",
                      states=os.path.join(ENG, "bigexp_v0_1", "runs", "n64_bg_generation_states_to_tau5000_20261212",
                                          "I1_prec512", "states"),
                      desc="O8xO8 + seed (0,1,0)=1/10000, 512 bit"),
    "n64_seed2": dict(N=64, folder="n64_seed2",
                      states=os.path.join(SEEDED, "n64_form_of_n512_eps_1over640000", "states"),
                      desc="O8x(O8 + eps*E(0,1,0)), eps=1/640000 in every piece, 512 bit"),
    # 2026-12-14：N = 512 を τ = 5000 までの走行（12/12〜12/14、エンジン v0_3）に差し替えた。
    # 状態は段 1（τ = 0..400）と段 2（τ = 400..5000）の 2 つのフォルダにある。τ = 400 は両方にあり、段 1 の方を使う。
    "n512_seed2": dict(N=512, folder="n512",
                       states=[os.path.join(V03, "n512_uniform_thin_seed_tau5000_20261212", "stage1_tau0_to_400", "states"),
                               os.path.join(V03, "n512_uniform_thin_seed_tau5000_20261212", "stage2_tau400_to_5000", "states")],
                       desc="O8xO8x(O8 + eps*E(0,1,0)), eps=1/640000 in every piece, 512 bit"),
}
V04 = os.path.join(ENG, "bigexp_v0_4_sparse_seed_every_step", "runs")
EV8 = os.path.join(V04, "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215")
EV64 = os.path.join(V04, "n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215")
for _tag, _eps in (("a", "1over10000"), ("b", "1over640000"), ("c", "1over40960000")):
    for _short, _sign in (("plus", "plus"), ("alt", "alternating")):
        SOURCES[f"n8_every_{_short}_{_tag}"] = dict(
            N=8, folder=f"n8_every_{_short}_{_tag}", tau_max=40000,
            states=os.path.join(EV8, f"{_sign}__tau0_table__eps_{_eps}", "states"),
            desc=f"O8 table, seed {_sign} eps={_eps.replace('over', '/')} added to every cell at every step, 512 bit (state before the seed of that step)")
for _short, _sign in (("plus", "plus"), ("alt", "alternating")):
    SOURCES[f"n64_every_{_short}_a"] = dict(
        N=64, folder=f"n64_every_{_short}_a", tau_max=400,
        states=os.path.join(EV64, f"n64_tau0_table__all_cells_every_step__{_sign}__eps_1over10000", "states"),
        desc=f"O8xO8 table, seed {_sign} eps=1/10000 added to every cell at every step, 512 bit (state before the seed of that step)")
P2_8 = os.path.join(V04, "n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216")
P2_64 = os.path.join(V04, "n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216")
P2_512 = os.path.join(V04, "n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216")
_P2 = "stable period-2 sign array (+1 +1 +1 -1 -1 -1 +1 -1) of the 2x2x2 system on the 8 cells i,k in {6,7}, j in {0,1}"
SOURCES["n8_noseed2"] = dict(N=8, folder="n8_noseed2", tau_max=40000,
                             states=os.path.join(P2_8, "ik_67__j_01__array_1", "states"),
                             desc=_P2 + ", no seed, 512 bit")
SOURCES["n64_noseed2"] = dict(N=64, folder="n64_noseed2", tau_max=40000,
                              states=os.path.join(P2_64, "all_512_blocks__ik_67__j_01__array_1", "states"),
                              desc=_P2 + " of every one of the 512 blocks, no seed, 512 bit")
SOURCES["n512_noseed2"] = dict(N=512, folder="n512_noseed2", tau_max=100,
                               states=[os.path.join(P2_512, d, "states")
                                       for d in ("first_10_steps", "continue_10_to_100", "continue_80_to_100")],
                               desc=_P2 + " of every one of the 262144 blocks, no seed, 512 bit")
BASE_EPS = os.path.join(V04, "n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218")
BASE_EPS_RERUN = os.path.join(V04, "n64_base_point_state_with_one_cell_times_1_plus_1over16_rerun_to_16000_every_step_saved_from_15000_to_16000_20261218")
for _n, _eps in ((1, "1over16"), (2, "1over1024"), (3, "1over640000")):
    _st = [os.path.join(BASE_EPS, f"block_000_one_cell_606_times_1_plus_{_eps}", "states")]
    if _n == 1:   # (フォルダ, 最小の歩, 最大の歩) の形は、そのフォルダからその範囲の歩だけを取る
        _st.append((os.path.join(BASE_EPS_RERUN, f"block_000_one_cell_606_times_1_plus_{_eps}", "states"), 15300, 15500))
    SOURCES[f"n64_base_eps_{_n}"] = dict(
        N=64, folder=f"n64_base_eps_{_n}", tau_max=100000, states=_st,
        desc=_P2 + f" of every one of the 512 blocks, the cell (6,0,6) of the block (0,0,0) times 1+{_eps.replace('over', '/')}, no seed, 512 bit")
TAU_MAX = 5000        # tau_max を持たない入力の上限
MANT_DIGITS = 13
D_CAP = 1e30          # d の上限（ビット）。これより下は全部この値にする


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def convert(path, out_path, max_d=None, gz=False):
    """1 つの状態ファイルを読み、frame を書く。戻り値は (N, tau, 書いた数, dmax, 全体の数)。
    max_d を与えると、d がそれより大きいマスは書かない（Web 版用。全体の数は index.json に残す）。"""
    N = tau = None
    ijk = array("H")
    sign = array("b")
    e_int = []          # 4*exp16 + exp2（Python の整数。桁落ちなし）
    lm = array("d")     # log2(仮数)、仮数は [1/16, 1)
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            c = line[0]
            if c == "#":
                continue
            if c.isalpha():
                key, _, val = line.partition(" ")
                if key == "N":
                    N = int(val)
                elif key == "TAU":
                    tau = int(val)
                elif key == "FORMAT" and val.strip() != "BIGEXP_HEX":
                    sys.exit(f"対応していない FORMAT: {val.strip()} ({path})")
                continue
            a, b, c2, tok, e2 = line.split()
            neg = tok[0] == "-"
            if neg:
                tok = tok[1:]
            mant, _, e16 = tok.partition("@")
            if not mant.startswith("0."):
                sys.exit(f"仮数の形が想定外: {tok[:20]} ({path})")
            hx = mant[2:2 + MANT_DIGITS]
            m = int(hx, 16)
            if m == 0:
                continue        # 値 0 の行（あれば）は出さない
            ijk.append(int(a)); ijk.append(int(b)); ijk.append(int(c2))
            sign.append(-1 if neg else 1)
            e_int.append(4 * int(e16) + int(e2))
            lm.append(math.log2(m) - 4 * len(hx))
    emax = max(e_int)
    # 整数の差を先に取ってから実数にする。差が D_CAP ビットを超えるマスは D_CAP に止める
    # （長い走行では、負けた成分が実数で表せないほど下に落ちるため。表示の上限 2,048 ビットよりはるかに大きい）。
    cap = int(D_CAP)
    rel = array("d", ((float(e - emax) + l) if (emax - e) < cap else -D_CAP for e, l in zip(e_int, lm)))
    top = max(rel)
    d = array("f", (top - r for r in rel))
    dmax = max(d)
    count_total = len(sign)
    if max_d is not None:
        keep = [c for c in range(count_total) if d[c] <= max_d]
        ijk = array("H", (v for c in keep for v in (ijk[3 * c], ijk[3 * c + 1], ijk[3 * c + 2])))
        d = array("f", (d[c] for c in keep))
        sign = array("b", (sign[c] for c in keep))
    count = len(sign)
    opener = (lambda p: gzip.GzipFile(p, "wb", compresslevel=9, mtime=0)) if gz else (lambda p: open(p, "wb"))
    with opener(out_path) as g:
        g.write(b"TRIV")
        g.write(struct.pack("<iiif", N, tau, count, dmax))
        if sys.byteorder != "little":
            ijk.byteswap(); d.byteswap()
        g.write(ijk.tobytes()); g.write(d.tobytes()); g.write(sign.tobytes())
    return N, tau, count, float(dmax), count_total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="+", default=list(SOURCES), choices=list(SOURCES))
    ap.add_argument("--out", default=os.path.normpath(os.path.join(HERE, "..", "Assets", "StreamingAssets", "tri_states")))
    ap.add_argument("--max-d", type=float, default=None,
                    help="d がこれより大きいマスは書かない（Web 版は 2048。ビューアの帯の右端と同じ値にする）")
    ap.add_argument("--gzip", action="store_true",
                    help="frame を gzip で固めて frame_<tau>.trz に書く（Web 版用。ビューアが先頭 2 バイトで見分けて展開する）")
    args = ap.parse_args()
    for name in args.only:
        src = SOURCES[name]
        N = src["N"]
        sds = src["states"] if isinstance(src["states"], list) else [src["states"]]
        where = {}          # tau -> 状態ファイルのあるフォルダ（先に書いたフォルダを優先）
        rng = {}
        for c, sd in enumerate(sds):
            if isinstance(sd, tuple):
                sds[c], rng[sd[0]] = sd[0], (sd[1], sd[2])
        for sd in sds:
            lo, hi = rng.get(sd, (0, src.get("tau_max", TAU_MAX)))
            for fn in os.listdir(sd):
                m = re.fullmatch(r"state_tau_(\d+)\.tri2", fn)
                if m and lo <= int(m.group(1)) <= min(hi, src.get("tau_max", TAU_MAX)):
                    where.setdefault(int(m.group(1)), sd)
        taus = sorted(where)
        od = os.path.join(args.out, src["folder"])
        os.makedirs(od, exist_ok=True)
        frames = []
        t0 = time.time()
        for t in taus:
            sp = os.path.join(where[t], f"state_tau_{t:06d}.tri2")
            fn = f"frame_{t:06d}.trz" if args.gzip else f"frame_{t:06d}.bin"
            n_, tau_, count, dmax, count_total = convert(sp, os.path.join(od, fn), args.max_d, args.gzip)
            assert n_ == N and tau_ == t, (n_, tau_, N, t)
            frames.append(dict(tau=t, file=fn, count=count, count_total=count_total, dmax=dmax, source_sha256=sha256_file(sp)))
            print(f"{name} N={N} tau={t} count={count} dmax={dmax:.1f} bits  ({time.time() - t0:.0f}s)", flush=True)
        index = dict(N=N, name=name, desc=src["desc"],
                     source_states=" ; ".join(os.path.relpath(sd, HERE) for sd in sds),   # ビューアは文字列として読む
                     dmax=max(fr["dmax"] for fr in frames), frames=frames)
        with open(os.path.join(od, "index.json"), "w", encoding="utf-8") as f:
            json.dump(index, f, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
