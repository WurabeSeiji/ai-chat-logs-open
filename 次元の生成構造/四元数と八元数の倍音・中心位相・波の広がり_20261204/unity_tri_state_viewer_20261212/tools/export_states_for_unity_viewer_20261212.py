#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""状態ファイル（.tri2、BIGEXP_HEX）を、Unity の 3D 表示用の小さいバイナリに書き出す（2026-12-12）。

対象は「走行系の初期値を作るための走行」の 3 つ（木原さんの整理、2026-12-12）:
  N = 8   : O8 + 種 (0,1,0) = 1/10000 の τ = 0 だけ（前段の走行なし）
  N = 64  : O8xO8 + 種 (0,1,0) = 1/10000、τ = 0..5000（保存した歩。400 までは N = 512 と同じ歩）
  N = 512 : O8xO8x(O8 + 種 1/640000)（全区画に均一）、τ = 0..5000（保存した歩。2026-12-14 に 400 から延長）

読出しだけの変換（申告）:
  各状態ファイルの各マス (i,j,k) の値 x について、
      d = log2(その状態で最大の |x|) - log2|x|     （最大から何ビット下か。d >= 0）
  と符号を書き出す。状態ファイルには触らない。全体に共通の指数（E_DEC）は差で消えるので使わない。
  log2|x| は、指数（整数、桁落ちなし）の差を先に整数で取り、仮数の上位 13 桁（16 進）の log2 を足す。
  d は float32 で保存するので、有効なのは 7 桁程度（表示用）。
  d が 1e30 ビットを超えるマスは 1e30 に止める（実数で表せなくなるため。表示の上限は 2,048 ビット）。

出力（--out で指定。既定は ../Assets/StreamingAssets/tri_states）:
  n<N>/index.json           : N、歩の一覧、各歩の成分数、d の最大、入力ファイルの sha256
  n<N>/frame_<tau>.bin      : 'TRIV'(4) | int32 N | int32 tau | int32 count | float32 dmax
                              | uint16 ijk[count*3] | float32 d[count] | int8 sign[count]   （little endian）
使い方: python3 export_states_for_unity_viewer_20261212.py [--only 8 64 512] [--out DIR] [--max-d 2048]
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
SOURCES = {
    8: dict(states=os.path.join(ENG, "bigexp_v0_1", "runs", "n8_control_bigexp_v0_1", "I1_prec512", "states"),
            desc="O8 + seed (0,1,0)=1/10000, tau=0 only (no generating run at N=8)", taus=[0], tau_max=0),
    64: dict(states=os.path.join(ENG, "bigexp_v0_1", "runs", "n64_bg_generation_states_to_tau5000_20261212",
                                 "I1_prec512", "states"),
             desc="O8xO8 + seed (0,1,0)=1/10000, 512 bit", taus=None, tau_max=5000),
    # 2026-12-14：N = 512 を τ = 5000 までの走行（12/12〜12/14、エンジン v0_3）に差し替えた。
    # 状態は段 1（τ = 0..400）と段 2（τ = 400..5000）の 2 つのフォルダにある。τ = 400 は両方にあり、段 1 の方を使う。
    512: dict(states=[os.path.join(ENG, "bigexp_v0_3_sparse_fullsave", "runs", "n512_uniform_thin_seed_tau5000_20261212",
                                   "stage1_tau0_to_400", "states"),
                      os.path.join(ENG, "bigexp_v0_3_sparse_fullsave", "runs", "n512_uniform_thin_seed_tau5000_20261212",
                                   "stage2_tau400_to_5000", "states")],
              desc="O8xO8x(O8 + eps*E(0,1,0)), eps=1/640000 in every piece, 512 bit", taus=None, tau_max=5000),
}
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
    ap.add_argument("--only", nargs="+", type=int, default=[8, 64, 512])
    ap.add_argument("--out", default=os.path.normpath(os.path.join(HERE, "..", "Assets", "StreamingAssets", "tri_states")))
    ap.add_argument("--max-d", type=float, default=None,
                    help="d がこれより大きいマスは書かない（Web 版は 2048。ビューアの帯の右端と同じ値にする）")
    ap.add_argument("--gzip", action="store_true",
                    help="frame を gzip で固めて frame_<tau>.trz に書く（Web 版用。ビューアが先頭 2 バイトで見分けて展開する）")
    args = ap.parse_args()
    for N in args.only:
        src = SOURCES[N]
        sds = src["states"] if isinstance(src["states"], list) else [src["states"]]
        where = {}          # tau -> 状態ファイルのあるフォルダ（先に書いたフォルダを優先）
        for sd in sds:
            for fn in os.listdir(sd):
                m = re.fullmatch(r"state_tau_(\d+)\.tri2", fn)
                if m and int(m.group(1)) <= src["tau_max"]:
                    where.setdefault(int(m.group(1)), sd)
        taus = sorted(where) if src["taus"] is None else [t for t in sorted(where) if t in src["taus"]]
        od = os.path.join(args.out, f"n{N}")
        os.makedirs(od, exist_ok=True)
        frames = []
        t0 = time.time()
        for t in taus:
            sp = os.path.join(where[t], f"state_tau_{t:06d}.tri2")
            fn = f"frame_{t:06d}.trz" if args.gzip else f"frame_{t:06d}.bin"
            n_, tau_, count, dmax, count_total = convert(sp, os.path.join(od, fn), args.max_d, args.gzip)
            assert n_ == N and tau_ == t, (n_, tau_, N, t)
            frames.append(dict(tau=t, file=fn, count=count, count_total=count_total, dmax=dmax, source_sha256=sha256_file(sp)))
            print(f"N={N} tau={t} count={count} dmax={dmax:.1f} bits  ({time.time() - t0:.0f}s)", flush=True)
        index = dict(N=N, desc=src["desc"], source_states=" ; ".join(os.path.relpath(sd, HERE) for sd in sds),   # ビューアは文字列として読む
                     dmax=max(fr["dmax"] for fr in frames), frames=frames)
        with open(os.path.join(od, "index.json"), "w", encoding="utf-8") as f:
            json.dump(index, f, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
