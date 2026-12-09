#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作業 (g): N = 512 の 14 ブロックの状態（対照走行の τ = 150）に 1 マスの乱れを載せて 100 歩走らせ、対照と比べる（2026-12-09）。

主任代行（Web の Gemini 4 Neon）の設計案、木原さんの了解による。
  - 出発点: runs/n512_c3window_uniform_defect_tau300_p512_control_20261209/B1_p512/states/state_tau_000150.tri2（512 bit）。
  - 乱れ: 1 マスの値に δ を足す。δ = （その状態で絶対値が最大の成分の絶対値）× 2^-10（= 0.0009765625 倍）、符号は足す先のマスと同じ。
    状態ファイルの 1 行（16 進の仮数）を整数演算で書き換える。仮数の桁からあふれる下位のビットは切り捨てる（2^-510 程度）。
    ほかの行は 1 文字も変えない（書き換えた行の数を summary に記録）。状態を割る・そろえる操作はしていない。
  - ケース（--case）:
      case1: 14 ブロックの 1 つ、外側 (0,0,0) × 中間 (1,0,1) のブロックの中で、絶対値が最大のマス（同値なら添字の小さいほう）。
      case2: 14 ブロックの外、外側 (0,0,0) × 中間 (0,0,0) のブロックの中で、絶対値が最大のマス。
  - エンジン（無改変）に --init-file で読ませ、512 bit で 100 歩（τ = 150 → 250）。毎歩の指標は対照走行と同じ定義。10 歩ごとの状態を残す。
  - 対照との比較（τ = 150, 160, …, 250。対照走行が残した 10 歩ごとの状態と比べる）:
      読出しのための操作として、乱れありと対照それぞれの状態を、自分の二乗和の平方根で割ってそろえる（全体の定数倍は Tri の軌道の向きを変えない）。
      符号は内積が正になるほうにそろえる。値は 16 進の仮数の先頭 13 桁から倍精度で読む（相対 1e-15 程度）。最大成分の 2^-60 未満の成分は 0 とみなす。
      delta_norm           : 差 Δ の二乗和の平方根
      frac_pert_block      : Δ の二乗和のうち、乱れを置いたブロックにある割合
      frac_14_others       : 14 ブロックのうち、置いたブロック以外にある割合
      frac_B1B3            : B1×B3 と B3×B1 の 98 ブロックにある割合
      frac_rest            : それ以外
      n_blocks_delta       : Δ のブロックごとの二乗和が全体の 1e-6 を超えるブロックの数
      rest_weight_pert/ctrl: 14 ブロック以外の重み（乱れあり／対照）
      spread14_pert        : 14 ブロックの間の重みの log2(最大/最小)（乱れあり。対照は 0）
      pair23/45/67         : 内側の添字 3 つがすべて {0,1,x,y}（x,y はその色の対）に入り、かつ {0,1} だけではない成分の重み（乱れあり）。
                             対照でも同じ量を出す（列 *_ctrl）。
出力: runs/n512_14block_perturbation_g_20261209/<case>/
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import platform
import subprocess
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n512_c3window_uniform_defect_tau300_p512_control_20261209 as ctl  # noqa: E402

anti = ctl.anti
ENGINE = ctl.ENGINE
CTRL_STATES = ctl.OUT / "B1_p512" / "states"
BASE = HERE / "runs" / "n512_14block_perturbation_g_20261209"
TAU0, NSTEPS, PREC, THREADS, KEEP_EVERY = 150, 100, 512, 10, 10
SHIFT = 10
CASES = {"case1": ((0, 0, 0), (1, 0, 1)), "case2": ((0, 0, 0), (0, 0, 0))}
O8 = sorted(anti.O8_DICT.keys())
OIDX = {k: n for n, k in enumerate(O8)}


def typ(c):
    z = tuple(x == 0 for x in c)
    return {(True, True, True): "A0", (True, False, False): "B1", (False, True, False): "B2", (False, False, True): "B3"}.get(z, "Phi")


def parse_mant(tok: str):
    """'-0.hhh@0' -> (sign, 整数 M, 桁数 n)。値 = sign * M / 16^n。"""
    s = -1 if tok.startswith("-") else 1
    body = tok.lstrip("-")
    mant, hexexp = body.split("@")
    assert mant.startswith("0.") and int(hexexp) == 0, tok
    digits = mant[2:]
    return s, int(digits, 16), len(digits)


def make_perturbed(src: pathlib.Path, dst: pathlib.Path, outer, mid) -> dict:
    lines = src.read_text(encoding="utf-8").split("\n")
    start = next(n for n, ln in enumerate(lines) if ln.startswith("FORMAT")) + 1
    top = None      # (log2|v|, line index)
    best = None     # ブロックの中の最大
    for n in range(start, len(lines)):
        p = lines[n].split()
        if len(p) < 5:
            continue
        i, j, k = int(p[0]), int(p[1]), int(p[2])
        s, M, nd = parse_mant(p[3])
        if M == 0:
            continue
        lg = math.log2(M) - 4 * nd + int(p[4])
        if top is None or lg > top[0]:
            top = (lg, n)
        if (i // 64, j // 64, k // 64) == outer and ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8) == mid:
            if best is None or lg > best[0] + 1e-12:
                best = (lg, n)
    pt = lines[top[1]].split()
    _, Mt, ndt = parse_mant(pt[3])
    et = int(pt[4])
    pc = lines[best[1]].split()
    sc, Mc, ndc = parse_mant(pc[3])
    ec = int(pc[4])
    assert ndt == ndc
    # δ = |v_top| * 2^-SHIFT = Mt * 2^(et - SHIFT) / 16^nd。足す先の仮数の単位 2^ec / 16^nd に直す。
    sh = et - SHIFT - ec
    add = (Mt << sh) if sh >= 0 else (Mt >> (-sh))
    Mn = Mc + add
    en = ec
    dropped_bits = max(0, -sh)
    while Mn >= 16 ** ndc:
        Mn >>= 4
        en += 4
        dropped_bits += 4
    new_tok = ("-" if sc < 0 else "") + "0." + format(Mn, "x").zfill(ndc) + "@0"
    old_line = lines[best[1]]
    lines[best[1]] = f"{pc[0]} {pc[1]} {pc[2]} {new_tok} {en}"
    dst.write_text("\n".join(lines), encoding="utf-8")
    new = dst.read_text(encoding="utf-8").split("\n")
    n_changed = sum(1 for a, b in zip(lines if False else src.read_text(encoding="utf-8").split("\n"), new) if a != b)
    cell = (int(pc[0]), int(pc[1]), int(pc[2]))
    return {"cell_ijk": list(cell), "cell_inner": [c % 8 for c in cell], "cell_log2_abs_before": best[0], "top_log2_abs": top[0],
            "top_cell_ijk": [int(x) for x in pt[:3]], "relative_delta_to_cell": float(add / Mc), "delta_over_top": 2.0 ** -SHIFT,
            "low_bits_dropped": dropped_bits, "old_line": old_line[:80], "new_line": lines[best[1]][:80], "n_lines_changed": n_changed}


def load(path: pathlib.Path) -> np.ndarray:
    """(4096 ブロック, 512) の倍精度配列。自分の最大成分を 1 とする（そのあと呼ぶ側で二乗和にそろえる）。"""
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        in_body = False
        for line in f:
            if not in_body:
                in_body = line.startswith("FORMAT")
                continue
            p = line.split()
            if len(p) < 5:
                continue
            tok = p[3]
            s = -1.0 if tok.startswith("-") else 1.0
            d = tok.lstrip("-")[2:15]
            m = int(d, 16)
            if m == 0:
                continue
            rows.append((int(p[0]), int(p[1]), int(p[2]), s * m / 16.0 ** len(d), int(p[4])))
    emax = max(r[4] for r in rows)
    a = np.zeros((4096, 512))
    for i, j, k, m, e in rows:
        if e - emax < -60:
            continue
        b = OIDX[(i // 64, j // 64, k // 64)] * 64 + OIDX[((i // 8) % 8, (j // 8) % 8, (k // 8) % 8)]
        a[b, (i % 8) * 64 + (j % 8) * 8 + (k % 8)] = math.ldexp(m, e - emax)
    return a / np.linalg.norm(a)


def block_sets(pert_block):
    t = [(typ(a), typ(b)) for a in O8 for b in O8]
    main = np.array([x in (("A0", "B2"), ("B2", "A0")) for x in t])
    b13 = np.array([x in (("B1", "B3"), ("B3", "B1")) for x in t])
    pb = np.zeros(4096, dtype=bool)
    pb[pert_block] = True
    return main, b13, pb


def pair_weights(a):
    w = (a ** 2).sum(axis=0).reshape(8, 8, 8)
    out = {}
    for name, (x, y) in (("pair23", (2, 3)), ("pair45", (4, 5)), ("pair67", (6, 7))):
        idx = [0, 1, x, y]
        out[name] = float(w[np.ix_(idx, idx, idx)].sum() - w[:2, :2, :2].sum())
    return out


def compare(od: pathlib.Path, out_dir: pathlib.Path, pert_block: int) -> dict:
    main, b13, pb = block_sets(pert_block)
    rows = {}
    cols = ["tau", "delta_norm", "frac_pert_block", "frac_14_others", "frac_B1B3", "frac_rest", "n_blocks_delta",
            "rest_weight_pert", "rest_weight_ctrl", "spread14_pert", "pair23", "pair45", "pair67", "pair23_ctrl", "pair45_ctrl", "pair67_ctrl"]
    with open(out_dir / "compare_with_control.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(cols) + "\n")
        for t in range(TAU0, TAU0 + NSTEPS + 1, KEEP_EVERY):
            src = (out_dir / "init_perturbed_tau150.tri2") if t == TAU0 else (od / "states" / f"state_tau_{t:06d}.tri2")
            p = load(src)
            c = load(CTRL_STATES / f"state_tau_{t:06d}.tri2")
            if float((p * c).sum()) < 0:
                p = -p
            d = p - c
            db = (d ** 2).sum(axis=1)
            tot = float(db.sum())
            wp = (p ** 2).sum(axis=1)
            wc = (c ** 2).sum(axis=1)
            r = {"tau": t, "delta_norm": math.sqrt(tot), "frac_pert_block": float(db[pb].sum() / tot),
                 "frac_14_others": float(db[main & ~pb].sum() / tot), "frac_B1B3": float(db[b13 & ~pb].sum() / tot),
                 "frac_rest": float(db[~main & ~b13 & ~pb].sum() / tot), "n_blocks_delta": int((db > 1e-6 * tot).sum()),
                 "rest_weight_pert": float(wp[~main].sum()), "rest_weight_ctrl": float(wc[~main].sum()),
                 "spread14_pert": float(np.log2(wp[main].max() / wp[main].min()))}
            r.update(pair_weights(p))
            r.update({k + "_ctrl": x for k, x in pair_weights(c).items()})
            f.write("\t".join(f"{r[k]:.8g}" if isinstance(r[k], float) else str(r[k]) for k in cols) + "\n")
            f.flush()
            rows[str(t)] = r
            print(f"[compare tau={t}] |Δ|={r['delta_norm']:.4e} pert_block={r['frac_pert_block']:.4f} 14others={r['frac_14_others']:.4f} "
                  f"B1B3={r['frac_B1B3']:.4f} rest={r['frac_rest']:.4f} nblk={r['n_blocks_delta']} spread14={r['spread14_pert']:.3e} "
                  f"rest_w={r['rest_weight_pert']:.6e}/{r['rest_weight_ctrl']:.6e}", flush=True)
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=sorted(CASES), required=True)
    args = ap.parse_args()
    outer, mid = CASES[args.case]
    out_dir = BASE / args.case
    out_dir.mkdir(parents=True, exist_ok=True)
    init = out_dir / "init_perturbed_tau150.tri2"
    info = make_perturbed(CTRL_STATES / f"state_tau_{TAU0:06d}.tri2", init, outer, mid)
    print("perturbation:", info, flush=True)
    assert info["n_lines_changed"] == 1
    od = out_dir / "run_p512"
    od.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(NSTEPS), "--threads", str(THREADS),
           "--save-every", "1", "--out-dir", str(od)]
    (od / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
    summary = {"python": platform.python_version(), "platform": platform.platform(), "engine_sha256": anti.sha256(ENGINE),
               "script": pathlib.Path(__file__).name, "script_sha256": anti.sha256(pathlib.Path(__file__)), "case": args.case,
               "outer_block": list(outer), "mid_block": list(mid), "tau0": TAU0, "nsteps": NSTEPS, "prec_bits": PREC,
               "source_state_sha256": anti.sha256(CTRL_STATES / f"state_tau_{TAU0:06d}.tri2"), "init_sha256": anti.sha256(init),
               "perturbation": info}
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")

    t0 = time.time()
    so, se = open(od / "stdout.txt", "w", encoding="utf-8"), open(od / "stderr.txt", "w", encoding="utf-8")
    proc = subprocess.Popen(cmd, stdout=so, stderr=se)
    traj = od / "trajectory.tsv"
    ps = open(out_dir / "per_step.tsv", "w", encoding="utf-8", newline="\n")
    ps.write("tau\tnz\tdom_nz\tdom_C\tdom_C3\tmax_de_C\tmax_de_C3\touter_dom_edges\tmid_dom_edges\touter_pr\tmid_pr\tpair01\tpair23\tpair45\tpair67\n")
    done = TAU0 - 1
    last = TAU0 + NSTEPS
    while True:
        running = proc.poll() is None
        cur = anti.latest_logged_tau(traj)
        upto = (cur - 1) if running else last
        while done + 1 <= upto:
            sp = od / "states" / f"state_tau_{done + 1:06d}.tri2"
            if not sp.exists():
                break
            m = anti.analyze_snapshot_simple(sp)
            fr = m["inner_pair_fracs"]
            ps.write(f"{done + 1}\t{m['nz']}\t{m['dom_nz']}\t{m['dom_C']}\t{m['dom_C3']}\t{m['max_de_C']}\t{m['max_de_C3']}\t"
                     f"{m['outer_dom_edges']}\t{m['mid_dom_edges']}\t{m['outer_pr']}\t{m['mid_pr']}\t"
                     f"{fr['(0,1)']}\t{fr['(2,3)']}\t{fr['(4,5)']}\t{fr['(6,7)']}\n")
            ps.flush()
            if (done + 1) % 10 == 0:
                print(f"[tau={done + 1}] nz={m['nz']} dom=(C {m['dom_C']}, C3 {m['dom_C3']}) out_pr={m['outer_pr']:.6f} mid_pr={m['mid_pr']:.6f} "
                      f"pairs=({fr['(2,3)']:.6f},{fr['(4,5)']:.6f},{fr['(6,7)']:.6f}) t={time.time() - t0:.0f}s", flush=True)
            if (done + 1) % KEEP_EVERY != 0:
                sp.unlink()
            done += 1
        if not running:
            break
        time.sleep(3)
    so.close()
    se.close()
    ps.close()
    status = "completed" if (proc.returncode == 0 and done == last) else f"ended_rc{proc.returncode}_last_tau{done}"
    summary.update({"status": status, "wall_sec": round(time.time() - t0, 1)})
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"RUN DONE status={status} wall={summary['wall_sec']}s", flush=True)
    pert_block = OIDX[outer] * 64 + OIDX[mid]
    summary["compare"] = compare(od, out_dir, pert_block)
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
