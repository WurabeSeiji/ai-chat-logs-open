#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：毎歩、全部のマスを刻み ε·2^E に丸める（刻みより小さいマスはゼロ）。s = 40000 まで。2026-12-15

木原さんの問い（12/15）:
  「有力なのは最後の全状態に薄く種を入れ続けるルールに思えます　これ事実上外部から分解能を制限している状態に
    近くありませんか？」 → 「では丸める規則でも N=8 で試してみてください」
意図: 「全マスに毎歩 ε·2^E を足す」（run_n8_seed_on_every_cell_at_every_step_20261215.py）が分解能の制限と同じものなら、
  足す代わりに丸めても似た発展になるはず。違いが出れば、それは種が持つ一様な成分（全マスに同じ向きの ＋ε）の効果。

1 歩の中身（エンジン・Tri は変えない。乱数なし。状態どうしの割り算・正規化なし）:
  状態 x(τ) の各マスの保存値 v（値 = v × 2^E）を、ε の整数倍のうちいちばん近いものに置き換える
  （ちょうど中間のときは絶対値の大きいほうへ。|v| < ε/2 のマスはゼロになり、状態ファイルから消える）
  → Tri を 1 回 → x(τ+1)。これを 40000 回。
  申告:
   ・丸めは v·D（D = 1/ε = 10000, 640000, 40960000 の整数）を整数に丸める計算。定数 D を掛けるだけで、状態で割らない。
   ・丸めた値 k/D は 2 進で割り切れないので、608 ビット（16 進 152 桁）の仮数に丸めて状態ファイルに書く
     （エンジンは 512 ビットで読む）。このずれは刻みの 2^-500 倍ほど。
   ・状態ファイルはこのスクリプトが書き直す。書式はエンジンの書式（i j k [-]0.<16進>@0 <2 のべき>）。
   ・保存単位 2^E はエンジンが毎歩決める 2 のべき乗で、いちばん大きいマスの保存値は 1 の前後。
     したがって刻み ε は「いちばん大きいマスに対するおおよその比」（種を足す走行と同じ取り方）。

走行: 出発点 3（τ = 0 の表、12/14 の種 1・種 2 の τ = 5000 の 8 個の状態）× ε 3（1/10000, 1/640000, 1/40960000）= 9 本。
対照: control_rewrite_only … 12/14 の種 1 の τ = 0 の状態から、丸めずに「読んで同じ値を書き直す」だけを毎歩行う（5000 歩）。
      書き直しの書式が正しければ、12/14 の連続走行の軌跡と全歩一致するはず。

記録する量（per_step.tsv、毎歩）:
  norm_log2_before_round(τ): Tri の直後。 norm_log2_after_round(τ): 丸めた直後。nz は非零のマスの数。
  c_tri(τ)        = 2·(k_tri(τ) + norm_before(τ) − 3·norm_after(τ−1))    … Tri 1 回ぶん
  c_with_round(τ) = c_tri(τ) + 2·(norm_after(τ) − norm_before(τ))        … 丸めたあとどうしで測ったもの
保存する状態: 丸める前の x(τ)。s = 0〜5000 は 12/14 と同じ 89 歩、以後 500 歩ごと。512 ビット、10 スレッド。

使い方: python3 run_n8_round_every_cell_to_grid_at_every_step_20261215.py <control | tau0_table | tau5000_bg_seed1 | tau5000_bg_seed2>
出力: runs/n8_round_every_cell_to_grid_at_every_step_20261215/<走行名>/、progress.txt、summary_<引数>.json
"""
import json
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import run_n8_seed_on_every_cell_at_every_step_20261215 as M  # noqa: E402

A = M.A
OUT = A.HERE / "runs" / "n8_round_every_cell_to_grid_at_every_step_20261215"
A.OUT = OUT
STEPS = 40000
SAVE_REL = sorted(set(A.SAVE1) | set(A.SAVE2) | set(range(5000, STEPS + 1, 500)))
GRID = {"1over10000": 10000, "1over640000": 640000, "1over40960000": 40960000}
HEXD = 152
HEAD = ["tau", "k_tri", "E_bitlen", "nz_before_round", "norm_log2_before_round", "nz_after_round", "norm_log2_after_round",
        "c_tri", "c_with_round"]


def read_state(path):
    """見出しの行と、各マスの (i, j, k, 符号つき整数 m, 2 のべき e)（保存値 = m·2^e）、もとの行。"""
    header, cells = [], []
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            if line[0] == "#" or line[0].isalpha():
                header.append(line.rstrip("\n"))
                continue
            p = line.split()
            tok = p[3]
            neg = tok[0] == "-"
            mant, _, e16 = (tok[1:] if neg else tok).partition("@")
            hx = mant[2:]
            m = int(hx, 16)
            cells.append((p[0], p[1], p[2], -m if neg else m, 4 * int(e16) + int(p[4]) - 4 * len(hx), line.rstrip("\n")))
    return header, cells


def round_cell(m, e, D):
    """v = m·2^e を 1/D の整数倍に丸めたときの整数 k（v ≈ k/D）。中間は絶対値の大きいほうへ。"""
    num = abs(m) * D
    if e >= 0:
        k = num << e
    else:
        if num.bit_length() + e < 0:        # |v·D| < 1/2 が確実（2 のべきが非常に小さいマスもここで落ちる）
            return 0
        k = (num + (1 << (-e - 1))) >> (-e)
    return -k if m < 0 else k


def cell_line(i, j, k3, k, D):
    """k/D を 608 ビットの仮数で書く。値 = 0.<hex> × 2^e2。"""
    a = abs(k)
    shift = 4 * HEXD + D.bit_length() - a.bit_length()
    mant = ((a << shift) + D // 2) // D if shift >= 0 else (a + (D << (-shift)) // 2) // (D << (-shift))
    e2 = 4 * HEXD - shift
    while mant.bit_length() > 4 * HEXD:
        mant = (mant + 1) >> 1
        e2 += 1
    return f"{i} {j} {k3} {'-' if k < 0 else ''}0.{mant:0{HEXD}x}@0 {e2}"


def rewrite(path, D):
    """状態ファイルを丸めて書き直す。D が None なら同じ値をそのまま書き直す（対照）。残ったマスの数を返す。"""
    header, cells = read_state(path)
    lines = []
    for (i, j, k3, m, e, raw) in cells:
        if D is None:
            lines.append(raw)
            continue
        k = round_cell(m, e, D)
        if k != 0:
            lines.append(cell_line(i, j, k3, k, D))
    header = [f"NZ {len(lines)}" if h.startswith("NZ ") else h for h in header]
    with open(path, "w", encoding="ascii") as f:
        f.write("\n".join(header + lines) + "\n")
    return len(lines)


def read_two_rows(p):
    return M.read_two_rows(p)


def run(name, src, tau0, D, steps, res):
    d = OUT / name
    if (d / "run_done.json").exists():
        res["runs"].append(json.loads((d / "run_done.json").read_text(encoding="utf-8")))
        A.note(f"{name}: already done, skipped")
        return
    if d.exists():
        shutil.rmtree(d)                       # 途中で止まった自分の出力だけを作り直す
    (d / "states").mkdir(parents=True)
    work = d / "_work"
    cur = d / "_current_state.tri2"
    shutil.copyfile(src, cur)
    shutil.copyfile(src, d / "states" / f"state_tau_{tau0:06d}.tri2")
    save = {tau0 + s for s in SAVE_REL}
    t0 = time.time()
    with open(d / "per_step.tsv", "w", encoding="utf-8") as out:
        out.write("\t".join(HEAD) + "\n")
        pending = None
        for s in range(steps):
            tau = tau0 + s
            if rewrite(cur, D) == 0:
                A.note(f"{name}: every cell rounded to zero at tau={tau}")
                raise SystemExit(f"state vanished for {name} at tau={tau}")
            if work.exists():
                shutil.rmtree(work)
            args = [str(A.ENGINE), "--init-file", str(cur), "--prec", str(A.PREC), "--steps", "1",
                    "--threads", str(A.THREADS), "--save-steps", str(tau + 1), "--out-dir", str(work)]
            p = subprocess.run(args, capture_output=True, text=True)
            if p.returncode != 0:
                (d / "failed_stdout_stderr.txt").write_text(p.stdout + "\n---\n" + p.stderr, encoding="utf-8")
                A.note(f"{name}: rc={p.returncode} at tau={tau}")
                raise SystemExit(f"engine failed for {name} at tau={tau}")
            r0, r1 = read_two_rows(work / "trajectory.tsv")
            assert int(r0["tau"]) == tau and int(r1["tau"]) == tau + 1, (r0, r1)
            na = r0["norm_log2"]
            if pending is None:
                out.write("\t".join([str(tau), "", r0["E_bitlen"], "", "", r0["nz"], na, "", ""]) + "\n")
            else:
                cw = pending["c_tri"] + 2.0 * (float(na) - float(pending["nb"]))
                out.write("\t".join([str(tau), pending["k"], pending["Eb"], pending["nz"], pending["nb"], r0["nz"], na,
                                     repr(pending["c_tri"]), repr(cw)]) + "\n")
            c_tri = 2.0 * (int(r1["k_tri"]) + float(r1["norm_log2"]) - 3.0 * float(na))
            pending = {"k": r1["k_tri"], "Eb": r1["E_bitlen"], "nz": r1["nz"], "nb": r1["norm_log2"], "c_tri": c_tri}
            new = work / "states" / f"state_tau_{tau + 1:06d}.tri2"
            if (tau + 1) in save:
                shutil.copyfile(new, d / "states" / new.name)
            if s == 0:
                shutil.copyfile(work / "run_meta.json", d / "run_meta_first_step.json")
            shutil.move(str(new), str(cur))
        out.write("\t".join([str(tau0 + steps), pending["k"], pending["Eb"], pending["nz"], pending["nb"], "", "",
                             repr(pending["c_tri"]), ""]) + "\n")
    shutil.rmtree(work)
    cur.unlink()
    el = round(time.time() - t0, 1)
    mp = d / "run_meta_first_step.json"
    mp.write_text(mp.read_text(encoding="utf-8").replace(str(A.HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
    meta = {"name": name, "start_state": str(src.relative_to(A.HERE)), "start_sha256": A.sha256(src), "tau_start": tau0,
            "grid_in_stored_unit": None if D is None else f"1/{D}", "steps": steps, "elapsed_sec": el,
            "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
            "per_step_rows": sum(1 for _ in open(d / "per_step.tsv")) - 1}
    (d / "run_done.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    res["runs"].append(meta)
    A.note(f"{name}: done elapsed={el}s")


def check_control(res):
    ref = {}
    with open(M.CONTROL_SRC / "trajectory.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            p = dict(zip(head, ln.rstrip("\n").split("\t")))
            ref[int(p["tau"])] = (p["k_tri"], p["norm_log2"], p["nz"])
    n = same = 0
    first_diff = None
    with open(OUT / "control_rewrite_only" / "per_step.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            p = dict(zip(head, ln.rstrip("\n").split("\t")))
            t = int(p["tau"])
            if t == 0:
                continue
            n += 1
            if (p["k_tri"], p["norm_log2_before_round"], p["nz_before_round"]) == ref[t]:
                same += 1
            elif first_diff is None:
                first_diff = t
    res["control"] = {"compared_steps": n, "identical_steps": same, "first_differing_tau": first_diff,
                      "reference": str((M.CONTROL_SRC / "trajectory.tsv").relative_to(A.HERE))}
    A.note(f"control: {same}/{n} steps identical to the continuous run of 12/14; first difference at tau={first_diff}")


def main():
    which = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": A.sha256(A.ENGINE),
           "prec": A.PREC, "threads": A.THREADS, "steps": STEPS, "which": which, "runs": []}
    A.note(f"start {which}: engine sha256={res['engine_sha256']}")
    if which == "control":
        run("control_rewrite_only", M.CONTROL_SRC / "states" / "state_tau_000000.tri2", 0, None, 5000, res)
        check_control(res)
    else:
        src, tau0 = M.STARTS[which]
        for en, D in GRID.items():
            run(f"{which}__round_all_cells_every_step__grid_{en}", src, tau0, D, STEPS, res)
            (OUT / f"summary_{which}.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / f"summary_{which}.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    A.note(f"{which}: all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
