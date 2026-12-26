#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 1：N = 8 で、複素数のエンジン v0_8 を実数のエンジン v0_7 と照合する。正規化 5 通り、1,000 歩、512 ビット、全部の歩。2026-12-26
初期値（作り直さない。昨日の lr_10 が作ったファイルそのもの。SHA-256 を記録と照合してから使う）:
  BS__n8__none__512bit.tri2、BS__n8__c14__512bit.tri2（v0_7 の runs/cross_n8_same_conditions_as_n64_20261225/init/）
走行（初期値 2 個 × 正規化 5 通り none・whole・block8・cell・triangle × 次の 3 本。引数は 3 本とも同じ: --prec 512 --steps 1000 --save-steps 0..1000 --threads 2）:
  ref   v0_7 に初期値をそのまま渡す。
  im0   v0_8 に同じ初期値をそのまま渡す（虚部は全部 0）。
  re0   v0_8 に、全マスに i を掛けた初期値を渡す（実部は全部 0）。そのファイルは、初期値の各行「i j k 仮数 指数」を「i j k 0 0 仮数 指数」に書き換えただけで、計算は入らない（init_times_i/）。
照合（全部の歩）:
  A（im0 対 ref）: 状態ファイルの SHA-256 が同じ。trajectory.tsv、divided_summary.tsv、divided_whole.tsv がバイト単位で同じ。imaginary_part.tsv の虚部の数が全部の歩で 0。
  B（re0 対 ref）: 共役なしの 3 つの掛け算なので Tri(iT) = i³ Tri(T) = −i Tri(T)。割る数は a² + b² から作るので同じ。したがって s 歩目の状態は、偶数歩なら i × (ref の状態)、奇数歩なら −i × (ref の状態)。
     確かめること: 状態ファイルの見出し（N、PREC_BITS、TAU、E_DEC、NZ）が同じ、全部の行で実部が「0 0」、虚部の指数が ref と同じ、虚部の仮数が ref の仮数（偶数歩）または符号を反転したもの（奇数歩）と文字単位で同じ。
     trajectory.tsv、divided_summary.tsv、divided_whole.tsv はバイト単位で同じ。imaginary_part.tsv の実部の数が全部の歩で 0。
  C（ref 対 昨日の保存済みの走行）: none は lr_10、triangle は lr_13 の states_sha256.tsv と、0〜1,000 歩の SHA-256 が同じ（v0_7 の今日の走行が昨日と同じであること）。
合わない所があれば、最初に合わなかった歩と項目を書く。合否を自分で丸めない。乱数は使わない。
出力: runs/check_1_n8_against_v0_7_20261226/（走行 30 本、init_times_i/、result.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する）: nohup python3 <このファイル> all > runs/check_1_n8_against_v0_7_20261226/logs/all.txt 2>&1 &
"""
import hashlib, json, os, pathlib, signal, subprocess, sys, time
HERE = pathlib.Path(__file__).resolve().parent; V7 = HERE.parent / "bigexp_v0_7_normalization_by_parameter"; EXE7 = V7 / "tri_normalization_by_parameter_engine"; EXE8 = HERE / "tri_complex_normalization_by_parameter_engine"
SRC = V7 / "runs" / "cross_n8_same_conditions_as_n64_20261225"; OUT = HERE / "runs" / "check_1_n8_against_v0_7_20261226"; INITS = ("BS__n8__none__512bit", "BS__n8__c14__512bit"); MODES = ("none", "whole", "block8", "cell", "triangle"); PREC, STEPS, THREADS = 512, 1000, 2
SAVED = {"none": SRC, "triangle": V7 / "runs" / "cross_n8_triangle_normalization_20261225"}; TSVS = ("trajectory.tsv", "divided_summary.tsv", "divided_whole.tsv")
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE)


def init_times_i(name):
    """全マスに i を掛けた初期値：行を書き換えるだけ"""
    src = SRC / "init" / f"{name}.tri2"; dst = OUT / "init_times_i" / f"{name}__times_i.tri2"; dst.parent.mkdir(parents=True, exist_ok=True); out = []
    for l in src.read_text().splitlines():
        if l.startswith("#") or l[0].isalpha():
            out.append("FORMAT BIGEXP_COMPLEX_HEX" if l.startswith("FORMAT") else l); assert not l.startswith("FORMAT") or l == "FORMAT BIGEXP_HEX"
        else:
            i, j, k, m, e = l.split(); assert m != "0"; out.append(f"{i} {j} {k} 0 0 {m} {e}")
    dst.write_text("\n".join(out) + "\n"); return dst


def run(exe, init, d, mode):
    if not (d / "done.json").exists():
        d.mkdir(parents=True, exist_ok=True); cmd = [str(exe), "--normalize", mode, "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS), "--init-file", str(init), "--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n"); t0 = time.time(); r = subprocess.run(cmd, capture_output=True, text=True)
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:]); assert r.returncode == 0, r.stderr[-800:]
        q = json.loads((d / "run_meta.json").read_text()); st = sorted((d / "states").glob("*.tri2")); assert len(st) == STEPS + 1 and q["final_tau"] == STEPS, (len(st), q["final_tau"], q["stopped_reason"])
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{sha(p)}" for p in st) + "\n"); (d / "done.json").write_text(json.dumps(dict(engine=q["engine"], N=q["N"], normalize=mode, prec=PREC, steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=THREADS, sec=q["elapsed_sec"], wall_sec=time.time() - t0, init=rel(init), init_sha256=sha(init)), indent=1))
    return json.loads((d / "done.json").read_text())


shas = lambda d: dict(l.split("\t") for l in (d / "states_sha256.tsv").read_text().splitlines()[1:])


def first_diff(a, b):
    return next((k for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)), None)


def same_tsvs(d, ref):
    bad = [f for f in TSVS if (ref / f).exists() != (d / f).exists() or ((ref / f).exists() and (ref / f).read_bytes() != (d / f).read_bytes())]; return "same" if not bad else "DIFFERENT: " + ",".join(bad)


def column_all_zero(d, col):
    R = [l.split("\t") for l in (d / "imaginary_part.tsv").read_text().splitlines()]; c = R[0].index(col); bad = [r[0] for r in R[1:] if r[c] != "0"]; return ("all 0" if not bad else f"NOT ZERO first at tau {bad[0]}"), len(R) - 1


def check_times_i(d, ref):
    """re0 の全部の歩を ref と行ごとに照合。最初に合わない所を返す"""
    n_lines = 0
    for t in range(STEPS + 1):
        A = (ref / "states" / f"state_tau_{t:06d}.tri2").read_text().splitlines(); B = (d / "states" / f"state_tau_{t:06d}.tri2").read_text().splitlines()
        if len(A) != len(B):
            return f"DIFFERENT number of lines at tau {t}", n_lines
        for a, b in zip(A, B):
            if a.startswith("#") or a[0].isalpha():
                if not (a == b or (a == "FORMAT BIGEXP_HEX" and b == "FORMAT BIGEXP_COMPLEX_HEX")):
                    return f"DIFFERENT header at tau {t}: {a} / {b}", n_lines
                continue
            i, j, k, m, e = a.split(); x = b.split(); want = m if t % 2 == 0 else (m[1:] if m.startswith("-") else "-" + m); n_lines += 1
            if x != [i, j, k, "0", "0", want, e]:
                return f"DIFFERENT cell at tau {t}: {i} {j} {k}", n_lines
    return "same", n_lines


if __name__ == "__main__":
    assert sys.argv[1] == "all"
    try:
        os.setsid()
    except OSError:
        pass
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "logs" / "pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), flush=True)
    rows = []
    for name in INITS:
        init = SRC / "init" / f"{name}.tri2"; rec = json.loads((SRC / "init" / f"{name}.json").read_text())["sha256"]; assert sha(init) == rec, (name, sha(init), rec); init_i = init_times_i(name)
        for mode in MODES:
            ref, im0, re0 = (OUT / f"{name}__{mode}__{k}" for k in ("ref_v0_7", "im0_v0_8", "re0_v0_8")); q7 = run(EXE7, init, ref, mode); q8 = run(EXE8, init, im0, mode); q9 = run(EXE8, init_i, re0, mode)
            r = dict(init=name, normalize=mode, sec_ref_v0_7=f"{q7['sec']:.1f}", sec_im0_v0_8=f"{q8['sec']:.1f}", sec_re0_v0_8=f"{q9['sec']:.1f}")
            fd = first_diff(shas(ref), shas(im0)); r["A_states_sha256_im0_vs_ref"] = "same (1001 files)" if fd is None else f"DIFFERENT first at {fd}"; r["A_tsv_im0_vs_ref"] = same_tsvs(im0, ref); r["A_imaginary_parts_im0"] = column_all_zero(im0, "cells_with_imaginary_part_not_zero")[0]
            r["B_states_re0_vs_ref"], n = check_times_i(re0, ref); r["B_cells_compared"] = n; r["B_tsv_re0_vs_ref"] = same_tsvs(re0, ref); r["B_real_parts_re0"] = column_all_zero(re0, "cells_with_real_part_not_zero")[0]
            if mode in SAVED:
                old = SAVED[mode] / name; fd = first_diff(shas(ref), shas(old)); r["C_ref_vs_saved_run_of_yesterday"] = "same (1001 files)" if fd is None else f"DIFFERENT first at {fd}"
            else:
                r["C_ref_vs_saved_run_of_yesterday"] = "no saved run"
            rows.append(r); print(" | ".join(f"{k}={v}" for k, v in r.items()), flush=True)
    H = list(rows[0]); (OUT / "result.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n")
    bad = [(r["init"], r["normalize"], k) for r in rows for k, v in r.items() if isinstance(v, str) and ("DIFFERENT" in v or "NOT ZERO" in v)]
    (OUT / "summary.txt").write_text(f"runs: {len(rows)} x 3 (ref v0_7, im0 v0_8, re0 v0_8), N = 8, {PREC} bit, {STEPS} steps, all steps compared\n" + ("every comparison: same\n" if not bad else "NOT the same:\n" + "\n".join(" ".join(b) for b in bad) + "\n"))
    fs = [pathlib.Path(__file__).resolve(), EXE7.with_suffix(".cpp"), EXE8.with_suffix(".cpp"), HERE / "make_the_engine_from_v0_7_20261226.py", OUT / "result.tsv", OUT / "summary.txt"] + sorted((OUT / "init_times_i").glob("*")) + sorted(p for d in OUT.glob("BS__*") for p in d.glob("*") if p.is_file())
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
