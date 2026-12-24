#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ、塊の中と外に乱れ 2^-14, 2^-12, 2^-11, 2^-10。6,000 歩の全部の状態を保存する。2026-12-24
目的: 乱れの 1 次・2 次の式を、毎歩の状態と厳密に比べるための正本のデータ。前の走行は 10 歩ごとにしか保存しておらず、間の歩を倍精度で埋めていた。それをやめる。
エンジン: tri_normalization_by_parameter_engine（v0_7）。正規化なし、12,288 ビット、8 スレッド。新しい計算の式は無い。
初期値: 前の走行のファイル init_<乱れ>.tri2 をそのまま使う（作り直さない）。SHA-256 が、前の走行の done.json の init_sha256 と同じことを確かめてから走らせる。
前の走行との違い: 保存する歩を 0..6000 の全部にしたことだけ。
確認: (1) エンジンのソースの SHA-256 が前の走行と同じ。(2) 前の走行で保存した 1,361 歩の状態が、すべて SHA-256 で一致する。1 つでも違えば止まる。
出力: runs/one_pair_four_strengths_every_step_20261224/none__<乱れ>/（states/ は Git に入れない。states_sha256.tsv, run_meta.json, done.json を入れる）、summary.tsv、run_log.txt
途中で止まったとき: もう一度実行すると、done.json の無い走行を最初からやり直す。
"""
import datetime, hashlib, importlib, json, platform, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
P = importlib.import_module("run_2_one_pair_none_disturbance_inside_and_outside_2p14_2p10_6000_steps_12288_bit_20261224"); R6, H, ROOT, sha = P.R6, P.H, P.ROOT, P.sha; PREC, STEPS = P.PREC, P.STEPS
OUT = H / "runs/one_pair_four_strengths_every_step_20261224"; A, B = H / "runs/one_pair_inside_and_outside_6000_steps_20261224", H / "runs/one_pair_inside_and_outside_2p12_2p11_6000_steps_20261224"; PAST = {"2p14": A, "2p12": B, "2p11": B, "2p10": A}


def say(s):
    s = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S} {s}"; print(s, flush=True)
    with open(OUT / "run_log.txt", "a", encoding="utf-8") as f:
        f.write(s + "\n")


def main():
    OUT.mkdir(parents=True, exist_ok=True); src = sha(R6.EXE.with_suffix(".cpp")); say(f"start; engine source {src}, engine {sha(R6.EXE)}, macOS {platform.mac_ver()[0]} {platform.machine()}, python {platform.python_version()}"); rows = []
    for nm, past in PAST.items():
        d = OUT / f"none__{nm}"; done = d / "done.json"
        if not done.exists():
            if d.exists():
                raise SystemExit(f"{d.name} exists but is not finished: look at it and move it away before starting again")
            old = json.loads((past / f"none__{nm}/done.json").read_text()); init = past / f"init_{nm}.tri2"; assert sha(init) == old["init_sha256"], "initial file differs"; assert src == old["engine_source_sha256"], "engine source differs"; assert shutil.disk_usage(OUT).free > 40e9, "less than 40 GB free"
            cmd = [str(R6.EXE.relative_to(ROOT)), "--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", ",".join(map(str, range(STEPS + 1))), "--threads", "8", "--init-file", str(init.relative_to(ROOT)), "--out-dir", str(d.relative_to(ROOT))]; say(f"{nm}: run; init {old['init_sha256']}"); r = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT); assert r.returncode == 0, r.stderr[-800:]
            S = sorted((d / "states").glob("*.tri2")); assert len(S) == STEPS + 1, len(S)
            with ThreadPoolExecutor(8) as ex:
                h = dict(zip([s.name for s in S], ex.map(sha, S)))
            (d / "states_sha256.tsv").write_text("file\tsha256\n" + "".join(f"{k}\t{v}\n" for k, v in h.items())); L = [l.split("\t") for l in (past / f"none__{nm}/states_sha256.tsv").read_text().splitlines()[1:]]; bad = [k for k, v in L if h[k] != v]; assert not bad, f"{len(bad)} states differ from the past run: {bad[:3]}"
            q = json.loads((d / "run_meta.json").read_text()); rec = dict(normalize="none", disturbance_inside_and_outside=nm, N=P.N, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(S), same_as_the_past_run=f"{len(L)} of {len(L)}", sec=q["elapsed_sec"], init_file=str(init.relative_to(H)), init_sha256=old["init_sha256"], engine_source_sha256=src); done.write_text(json.dumps(rec, indent=1) + "\n"); say(f"{nm}: finished, {len(S)} states, {len(L)} states of the past run all identical, engine {q['elapsed_sec']:.0f} s")
        rows.append(json.loads(done.read_text()))
    (OUT / "summary.tsv").write_text("\t".join(rows[0]) + "\n" + "\n".join("\t".join(map(str, r.values())) for r in rows) + "\n"); say(f"ALL DONE {len(rows)}")


if __name__ == "__main__":
    main()
