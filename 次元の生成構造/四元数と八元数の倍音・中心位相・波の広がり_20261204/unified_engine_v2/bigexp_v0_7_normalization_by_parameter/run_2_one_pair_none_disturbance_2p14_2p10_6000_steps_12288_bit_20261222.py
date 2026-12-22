#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ、正規化なし、粒の外の乱れ 2^-14 と 2^-10 を、6,000 歩・12,288 ビットまで伸ばす。2026-12-22
粒・乱れの式・初期値の作り方は run_6_one_pair_…py と同じ（その init を、精度だけ変えて使う）。割り算なし。
位相の誤差は毎歩 3 倍に育つので、6,000 歩で約 9,510 ビットを使う。
後で読むもの: 発展方向の長いうなりの半周期（粒の外・形・板の強さ）と、全体の大きさ R の発散（1 歩の伸び g = |Tri(T)|/|T|³ は、trajectory.tsv の全部の歩から）。
保存: 0..100、10 歩ごとの 2 歩（t, t+1）、最後の 100 歩。
確認: 2,000 歩までの共通の保存歩で、4,096 ビットの走行とマスの集合と値（上位 13 桁）が同じか。
出力: runs/one_pair_none_6000_steps_20261222/none__<乱れ>/、summary.tsv
"""
import hashlib, importlib, json, subprocess
import mpmath as mp

R6 = importlib.import_module("run_6_one_pair_with_quaternion_units_none_and_triangle_disturbance_outside_0_2p14_2p10_4096_bit_20261222"); OLD = R6.OUT
OUT = R6.HERE / "runs" / "one_pair_none_6000_steps_20261222"; PREC, STEPS = 12288, 6000


def head(p):
    out = []
    for l in open(p, encoding="ascii"):
        if l[0].isdigit():
            a = l.split(); m, x = a[3].split("@"); out.append((*a[:3], m[:16], x, a[4]))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True); R6.OUT, R6.PREC = OUT, PREC; mp.mp.prec = PREC + 128
    save = sorted(set(range(101)) | {t + d for t in range(100, STEPS, 10) for d in (0, 1)} | set(range(STEPS - 100, STEPS + 1))); R = []
    for nm in ("2p14", "2p10"):
        d = OUT / f"none__{nm}"; f = d / "done.json"
        if not f.exists():
            p = R6.init(nm, R6.DIST[nm]); d.mkdir(exist_ok=True)
            r = subprocess.run([str(R6.EXE), "--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", ",".join(map(str, save)), "--threads", "8", "--init-file", str(p), "--out-dir", str(d)], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-500:]
            q = json.loads((d / "run_meta.json").read_text()); new = {x.name for x in (d / "states").glob("*.tri2")}; com = sorted(new & {x.name for x in (OLD / d.name / "states").glob("*.tri2")})
            same = [head(d / "states" / x) == head(OLD / d.name / "states" / x) for x in com]
            rec = dict(normalize="none", disturbance=nm, N=R6.N, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(new), common_steps_with_4096_bit=len(com), same_first_13_hex_digits=sum(same), sec=q["elapsed_sec"], init_sha256=hashlib.sha256(p.read_bytes()).hexdigest(), engine_sha256=hashlib.sha256(R6.EXE.with_suffix(".cpp").read_bytes()).hexdigest())
            f.write_text(json.dumps(rec, indent=1)); print({k: rec[k] for k in ("disturbance", "final_tau", "stopped", "saved", "common_steps_with_4096_bit", "same_first_13_hex_digits", "sec")}, flush=True)
        R.append(json.loads(f.read_text()))
    (OUT / "summary.tsv").write_text("\t".join(R[0]) + "\n" + "\n".join("\t".join(map(str, r.values())) for r in R) + "\n"); print("ALL DONE", len(R))


if __name__ == "__main__":
    main()
