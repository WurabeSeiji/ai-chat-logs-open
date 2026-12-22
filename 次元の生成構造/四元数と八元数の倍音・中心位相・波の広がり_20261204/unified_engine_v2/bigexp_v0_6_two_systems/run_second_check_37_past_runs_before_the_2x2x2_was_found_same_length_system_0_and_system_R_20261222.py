#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""2 番目の確認：2×2×2 の配列を見つける前の、長く走らせた過去の走行 37 本を、同じ初期値・同じ精度・同じ歩数で、系 R（板ごとに正規化）で走らせる。2026-12-22
見ること: 正規化なしで 8 マス（2×2×2）などに縮んだ走行が、正規化ありでは何が残るか。N = 512、毎歩の種、減衰つき、複素数は含めない。
始める条件: 最初の確認（2×2×2 のスカスカとギチギチ、N = 8・64）の判定が 4 本とも「保たれる」。1 本でも違えば、何も走らせずに止まる。
対照: 同じ走行を系 0 でも走らせ、軌跡の全部の行・全部の列が過去の記録と文字列のまま同じかを照合する。違えば止まる。
保存: 過去と同じ歩と、最後の 6 歩（周期を見るため。歩数は延ばさない）。
出力: runs/second_check_past_37_runs_20261222/{system_0,system_R}/<名前>/、summary.tsv
"""
import csv, hashlib, json, pathlib, subprocess, sys, time

HERE = pathlib.Path(__file__).resolve().parent; UE = HERE.parent
FIRST = HERE / "runs" / "first_check_2x2x2_20261222" / "system_R"
OUT = HERE / "runs" / "second_check_past_37_runs_20261222"
ENG = {"system_0": HERE / "system_0_tri_only" / "tri_system_0_engine", "system_R": HERE / "system_R_every_plate_size_1" / "tri_system_R_engine"}
GROUPS = [("n8_100000", "n8_control_bigexp_100000/", None), ("n8_40000", "n8_no_seed_controls_same", None), ("n8_same_form", "n8_n64_same_form_series_tau5000_20261214/n8_", None), ("n8_seed3", "n8_seed3_thin_seed_on_every_cell", None),
          ("n8_g2_break", "5B_g2_break_4000/", None), ("n64_no_seed", "n8_n64_no_seed_tau5000_20261214/n64_no_seed", None), ("n64_same_form", "n8_n64_same_form_series_tau5000_20261214/n64_", None),
          ("n64_one_seed", "n64_bg_generation_states_to_tau5000", None), ("n64_symmetry_breaking", "n64_symmetry_breaking_seeds_20261208/", "512"), ("n64_20000", "n64_long_20000/", None)]
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def jobs():
    L = list(csv.DictReader(open(HERE / "runs" / "list_past_runs_before_the_2x2x2_was_found_20261222.tsv", encoding="utf-8"), delimiter="\t")); J = []
    for g, key, prec in GROUPS:
        J += [(g + "__" + pathlib.Path(x["run"]).name, UE / x["run"]) for x in L if key in x["run"] and (prec is None or x["prec"] == prec)]
    assert len(J) == 37 and len({n for n, _ in J}) == 37, len(J); return J


def wait():
    need = ["sparse_n8", "packed_n8", "sparse_n64", "packed_n64"]
    while not all((FIRST / n / "verdict.json").exists() for n in need):
        time.sleep(20)
    v = {n: json.loads((FIRST / n / "verdict.json").read_text())["kept"] for n in need}; print("first check:", v, flush=True)
    if not all(v.values()):
        sys.exit("the 2x2x2 states are not all kept in system R: nothing is run")


def one(name, old, sysn):
    d = OUT / sysn / name
    if (d / "done.json").exists():
        return
    m = json.loads((old / "run_meta.json").read_text(encoding="utf-8")); last = m["final_tau"]; assert m["is_pure_tri"] and m["tau_start"] == 0
    save = sorted({int(p.stem[-6:]) for p in (old / "states").glob("state_tau_*.tri2")} | set(range(last - 5, last + 1)))
    d.mkdir(parents=True, exist_ok=True)
    cmd = [str(ENG[sysn]), "--prec", str(m["prec_bits_requested"]), "--steps", str(last), "--save-steps", ",".join(map(str, save)), "--threads", "8", "--out-dir", str(d)]
    if m.get("init_file"):
        f = pathlib.Path(m["init_file"])
        if not f.exists():
            c = [p for q in (old, old.parent, old.parent.parent) for p in q.rglob(f.name)]; assert c and len({sha(p) for p in c}) == 1, (name, f.name, len(c)); f = c[0]
        cmd += ["--init-file", str(f)]
    else:
        cmd += ["--init", m["init_builtin"]]
    for s in m["seeds"]:
        cmd += ["--seed", f"{s['i']},{s['j']},{s['k']},{s['val']}"]
    if sysn == "system_R":
        cmd.append("--set-plates-to-1-at-start")
    r = subprocess.run(cmd, capture_output=True, text=True); assert r.returncode == 0, (name, sysn, r.stderr[-400:])
    q = json.loads((d / "run_meta.json").read_text(encoding="utf-8")); rec = dict(old_run=str(old.relative_to(UE)), engine_sha256=sha(ENG[sysn].with_suffix(".cpp")), N=q["N"], prec=q["prec_bits_requested"], final_tau=q["final_tau"], stopped=q["stopped_reason"], sec=q["elapsed_sec"])
    if sysn == "system_0":
        a, b = ((x / "trajectory.tsv").read_text().splitlines() for x in (d, old)); rec["rows"], rec["rows_same"] = len(a), sum(x == y for x, y in zip(a, b))
        assert len(a) == len(b) == rec["rows_same"], (name, "system 0 differs from the past run", rec)
        t = set(range(last - 5, last + 1))
        for p in (d / "states").glob("*.tri2"):
            if int(p.stem[-6:]) not in t:
                p.unlink()
    (d / "done.json").write_text(json.dumps(rec, indent=1), encoding="utf-8"); print(sysn, name, {k: rec[k] for k in ("N", "prec", "final_tau", "sec") if k in rec}, rec.get("rows_same", ""), flush=True)


def main():
    J = jobs(); wait()
    for name, old in J:
        for s in ("system_0", "system_R"):
            one(name, old, s)
    print("ALL DONE", flush=True)


main()
