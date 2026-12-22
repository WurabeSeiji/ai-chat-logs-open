#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""2×2×2 の配列を見つける前の、長く走らせた過去の走行 37 本を、同じ初期値・同じ種・同じ精度・同じ歩数で、三角形ごとの正規化（v0_7 --normalize triangle）で走らせる。2026-12-22
見ること: 正規化なしで縮んだ走行が、三角形ごとの正規化では何が残るか。2×2×2 以外の形が残るか。
37 本の選び方と名前は、v0_6 の run_second_check_37_…py の GROUPS と jobs() と同じ（N = 8・64。N = 512、毎歩の種、減衰つき、複素数は含めない）。
比べる相手（正規化なし）は過去の走行の記録そのもの。走らせ直さない。
確認: 0 歩目の状態（初期値＋種）が、過去の走行の 0 歩目の状態ファイルと同じか。違えば止まる。
  過去のファイルに全桁の注記（MANTISSA_FULL_LIMBS）があればバイト単位。無い古い版（v0_1・v0_2）は書き出す桁が短いので、マスの集合と順番が同じで、値の差が相対で 2^-(精度 − 8) 以下。
保存: 過去と同じ歩と、最後の 6 歩（周期を見るため。歩数は延ばさない）。
出力: runs/past_37_runs_triangle_20261222/<名前>/、summary.tsv
"""
import csv, hashlib, json, pathlib, subprocess
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent; UE = HERE.parent; EXE = HERE / "tri_normalization_by_parameter_engine"
LIST = UE / "bigexp_v0_6_two_systems" / "runs" / "list_past_runs_before_the_2x2x2_was_found_20261222.tsv"; OUT = HERE / "runs" / "past_37_runs_triangle_20261222"
GROUPS = [("n8_100000", "n8_control_bigexp_100000/", None), ("n8_40000", "n8_no_seed_controls_same", None), ("n8_same_form", "n8_n64_same_form_series_tau5000_20261214/n8_", None), ("n8_seed3", "n8_seed3_thin_seed_on_every_cell", None),
          ("n8_g2_break", "5B_g2_break_4000/", None), ("n64_no_seed", "n8_n64_no_seed_tau5000_20261214/n64_no_seed", None), ("n64_same_form", "n8_n64_same_form_series_tau5000_20261214/n64_", None),
          ("n64_one_seed", "n64_bg_generation_states_to_tau5000", None), ("n64_symmetry_breaking", "n64_symmetry_breaking_seeds_20261208/", "512"), ("n64_20000", "n64_long_20000/", None)]
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def value(a):
    m, x = a[3].split("@"); g = -1 if m[0] == "-" else 1; h = m.lstrip("-")[2:]
    return F(g * int(h, 16), 16 ** len(h)) * F(2) ** (4 * int(x) + int(a[4]))


def same_state(new, old, prec):
    """過去の 0 歩目と同じか。返り値は照合のしかた。違えば False"""
    if "MANTISSA_FULL_LIMBS" in old.read_text():
        return "bytes" if sha(new) == sha(old) else False
    A, B = ([l.split() for l in p.read_text().splitlines() if l[0].isdigit() or l[0] == "-"] for p in (new, old))
    if [a[:3] for a in A] != [b[:3] for b in B]:
        return False
    n = sum(a == b for a, b in zip(A, B)); ok = all(a == b or abs(value(a) - value(b)) <= abs(value(b)) * F(1, 2 ** (prec - 8)) for a, b in zip(A, B))
    return f"{n} of {len(A)} cells same text, the rest within 2^-{prec - 8}" if ok else False


def jobs():
    L = list(csv.DictReader(open(LIST, encoding="utf-8"), delimiter="\t")); J = []
    for g, key, prec in GROUPS:
        J += [(g + "__" + pathlib.Path(x["run"]).name, UE / x["run"]) for x in L if key in x["run"] and (prec is None or x["prec"] == prec)]
    assert len(J) == 37 and len({n for n, _ in J}) == 37, len(J); return J


def one(name, old):
    d = OUT / name; f = d / "done.json"
    if f.exists():
        return json.loads(f.read_text())
    m = json.loads((old / "run_meta.json").read_text(encoding="utf-8")); last = m["final_tau"]; assert m["is_pure_tri"] and m["tau_start"] == 0
    past = sorted(int(p.stem[-6:]) for p in (old / "states").glob("state_tau_*.tri2")); save = sorted(set(past) | {0} | set(range(last - 5, last + 1))); d.mkdir(parents=True, exist_ok=True)
    cmd = [str(EXE), "--normalize", "triangle", "--prec", str(m["prec_bits_requested"]), "--steps", str(last), "--save-steps", ",".join(map(str, save)), "--threads", "8", "--out-dir", str(d)]
    if m.get("init_file"):
        i = pathlib.Path(m["init_file"].replace("<unified_engine_v2>", str(UE)))  # 公開用に印に置き換えた場所を戻す
        if not i.exists():
            c = [p for q in (old, old.parent, old.parent.parent) for p in q.rglob(i.name)]; assert c and len({sha(p) for p in c}) == 1, (name, i.name, len(c)); i = c[0]
        cmd += ["--init-file", str(i)]
    else:
        cmd += ["--init", m["init_builtin"]]
    for s in m["seeds"]:
        cmd += ["--seed", f"{s['i']},{s['j']},{s['k']},{s['val']}"]
    r = subprocess.run(cmd, capture_output=True, text=True); assert r.returncode == 0, (name, r.stderr[-400:])
    q = json.loads((d / "run_meta.json").read_text(encoding="utf-8")); z = "states/state_tau_000000.tri2"; same0 = same_state(d / z, old / z, m["prec_bits_requested"]) if (old / z).exists() else None
    assert same0 is not False, (name, "state at step 0 differs from the past run")
    rec = dict(name=name, old_run=str(old.relative_to(UE)), engine_sha256=sha(EXE.with_suffix(".cpp")), N=q["N"], prec=q["prec_bits_requested"], steps=last, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(list((d / "states").glob("*.tri2"))), step_0_same_as_the_past_run=same0, sec=q["elapsed_sec"])
    f.write_text(json.dumps(rec, indent=1), encoding="utf-8"); print(name, {k: rec[k] for k in ("N", "prec", "final_tau", "stopped", "step_0_same_as_the_past_run", "sec")}, flush=True); return rec


def main():
    R = [one(n, o) for n, o in jobs()]; k = [x for x in R[0] if x != "engine_sha256"]
    (OUT / "summary.tsv").write_text("\t".join(k) + "\n" + "\n".join("\t".join(str(r[x]) for x in k) for r in R) + "\n", encoding="utf-8"); print("ALL DONE", len(R))


if __name__ == "__main__":
    main()
