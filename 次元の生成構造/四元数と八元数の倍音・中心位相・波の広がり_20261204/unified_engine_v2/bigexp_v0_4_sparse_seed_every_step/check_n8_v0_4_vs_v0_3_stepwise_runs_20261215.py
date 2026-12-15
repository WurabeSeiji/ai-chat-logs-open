#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""対照：エンジン v0_4（毎歩・全マスに種を足す処理をエンジンの中に入れた版）が、v0_3 の走行と同じ結果を出すか。N = 8。2026-12-15

木原さんの指示（12/15）:
  「まず走行系のプログラムを修正して引数でシードの入れ方選べるようにして引数で渡さなくても良いようにした走行系を作って
    N8 で対照実験してから N64 を実行してはどうですか？」
v0_4 の変更点: --seed-all-every-step <ε>、--seed-all-sign <plus|minus|alternating>、--seed-all-origin <τ>。
  Tri の計算部分は v0_3 のまま（差分は diff_v0_3_to_v0_4.txt）。

比べる相手（どれも v0_3 で今日までに走らせて保存してあるもの。走らせ直さない）:
  A. 引数なし（種を入れない）: 12/14 の N = 8 種 1 の連続走行（5000 歩）。τ = 0 の状態から v0_4 で 5000 歩走らせ、
     軌跡の k_tri・E_bitlen・nz・norm_log2 を文字列で比べ、保存した状態ファイルをバイト単位で比べる。
  B. 毎歩 ＋ε: v0_3 を 1 歩ずつ起動し直した走行（s = 0〜5000 と、その延長 s = 5000〜40000）。
  C. 毎歩 −ε、＋ε と −ε の交互: v0_3 を 1 歩ずつ起動し直した走行（s = 0〜40000）。
  B・C は 出発点 3（τ = 0 の表、種 1・種 2 の τ = 5000 の 8 個の状態）× ε 3（1/10000, 1/640000, 1/40960000）。合計 27 本。
比べる量（毎歩。文字列の完全一致）:
  種を足す前: k_tri、E_bitlen、nz、norm_log2（v0_4 の trajectory.tsv と、v0_3 側の per_step.tsv）
  種を足した後: nz、norm_log2（v0_4 の seed_every_step.tsv と、v0_3 側の per_step.tsv）
  保存した状態ファイル（種を足す前の状態）: バイト単位で同じか（v0_3 側が保存してある全ての歩）
判定: 全部の走行で全歩・全状態ファイルが一致したときだけ summary.json の all_identical を true にする。
  1 つでも違えば false にし、最初に違った歩を書く。N = 64 の走行スクリプトは all_identical が true のときだけ動く。

使い方:
  （先に）make            … このフォルダで v0_4 をビルドする
  python3 check_n8_v0_4_vs_v0_3_stepwise_runs_20261215.py [歩数=40000] [同時に走らせる数=6] [符号=plus,minus,alternating]
  符号をカンマ区切りで絞れる（例: plus,alternating）。比べた符号は summary.json の signs に残る。
出力: runs/check_n8_v0_4_vs_v0_3_stepwise_runs_20261215/<走行名>/、progress.txt、summary.json、summary.txt
  （states/ は Git に入れない。比べ終わった状態ファイルはそのまま残す）
"""
import concurrent.futures
import filecmp
import hashlib
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
V03 = HERE.parent / "bigexp_v0_3_sparse_fullsave"
ENGINE = HERE / "tri_bigexp_sparse_seed_every_step_engine"
OUT = HERE / "runs" / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215"
PREC = 512
THREADS = 10

SAVE1 = ([0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 85, 90, 95] + list(range(100, 201, 10))
         + [225, 250, 275, 300, 325, 350, 375, 400])
SAVE2 = [400] + list(range(450, 1001, 50)) + list(range(1250, 5001, 250))
R14S = V03 / "runs" / "n8_n64_same_form_series_tau5000_20261214"
R14N = V03 / "runs" / "n8_n64_no_seed_tau5000_20261214"
STARTS = {
    "tau0_table": (R14N / "n8_no_seed" / "states" / "state_tau_000000.tri2", 0),
    "tau5000_bg_seed1": (R14S / "n8_form_of_n64_eps_1over10000" / "states" / "state_tau_005000.tri2", 5000),
    "tau5000_bg_seed2": (R14S / "n8_form_of_n512_eps_1over640000" / "states" / "state_tau_005000.tri2", 5000),
}
EPS = {"1over10000": "1/10000", "1over640000": "1/640000", "1over40960000": "1/40960000"}
REF_PLUS_1 = V03 / "runs" / "n8_seed_on_every_cell_at_every_step_20261215"
REF_PLUS_2 = V03 / "runs" / "n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215"
REF_SIGN = V03 / "runs" / "n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215"
CONTROL_A = R14S / "n8_form_of_n64_eps_1over10000"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def read_tsv(p):
    with open(p, encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in f if ln.strip()]


def engine(name, args):
    d = OUT / name
    if d.exists():
        raise SystemExit(f"{d} already exists. Move it away before running the check again.")
    d.mkdir(parents=True)
    full = [str(ENGINE)] + args + ["--prec", str(PREC), "--threads", str(THREADS), "--out-dir", str(d)]
    (d / "run_args.json").write_text(json.dumps([a.replace(str(HERE.parent), "<unified_engine_v2>") for a in full],
                                                ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
        rc = subprocess.run(full, stdout=so, stderr=se).returncode
    mp = d / "run_meta.json"
    if mp.exists():
        mp.write_text(mp.read_text(encoding="utf-8").replace(str(HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
    return d, rc, round(time.time() - t0, 1)


def compare_states(d, ref_dirs, taus):
    """v0_3 側に保存がある歩について、状態ファイルをバイト単位で比べる。"""
    n = same = 0
    first = None
    for tau in sorted(taus):
        fn = f"state_tau_{tau:06d}.tri2"
        refs = [r / "states" / fn for r in ref_dirs if (r / "states" / fn).exists()]
        if not refs:
            continue
        mine = d / "states" / fn
        n += 1
        if mine.exists() and all(filecmp.cmp(mine, r, shallow=False) for r in refs):
            same += 1
        elif first is None:
            first = tau
    return {"state_files_compared": n, "state_files_identical": same, "first_differing_state_tau": first}


def run_A(steps):
    name = "A_no_option__from_tau0_of_n8_seed1_run_of_1214"
    steps = min(steps, 5000)
    save = [t for t in sorted(set(SAVE1) | set(SAVE2)) if t <= steps]
    d, rc, el = engine(name, ["--init-file", str(CONTROL_A / "states" / "state_tau_000000.tri2"), "--steps", str(steps),
                              "--save-steps", ",".join(map(str, save))])
    res = {"name": name, "rc": rc, "elapsed_sec": el, "steps": steps}
    if rc != 0:
        return res
    mine = {int(r["tau"]): r for r in read_tsv(d / "trajectory.tsv")}
    ref = {int(r["tau"]): r for r in read_tsv(CONTROL_A / "trajectory.tsv")}
    n = same = 0
    first = None
    for tau in range(1, steps + 1):
        n += 1
        if all(mine[tau][k] == ref[tau][k] for k in ("k_tri", "E_bitlen", "nz", "norm_log2")):
            same += 1
        elif first is None:
            first = tau
    res.update({"steps_compared": n, "steps_identical_before_seed": same, "first_differing_tau_before_seed": first,
                "steps_identical_after_seed": None, "first_differing_tau_after_seed": None})
    res.update(compare_states(d, [CONTROL_A], save))
    res["identical"] = (same == n and res["state_files_identical"] == res["state_files_compared"]
                        and res["state_files_compared"] > 0)
    return res


def run_BC(sign, sn, en, steps):
    src, tau0 = STARTS[sn]
    name = f"{sign}__{sn}__eps_{en}"
    save_rel = sorted(set(SAVE1) | set(SAVE2) | set(range(5000, 40001, 500)))
    save = [tau0 + s for s in save_rel if s <= steps]
    d, rc, el = engine(name, ["--init-file", str(src), "--seed-all-every-step", EPS[en], "--seed-all-sign", sign,
                              "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    res = {"name": name, "rc": rc, "elapsed_sec": el, "steps": steps}
    if rc != 0:
        return res
    if sign == "plus":
        rn = f"{sn}__all512_every_step__eps_{en}"
        ref_dirs = [REF_PLUS_1 / rn, REF_PLUS_2 / rn]
    else:
        sg = "minus" if sign == "minus" else "alternating_plus_first"
        ref_dirs = [REF_SIGN / f"{sn}__all512_every_step__{sg}__eps_{en}"]
    before, after = {}, {}
    for rd in ref_dirs:
        for r in read_tsv(rd / "per_step.tsv"):
            tau = int(r["tau"])
            if r["norm_log2_before_seed"]:
                before[tau] = (r["k_tri"], r["E_bitlen"], r["nz_before_seed"], r["norm_log2_before_seed"])
            if r["norm_log2_after_seed"]:
                after[tau] = (r["nz_after_seed"], r["norm_log2_after_seed"])
    mine_b = {int(r["tau"]): (r["k_tri"], r["E_bitlen"], r["nz"], r["norm_log2"]) for r in read_tsv(d / "trajectory.tsv")}
    mine_a = {int(r["tau"]): (r["nz_after_seed"], r["norm_log2_after_seed"]) for r in read_tsv(d / "seed_every_step.tsv")}
    nb = sb = na = sa = 0
    fb = fa = None
    for tau in range(tau0 + 1, tau0 + steps + 1):       # 種を足す前: τ0+1 … τ0+steps
        nb += 1
        if tau in before and mine_b.get(tau) == before[tau]:
            sb += 1
        elif fb is None:
            fb = tau
    for tau in range(tau0, tau0 + steps):               # 種を足した後: τ0 … τ0+steps−1
        na += 1
        if tau in after and mine_a.get(tau) == after[tau]:
            sa += 1
        elif fa is None:
            fa = tau
    res.update({"steps_compared": nb, "steps_identical_before_seed": sb, "first_differing_tau_before_seed": fb,
                "after_seed_steps_compared": na, "steps_identical_after_seed": sa, "first_differing_tau_after_seed": fa})
    res.update(compare_states(d, ref_dirs, [t for t in save if t != tau0]))
    res["identical"] = (sb == nb and sa == na and res["state_files_identical"] == res["state_files_compared"]
                        and res["state_files_compared"] > 0)
    return res


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    signs = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ("plus", "minus", "alternating")
    assert all(g in ("plus", "minus", "alternating") for g in signs), signs
    if not ENGINE.exists():
        raise SystemExit(f"{ENGINE.name} is not built. Run `make` in {HERE.name} first.")
    OUT.mkdir(parents=True, exist_ok=True)
    summ = {"engine": f"{HERE.name}/{ENGINE.name}", "engine_sha256": sha256(ENGINE),
            "source_sha256": sha256(HERE / (ENGINE.name + ".cpp")),
            "v0_3_engine_sha256": sha256(V03 / "tri_bigexp_sparse_fullsave_engine"),
            "prec": PREC, "threads": THREADS, "steps": steps, "signs": list(signs), "runs": []}
    note(f"start: engine sha256={summ['engine_sha256']} steps={steps} workers={workers}")
    jobs = [("A", None)]
    for sign in signs:
        for sn in STARTS:
            for en in EPS:
                jobs.append(("BC", (sign, sn, en)))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_A, steps) if kind == "A" else ex.submit(run_BC, *arg, steps) for kind, arg in jobs]
        for f in futs:
            r = f.result()
            summ["runs"].append(r)
            note(f"{r['name']}: rc={r['rc']} identical={r.get('identical')} "
                 f"before={r.get('steps_identical_before_seed')}/{r.get('steps_compared')} "
                 f"after={r.get('steps_identical_after_seed')}/{r.get('after_seed_steps_compared')} "
                 f"states={r.get('state_files_identical')}/{r.get('state_files_compared')} elapsed={r['elapsed_sec']}s")
            (OUT / "summary.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")
    summ["all_identical"] = bool(summ["runs"]) and all(r.get("identical") is True for r in summ["runs"])
    (OUT / "summary.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")
    lines = [f"v0_4 と v0_3 の走行の比較（N = 8、{PREC} ビット、{steps} 歩）  all_identical = {summ['all_identical']}"]
    for r in summ["runs"]:
        lines.append(f"{r['name']}\tidentical={r.get('identical')}\t種を足す前 {r.get('steps_identical_before_seed')}/{r.get('steps_compared')}"
                     f"（最初の違い {r.get('first_differing_tau_before_seed')}）\t種を足した後 {r.get('steps_identical_after_seed')}/"
                     f"{r.get('after_seed_steps_compared')}（最初の違い {r.get('first_differing_tau_after_seed')}）\t"
                     f"状態ファイル {r.get('state_files_identical')}/{r.get('state_files_compared')}"
                     f"（最初の違い {r.get('first_differing_state_tau')}）")
    (OUT / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    note(f"all done: all_identical={summ['all_identical']}")


if __name__ == "__main__":
    main()
