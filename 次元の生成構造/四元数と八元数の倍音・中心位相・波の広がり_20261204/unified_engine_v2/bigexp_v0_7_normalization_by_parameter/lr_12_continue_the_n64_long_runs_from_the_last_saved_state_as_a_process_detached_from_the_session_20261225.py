#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 12：止まった N = 64 の長い走行（lr_6 の 2 本）を、最後に保存された状態から同じ条件で続ける。セッションから切り離したプロセスとして走らせる。2026-12-25
経緯: lr_6 の走行 2 本は 12/25 14:15 に Claude Code の背景実行で始め、16:00 ごろ VSCode のリロードで止まった（種なし 72 歩、種 c14 76 歩まで保存済み）。
続け方: エンジン v0_7 の状態ファイルは持っている桁を全部書く（# MANTISSA_FULL_LIMBS 1。v0_3 で入れた対策）ので、保存済みの状態を --init-file に渡せば、通しで走らせた場合と同じ値で続く。
  条件は lr_6 と同じ：--normalize none、512 ビット、スレッド 5、1,000 歩目まで。保存する歩も同じ決まり（歩の番号は通しの番号）。
  エンジンは出力フォルダの trajectory.tsv などを最初から書き直すので、止まるまでの記録を先に <走行>/part_1_tau_<始め>_to_<終わり>/ に写す。
  状態ファイルは同じ states/ に続けて書かれる。出発の状態は init/ に写して渡す。エンジンは出発の歩の状態を書き直すので、その SHA-256 が元と同じかを確かめて記録する（同じなら、読み込みと書き出しで値が変わっていない）。
切り離し: このプログラム自身が新しいセッション（os.setsid）に入り、端末の切断の合図を無視してからエンジンを起動して終わりを待つ。起動は nohup で行う。プロセス番号は <走行>/resume_pid.txt。
終わったら lr_6 と同じ done.json と states_sha256.tsv を書く（done.json には再開の記録を入れる）。
使い方: nohup python3 <このファイル> <走行> > runs/cross_n64_long_run_20261225/logs/resume_<走行>.txt 2>&1 &
"""
import importlib, json, os, shutil, signal, subprocess, sys, time
L6 = importlib.import_module("lr_6_cross_n64_three_levels_of_left_frame_right_phase_long_run_with_and_without_seed_engine_and_readout_20261225"); PK = L6.PK; OUT = L6.OUT


def complete(p):
    """状態ファイルが最後まで書かれているか（ヘッダの NZ と行数）"""
    nz = None; n = 0
    with open(p, encoding="ascii") as f:
        for l in f:
            if l.startswith("NZ "):
                nz = int(l.split()[1])
            elif l[0].isdigit():
                n += 1
    return nz is not None and n == nz


if __name__ == "__main__":
    name = sys.argv[1]; c = L6.CASES[name]; d = OUT / name; assert not (d / "done.json").exists()
    os.setsid(); signal.signal(signal.SIGHUP, signal.SIG_IGN); (d / "resume_pid.txt").write_text(f"{os.getpid()}\n")
    st = sorted((d / "states").glob("*.tri2")); last = st[-1]
    if not complete(last):
        print("the last state file is not complete; set aside:", last.name, flush=True); last.rename(d / (last.name + ".incomplete")); last = st[-2]; assert complete(last)
    tau0 = int(last.stem.split("_")[-1]); first = int(st[0].stem.split("_")[-1]); part = d / f"part_1_tau_{first:06d}_to_{tau0:06d}"; assert not part.exists(); part.mkdir()
    for f in ("trajectory.tsv", "step_times.tsv", "command.txt", "engine_stdout.txt", "engine_stderr.txt", "divided_summary.tsv"):
        if (d / f).exists():
            shutil.copy2(d / f, part / f)
    init = OUT / "init" / f"{name}__resume_from_tau_{tau0:06d}.tri2"; shutil.copy2(last, init); sha0 = PK.sha(init); steps = c["steps"] - tau0
    cmd = [str(PK.EXE), "--normalize", "none", "--prec", str(c["prec"]), "--steps", str(steps), "--save-steps", ",".join(str(t) for t in L6.save_list(c["steps"]) if t >= tau0), "--threads", str(c["threads"]), "--init-file", str(init), "--out-dir", str(d)]
    (d / "command_resume.txt").write_text(" ".join(x.replace(str(PK.HERE), ".") for x in cmd) + "\n"); print(name, "continuing from tau", tau0, "for", steps, "steps; pid", os.getpid(), "; sha256 of the starting state", sha0, flush=True); t0 = time.time()
    with open(d / "engine_stdout.txt", "w") as so, open(d / "engine_stderr.txt", "w") as se:
        p = subprocess.Popen(cmd, stdout=so, stderr=se); (d / "resume_pid.txt").write_text(f"{os.getpid()}\n{p.pid}\n")
        while p.poll() is None and not (d / "states" / f"state_tau_{tau0 + 1:06d}.tri2").exists():
            time.sleep(5)
        same = PK.sha(last) == sha0; (d / "resume_check.json").write_text(json.dumps(dict(run=name, resumed_from_tau=tau0, sha256_before=sha0, starting_state_rewritten_by_the_engine_has_the_same_sha256=same), indent=1)); print("starting state rewritten by the engine has the same sha256:", same, flush=True)
        r = p.wait()
    st = sorted((d / "states").glob("*.tri2")); (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{q.name}\t{PK.sha(q)}" for q in st) + "\n"); q = json.loads((d / "run_meta.json").read_text()) if (d / "run_meta.json").exists() else {}
    (d / "done.json").write_text(json.dumps(dict(run=name, returncode=r, resumed_from_tau=tau0, wall_sec_of_the_resumed_part=round(time.time() - t0, 1), states=len(st), final_tau=q.get("final_tau"), stopped=q.get("stopped_reason"), threads=c["threads"], init_sha256=PK.sha(OUT / "init" / f"{name}.tri2"), resume_init_sha256=sha0, engine_sha256=PK.sha(PK.EXE.with_suffix(".cpp"))), indent=1))
    print(name, "engine returned", r, "states", len(st), flush=True)
