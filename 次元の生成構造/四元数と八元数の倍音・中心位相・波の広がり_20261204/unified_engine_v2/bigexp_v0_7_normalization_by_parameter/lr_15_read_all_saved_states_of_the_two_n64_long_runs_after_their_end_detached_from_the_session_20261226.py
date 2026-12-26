#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 15：N = 64 の長い走行 2 本（lr_6、正規化なし、1,000 歩まで走り終わったもの）の保存済みの状態を全部読む。セッションから切り離して動かす。2026-12-26
中身は lr_6 の read（rows/ と readout.tsv）と lr_7 の read（rows_s3/ と readout_s3.tsv）を、2 本について順に呼ぶだけ。読出しの定義は変えない。状態は変えない。
読んである歩は lr_6・lr_7 が飛ばすので、途中で止まっても、もう一度起動すれば続きから読む。
使い方: nohup python3 <このファイル> [procs=5] > runs/cross_n64_long_run_20261225/logs/read_all_after_the_end_20261226.txt 2>&1 &
"""
import glob, os, pathlib, signal, subprocess, sys, time
HERE = pathlib.Path(__file__).resolve().parent; LOGS = HERE / "runs" / "cross_n64_long_run_20261225" / "logs"; RUNS = ("BS__n64__none__512bit", "BS__n64__c14__512bit")
if __name__ == "__main__":
    try:
        os.setsid()
    except OSError:
        pass
    signal.signal(signal.SIGHUP, signal.SIG_IGN); procs = next((a for a in sys.argv[1:] if a.startswith("procs=")), "procs=5"); (LOGS / "read_all_after_the_end_20261226_pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), flush=True)
    for prog, extra in ((glob.glob(str(HERE / "lr_6_*.py"))[0], [procs]), (glob.glob(str(HERE / "lr_7_*.py"))[0], [])):
        for run in RUNS:
            t0 = time.time(); r = subprocess.run([sys.executable, prog, "read", run] + extra, cwd=HERE, stdout=sys.stdout, stderr=sys.stderr); print(pathlib.Path(prog).name[:5], run, "returned", r.returncode, f"{time.time() - t0:.0f} s", time.strftime("%H:%M:%S"), flush=True)
    print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
