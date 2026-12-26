#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""速さの計測 1（bitexact_v1_1、N = 64）：1 歩に何秒かかるかだけを測る。値の照合はしない（照合 1〜3 とは別のプログラム）。2026-12-26
【このプログラムは書いただけで、2026-12-26 の時点では一度も実行していない。実行には木原さんの了解を別に得る。】

初期値（作り直さない。書き換えない）: v0_7 の runs/cross_n64_long_run_20261225/init/ の 2 個。SHA-256 を同じフォルダの json の記録と照合してから使う。
  BS__n64__none__512bit.tri2   0 でないマス 21,952 個（全 262,144 マスの 8.4 %。見出しの NZ と json の cells_not_zero）
  BS__n64__c14__512bit.tri2    0 でないマス 262,144 個（全マス。種 2^-14 を置いたもの）
  どちらも 1 歩目のあとは全マスが 0 でなくなる（v0_7 の走行の step_times.tsv の nz の列）。したがって空のマスを持たない作りは、この 2 個では 2 歩目以降の速さに効かない。
走行: 2 個を 1 本ずつ順番に（同時には走らせない）。
  引数: --normalize none --prec 576 --steps 3 --threads <v0_7 の長い走行の command.txt に書かれた数> --init-file <初期値> --out-dir <走行フォルダ>
  状態ファイルは保存しない（--save-steps・--save-every を付けない）。--prec 576 は、この初期値の仮数が最大 576 ビットあるため（照合 1 と同じ扱い）。
  初期値の仮数が 576 ビットを超えていれば走行系は拒否する。そのときは拒否されたことをそのまま書いて終わる（--prec を自分で変えない）。
読むもの: 走行系が書く step_times.tsv（tau、sec_step、nz）と run_meta.json の elapsed_sec・peak_rss_bytes。
並べて書くもの: v0_7 の長い走行の最初の部分（part_1_…/step_times.tsv）の同じ歩の秒数。
  ただし条件は同じではない: v0_7 は --prec 512、2 本を同時に走らせていた、全部の歩の状態を保存していた。並べるだけで、比を結論として書かない。
1 歩がおよそ何秒かは走らせる前には分からない。v0_7 では 1 歩およそ 80 秒だった。v1_1 が何倍も遅い場合に備え、1 本あたり 3 時間を超えたら、このプログラムが起動した走行系だけを止めて、そのことを書く。
出力: runs/speed_1_n64_20261226/（走行 2 本のフォルダ、result.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する。このプログラムのあるフォルダで打つ）: mkdir -p runs/speed_1_n64_20261226/logs && nohup python3 <このファイル> all > runs/speed_1_n64_20261226/logs/all.txt 2>&1 &
  プログラムは最初に fork する。親は子の PID を表示してすぐ終わり、子が os.setsid() でセッションから離れて続ける（失敗したらログに書いて止まる）。子の PID と起動時の親の PID は logs/pid_and_parent_pid.txt。
"""
import hashlib, json, os, pathlib, signal, subprocess, sys, time

HERE = pathlib.Path(__file__).resolve().parent; EXE = HERE / "tri_bitexact_complex_normalization_by_parameter_engine"
SRC = HERE.parent / "bigexp_v0_7_normalization_by_parameter" / "runs" / "cross_n64_long_run_20261225"; OUT = HERE / "runs" / "speed_1_n64_20261226"
INITS = ("BS__n64__none__512bit", "BS__n64__c14__512bit"); P, STEPS, LIMIT_SEC = 576, 3, 3 * 3600
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE)


def old_record(name):
    """v0_7 の長い走行の最初の部分: (--threads の値, {tau: 秒}, 読んだファイル)"""
    part = sorted((SRC / name).glob("part_1_*"))[0]; a = (part / "command.txt").read_text().split(); threads = int(a[a.index("--threads") + 1])
    rows = [l.split("\t") for l in (part / "step_times.tsv").read_text().splitlines()[1:]]; return threads, {int(r[0]): r[1] for r in rows}, part


def time_tables(d):
    f = d / "step_times.tsv"; return [l.split("\t") for l in f.read_text().splitlines()[1:]] if f.exists() else []


if __name__ == "__main__":
    assert sys.argv[1] == "all"
    (OUT / "logs").mkdir(parents=True, exist_ok=True); child = os.fork()                 # 走行系を起動する前に fork する。親は子の PID を表示してすぐ終わる
    if child > 0:
        print("started; pid of the child that goes on:", child, "; its records:", rel(OUT / "logs" / "pid_and_parent_pid.txt"), flush=True); os._exit(0)
    parent_at_start = os.getppid()
    try:
        os.setsid()
    except OSError as ex:
        print("os.setsid() failed; the process is not detached from the session; stopped without doing anything:", ex, flush=True); sys.exit(1)
    (OUT / "logs" / "pid_and_parent_pid.txt").write_text(f"pid {os.getpid()}\nparent pid at the start {parent_at_start}\n(after the parent has ended, the parent of this process should be 1 = launchd: ps -o pid,ppid -p {os.getpid()})\n")
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "logs" / "pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), "engine source sha256", sha(EXE.with_suffix(".cpp")), flush=True)
    rows, L = [], [f"speed of bitexact_v1_1 at N = 64: --normalize none --prec {P} --steps {STEPS}, no state saved, one run at a time\n"]
    for name in INITS:
        init = SRC / "init" / f"{name}.tri2"; rec = json.loads((SRC / "init" / f"{name}.json").read_text()); assert sha(init) == rec["sha256"], (name, sha(init), rec["sha256"])
        threads, old, part = old_record(name); d = OUT / name; d.mkdir(parents=True, exist_ok=True)
        cmd = [str(EXE), "--normalize", "none", "--prec", str(P), "--steps", str(STEPS), "--threads", str(threads), "--init-file", str(init), "--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n"); t0 = time.time(); note = ""
        with open(d / "engine_stdout.txt", "w") as so, open(d / "engine_stderr.txt", "w") as se:
            p = subprocess.Popen(cmd, stdout=so, stderr=se); (d / "engine_pid.txt").write_text(f"{p.pid}\n")
            try:
                rc = p.wait(timeout=LIMIT_SEC)
            except subprocess.TimeoutExpired:
                p.terminate(); rc = p.wait(); note = f"STOPPED BY THIS PROGRAM AFTER {LIMIT_SEC} s"
        wall = time.time() - t0; T = time_tables(d); meta = json.loads((d / "run_meta.json").read_text()) if (d / "run_meta.json").exists() else {}
        if rc != 0 and not note:
            note = "ENGINE RETURNED " + str(rc) + ": " + (d / "engine_stderr.txt").read_text().strip().replace("\n", " ").replace(str(HERE.parent), "..")[-300:]
        print("run", name, "returned", rc, f"{wall:.1f} s", note, time.strftime("%H:%M:%S"), flush=True)
        L.append(f"{name}: cells not zero at the start {rec['cells_not_zero']} of {rec['cells']}; threads {threads}; returned {rc}; wall {wall:.1f} s; elapsed_sec {meta.get('elapsed_sec', 'not written')}; peak_rss_bytes {meta.get('peak_rss_bytes', 'not written')}; {note}\n")
        for tau in range(1, STEPS + 1):
            new = next((r for r in T if int(r[0]) == tau), None)
            rows.append(dict(init=name, tau=tau, sec_step_bitexact_v1_1_prec_576=new[1] if new else "not reached", cells_not_zero_after_the_step=new[2] if new else "", sec_step_v0_7_prec_512_recorded_20261225=old.get(tau, "not recorded"), threads=threads, file_of_the_v0_7_record=os.path.relpath(part / "step_times.tsv", HERE)))
            L.append(f"   step {tau}: bitexact_v1_1 {rows[-1]['sec_step_bitexact_v1_1_prec_576']} s (cells not zero {rows[-1]['cells_not_zero_after_the_step']}); v0_7 recorded {rows[-1]['sec_step_v0_7_prec_512_recorded_20261225']} s\n")
    L.append("the conditions of the v0_7 record are not the same (--prec 512, two runs at the same time, every state saved): the two columns are shown side by side, no ratio is concluded\n")
    H = list(rows[0]); (OUT / "result.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); (OUT / "summary.txt").write_text("".join(L))
    fs = [pathlib.Path(__file__).resolve(), EXE.with_suffix(".cpp"), HERE / "Makefile", OUT / "result.tsv", OUT / "summary.txt"] + sorted(p for n in INITS for p in (OUT / n).glob("*") if p.is_file())
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
