#!/usr/bin/env python3
"""対照実験（N = 8、実数部だけの 1 本）: 走行系 bitexact_v1_2 で set_1 を走らせ、状態ファイルの SHA-256 を v1_1 の走行と比べる。2026-12-27

走行（この 1 本だけ）:
   走行系   unified_engine_v2/bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula の実行ファイル（作り直さない）
            ソースの SHA-256 が 418137326b42ec13c0863bacd60eae4ec47005dc2a015b669c5c0ffb2263283d でなければ走らせずに止まる。
            実行ファイルの SHA-256 が、走行系のフォルダの sha256.tsv に書いてある値でなければ走らせずに止まる。
   初期値   complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226/init/set_1_real_control_array_1.tri2
            SHA-256 が f4a3c65c7250d6bec412a86fb195f3b2eb056bfa7a5b0b3070e5f4cb5370435e でなければ走らせずに止まる
            （指図の先頭 16 桁 f4a3c65c7250d6be を持つ、v1_1 の走行の 0 歩目と同じ値）。
   引数     --normalize none --prec 576 --steps 1000 --save-steps 0..1000 --threads 2 --init-file <初期値> --out-dir runs/set_1_real_control_array_1
            （v1_1 の走行の command.txt と同じ。走行系の名前だけが違う。種は入れない。ほかの引数は足さない）
起動: start は fork し、子が setsid して端末から切り離れる。子は親が 1（launchd）になるのを待って、PID・親の PID・プロセスグループを
      logs/pid_parent_pgid.txt に書く。走行系が 0 以外で終わったら、その記録を残して止まる（やり直さない。照合もしない）。
照合（走行が終了コード 0 で終わったときだけ。ファイルの SHA-256 を比べるだけで、ほかの分析はしない）:
   v1_1 の走行: run_n8_complex_initial_value_sets_5_sets_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226/runs/set_1_real_control_array_1/
   1 保存された状態ファイル（0〜1,000 歩の 1,001 個）の SHA-256 を取って runs/set_1_real_control_array_1/states_sha256.tsv に書き、
     v1_1 の走行の states_sha256.tsv と、歩ごとに 1 個ずつ比べる。一致した数、最初に違った歩、片方にしか無い歩を記録する。
   2 E_final.txt を、バイト列で比べる。
   原因の解釈や修正はしない。
出力: runs/set_1_real_control_array_1/（走行系の出力一式、command.txt、engine_stdout.txt、engine_stderr.txt、engine_exit_code.txt、states_sha256.tsv）、
      comparison/per_step.tsv（歩ごとの 2 つの SHA-256 と same / different）、comparison/result.txt、logs/、sha256.tsv
      sha256.tsv はこのフォルダのファイルの一覧（状態ファイルそのものは states_sha256.tsv にあるので入れない）。最後に書き、そのあと何も書かない。
書き込む場所はこのフォルダの中だけ。v1_1・v1_2 のフォルダ、初期値のフォルダ、v1_1 の走行のフォルダは読むだけ。ほかのプログラムを読み込まない。
使い方（このフォルダで）: python3 このファイル start"""
import hashlib, os, subprocess, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
SET = "set_1_real_control_array_1"
INIT = F / "complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226" / "init" / f"{SET}.tri2"
INIT_SHA = "f4a3c65c7250d6bec412a86fb195f3b2eb056bfa7a5b0b3070e5f4cb5370435e"
V12 = F / "unified_engine_v2" / "bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula"
NAME = "tri_bitexact_octonion_product_in_the_order_of_the_formula_engine"
EXE = V12 / NAME; SRC = V12 / f"{NAME}.cpp"
SRC_SHA = "418137326b42ec13c0863bacd60eae4ec47005dc2a015b669c5c0ffb2263283d"
OLD_RUN = F / "run_n8_complex_initial_value_sets_5_sets_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226" / "runs" / SET
STEPS = 1000; PREC = 576; THREADS = 2
RUN = HERE / "runs" / SET; LOGS = HERE / "logs"; CMP = HERE / "comparison"
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def check_inputs():
    ok = True
    now = sha(INIT); same = now == INIT_SHA; ok &= same
    say(f"initial value {os.path.relpath(INIT, HERE)}: sha256 {now}; expected {INIT_SHA}: {'same' if same else 'DIFFERENT'}")
    now = sha(SRC); same = now == SRC_SHA; ok &= same
    say(f"engine source {os.path.relpath(SRC, HERE)}: sha256 {now}; expected {SRC_SHA}: {'same' if same else 'DIFFERENT'}")
    listed = {}
    for l in (V12 / "sha256.tsv").read_text().split("\n"):
        t = l.split()
        if len(t) == 2: listed[t[1]] = t[0]
    now = sha(EXE); same = listed.get(NAME) == now; ok &= same
    say(f"engine binary {os.path.relpath(EXE, HERE)}: sha256 {now}; in sha256.tsv of its folder {listed.get(NAME)}: {'same' if same else 'DIFFERENT'}")
    return ok

def run_one():
    if not check_inputs(): say("an input is not the expected file; nothing is run; stopped"); return False
    if RUN.exists(): say(f"the folder {os.path.relpath(RUN, HERE)} exists already; nothing is overwritten; stopped"); return False
    RUN.mkdir(parents=True)
    args = ["--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS),
            "--init-file", os.path.relpath(INIT, HERE), "--out-dir", os.path.relpath(RUN, HERE)]
    (RUN / "command.txt").write_text(os.path.relpath(EXE, HERE) + " " + " ".join(args) + "\n（実行した場所: このプログラムのあるフォルダ）\n")
    say(f"{SET}: started"); t1 = time.time()
    with open(RUN / "engine_stdout.txt", "w") as so, open(RUN / "engine_stderr.txt", "w") as se:
        rc = subprocess.run([str(EXE)] + args, stdout=so, stderr=se, cwd=str(HERE)).returncode
    (RUN / "engine_exit_code.txt").write_text(f"{rc}\n")
    say(f"{SET}: engine ended, exit code {rc}, {time.time() - t1:.1f} s; stderr {(RUN / 'engine_stderr.txt').stat().st_size} bytes")
    if rc != 0: say("exit code is not 0; the record is kept; nothing is run again; no comparison; stopped"); return False
    return True

def compare():
    CMP.mkdir(exist_ok=True); L = []
    def P(*a): s = " ".join(str(x) for x in a); L.append(s); print(s, flush=True)
    P(f"comparison made {time.strftime('%Y-%m-%d %H:%M:%S')}")
    P(f"new run (bitexact_v1_2): {os.path.relpath(RUN, HERE)}")
    P(f"old run (bitexact_v1_1): {os.path.relpath(OLD_RUN, HERE)}")
    files = sorted((RUN / "states").glob("state_tau_*.tri2"))
    new = {p.name: sha(p) for p in files}
    (RUN / "states_sha256.tsv").write_text("".join(f"{new[p.name]}\tstates/{p.name}\n" for p in files))
    old = {}
    for l in (OLD_RUN / "states_sha256.tsv").read_text().split("\n"):
        t = l.split("\t")
        if len(t) == 2: assert t[1].startswith("states/") and t[1][7:] not in old, l; old[t[1][7:]] = t[0]
    P(f"state files of the new run: {len(new)}; lines of states_sha256.tsv of the old run: {len(old)}")
    names = [f"state_tau_{t:06d}.tri2" for t in range(STEPS + 1)]
    extra_new = sorted(set(new) - set(names)); extra_old = sorted(set(old) - set(names))
    P(f"names outside steps 0..{STEPS}: in the new run {len(extra_new)} {extra_new[:5]}; in the old list {len(extra_old)} {extra_old[:5]}")
    same = diff = only_new = only_old = neither = 0; first_diff = None; first_missing = None
    with open(CMP / "per_step.tsv", "w") as f:
        f.write("tau\tsha256_of_the_state_file_bitexact_v1_2\tsha256_of_the_state_file_bitexact_v1_1\tresult\n")
        for t, n in enumerate(names):
            a, b = new.get(n), old.get(n)
            if a is None and b is None: r = "in neither"; neither += 1
            elif a is None: r = "only in the old run"; only_old += 1
            elif b is None: r = "only in the new run"; only_new += 1
            elif a == b: r = "same"; same += 1
            else: r = "different"; diff += 1
            if r == "different" and first_diff is None: first_diff = t
            if r not in ("same", "different") and first_missing is None: first_missing = t
            f.write(f"{t}\t{a}\t{b}\t{r}\n")
    P(f"1 state files, steps 0..{STEPS} ({len(names)} steps): same {same} / {len(names)}; different {diff}; only in the new run {only_new}; only in the old run {only_old}; in neither {neither}")
    P(f"  first step with a different state file: {first_diff if first_diff is not None else 'none'}")
    P(f"  first step with a file missing on one side: {first_missing if first_missing is not None else 'none'}")
    ea = (RUN / "E_final.txt").read_bytes() if (RUN / "E_final.txt").exists() else None
    eb = (OLD_RUN / "E_final.txt").read_bytes() if (OLD_RUN / "E_final.txt").exists() else None
    P(f"2 E_final.txt: new run {'missing' if ea is None else hashlib.sha256(ea).hexdigest()} ({'-' if ea is None else len(ea)} bytes); old run {'missing' if eb is None else hashlib.sha256(eb).hexdigest()} ({'-' if eb is None else len(eb)} bytes): "
      + ("same bytes" if ea is not None and ea == eb else "NOT the same"))
    (CMP / "result.txt").write_text("\n".join(L) + "\n")

def write_list():
    """このフォルダのファイルの一覧（状態ファイルそのものと、この一覧自身は入れない）。最後に書く。"""
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.parent.name != "states" and p.name != "sha256.tsv" and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{sha(p)}\t{os.path.relpath(p, HERE)}\n" for p in files))

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode != "start": print(__doc__); return
    LOGS.mkdir(exist_ok=True)
    if (LOGS / "run_log.txt").exists(): print("logs/run_log.txt exists already; nothing is started"); return
    (LOGS / "start_command.txt").write_text("python3 -B " + Path(__file__).name + " start\n（実行した場所: このプログラムのあるフォルダ）\n")
    child = os.fork()
    if child > 0: print("started; pid of the child that goes on:", child, flush=True); os._exit(0)
    try: os.setsid()
    except OSError as e:
        (LOGS / "setsid_failed.txt").write_text(f"{e}\n"); sys.exit(1)
    log = open(LOGS / "run_log.txt", "w", buffering=1); os.dup2(log.fileno(), 1); os.dup2(log.fileno(), 2); os.close(0)
    for _ in range(100):
        if os.getppid() == 1: break
        time.sleep(0.05)
    (LOGS / "pid_parent_pgid.txt").write_text(f"pid {os.getpid()}\nparent pid {os.getppid()}\nprocess group {os.getpgid(0)}\nsession {os.getsid(0)}\n")
    say(f"pid {os.getpid()}, parent pid {os.getppid()}, process group {os.getpgid(0)}, session {os.getsid(0)}; started {time.strftime('%Y-%m-%d %H:%M:%S')}")
    t0 = time.time(); ok = run_one()
    if ok: compare()
    say(f"finished {time.strftime('%Y-%m-%d %H:%M:%S')}, {time.time() - t0:.1f} s from the start; {'run and comparison done' if ok else 'STOPPED before the end'}; sha256.tsv is written after this line and nothing is written after it")
    sys.stdout.flush(); log.flush(); os.fsync(log.fileno())
    write_list()
main()
