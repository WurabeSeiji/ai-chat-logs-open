#!/usr/bin/env python3
"""八元数の初期値 4 本（N = 8、板 j を e_j の向きに置いた 2 組のセル (0, 1, 1) の 1 成分に ＋2^−8 を足した初期値ファイル）を走行系 bitexact_v1_2 で走らせ、走行系の出力から報告用の行を写す。2026-12-27

走行（この 4 本だけ。下の順に 1 本ずつ）:
   走行系   unified_engine_v2/bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula の実行ファイル（作り直さない）
            ソースと実行ファイルの SHA-256 が、そのフォルダの sha256.tsv の値と違うか、先頭 8 桁が指図の 41813732・3050e9fc と違えば、
            1 本も走らせずに止まる。
   初期値   octonion_initial_value_sets_n8_plate_j_along_e_j_with_a_seed_of_2_to_the_minus_8_in_one_cell_of_plate_1_real_part_or_part_1_4_files_initial_values_only_20261227/init/
              1 set_1_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1.tri2     bfd9395da563575e
              2 set_1_seed_part_1_plus_2_to_the_minus_8_in_cell_0_1_1.tri2     547dae42ea894977
              3 set_2_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1.tri2     018516d565241319
              4 set_2_seed_part_1_plus_2_to_the_minus_8_in_cell_0_1_1.tri2     54d633698195adfa
            どれかの SHA-256 の先頭 16 桁が指図の値（右の列）と違えば、1 本も走らせずに止まる。
            （初期値のフォルダの sha256.tsv の値も記録に並べて書く。）
   引数     --normalize none --prec 576 --steps 1000 --save-steps 0..1000 --threads 2 --init-file <初期値> --out-dir runs/<名前>
            （種は入れない。ほかの引数は足さない）
起動: start は fork し、子が setsid して端末から切り離れる。子は親が 1（launchd）になるのを待って、PID・親の PID・プロセスグループを
      logs/pid_parent_pgid.txt に書く。
      走行系が 0 以外で終わったら、その記録を残して止まる（やり直さない。残りも走らせない）。
走行ごとに残すもの: command.txt、engine_stdout.txt、engine_stderr.txt、engine_exit_code.txt、start_and_end_time.txt、
      states_sha256.tsv（保存された状態ファイルの SHA-256 の一覧）
報告用の写し（report/report.txt。走行系の出力の行をそのまま写すだけで、分析や解釈はしない）:
      走った走行ごとに、開始・終了の時刻、終了コード、標準エラー出力のバイト数、保存された状態ファイルの数、
      imaginary_part.tsv の見出し・最初の行・最後の行、trajectory.tsv の最初の 10 行（見出しを含む）と最後の行。
      走行系が 0 以外で終わった走行についても、残っている出力から同じ項目を写す。
出力: runs/<名前>/、report/report.txt、logs/、sha256.tsv
      sha256.tsv はこのフォルダのファイルの一覧（状態ファイルそのものは states_sha256.tsv にあるので入れない）。最後に書き、そのあと何も書かない。
書き込む場所はこのフォルダの中だけ。走行系のフォルダと初期値のフォルダは読むだけ。ほかのプログラムを読み込まない。
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, os, subprocess, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
SUB = F / "octonion_initial_value_sets_n8_plate_j_along_e_j_with_a_seed_of_2_to_the_minus_8_in_one_cell_of_plate_1_real_part_or_part_1_4_files_initial_values_only_20261227"
SETS = [("set_1_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1", "bfd9395da563575e"), ("set_1_seed_part_1_plus_2_to_the_minus_8_in_cell_0_1_1", "547dae42ea894977"),
        ("set_2_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1", "018516d565241319"), ("set_2_seed_part_1_plus_2_to_the_minus_8_in_cell_0_1_1", "54d633698195adfa")]
V12 = F / "unified_engine_v2" / "bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula"
NAME = "tri_bitexact_octonion_product_in_the_order_of_the_formula_engine"
EXE = V12 / NAME; SRC = V12 / f"{NAME}.cpp"
SRC_HEAD = "41813732"; EXE_HEAD = "3050e9fc"
STEPS = 1000; PREC = 576; THREADS = 2
RUNS = HERE / "runs"; LOGS = HERE / "logs"; REP = HERE / "report"
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)
now = lambda: time.strftime("%Y-%m-%d %H:%M:%S")

def listed_in(folder):
    d = {}
    for l in (folder / "sha256.tsv").read_text().split("\n"):
        t = l.split()
        if len(t) == 2: d[t[1]] = t[0]
    return d

def check_inputs():
    ok = True; lst = listed_in(SUB)
    for n, (s, head) in enumerate(SETS, 1):
        key = f"init/{s}.tri2"; v = sha(SUB / key); same = v[:16] == head; ok &= same
        say(f"initial value {n} {os.path.relpath(SUB / key, HERE)}: sha256 {v}; first 16 digits in the instruction {head}: {'same' if same else 'DIFFERENT'}; in sha256.tsv of its folder {lst.get(key)}: {'same' if lst.get(key) == v else 'DIFFERENT'}")
        ok &= lst.get(key) == v
    l12 = listed_in(V12)
    for what, p, head, key in (("engine source", SRC, SRC_HEAD, f"{NAME}.cpp"), ("engine binary", EXE, EXE_HEAD, NAME)):
        v = sha(p); same = v[:8] == head and l12.get(key) == v; ok &= same
        say(f"{what} {os.path.relpath(p, HERE)}: sha256 {v}; first 8 digits in the instruction {head}; in sha256.tsv of its folder {l12.get(key)}: {'same' if same else 'DIFFERENT'}")
    return ok

def run_all():
    t0 = time.time()
    if not check_inputs(): say("an input is not the expected file; nothing is run; stopped"); return False
    if RUNS.exists(): say("the folder runs exists already; nothing is overwritten; stopped"); return False
    RUNS.mkdir()
    for n, (s, _) in enumerate(SETS, 1):
        d = RUNS / s; d.mkdir()
        args = ["--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS),
                "--init-file", os.path.relpath(SUB / "init" / f"{s}.tri2", HERE), "--out-dir", os.path.relpath(d, HERE)]
        (d / "command.txt").write_text(os.path.relpath(EXE, HERE) + " " + " ".join(args) + "\n（実行した場所: このプログラムのあるフォルダ）\n")
        st = now(); say(f"{n} {s}: started"); t1 = time.time()
        with open(d / "engine_stdout.txt", "w") as so, open(d / "engine_stderr.txt", "w") as se:
            rc = subprocess.run([str(EXE)] + args, stdout=so, stderr=se, cwd=str(HERE)).returncode
        en = now()
        (d / "engine_exit_code.txt").write_text(f"{rc}\n")
        (d / "start_and_end_time.txt").write_text(f"started {st}\nended {en}\nseconds {time.time() - t1:.1f}\n")
        say(f"{n} {s}: engine ended, exit code {rc}, {time.time() - t1:.1f} s; stderr {(d / 'engine_stderr.txt').stat().st_size} bytes")
        files = sorted((d / "states").glob("state_tau_*.tri2")) if (d / "states").exists() else []
        (d / "states_sha256.tsv").write_text("".join(f"{sha(p)}\tstates/{p.name}\n" for p in files))
        say(f"{n} {s}: states_sha256.tsv written, {len(files)} state files")
        if rc != 0: say(f"{n} {s}: exit code is not 0; the record is kept; nothing is run again; the remaining files are not run; stopped"); return False
    say(f"all 4 runs ended, {time.time() - t0:.1f} s from the start"); return True

def report():
    REP.mkdir(exist_ok=True); L = []
    def P(*a): s = " ".join(str(x) for x in a); L.append(s); print(s, flush=True)
    P(f"report made {now()} (lines of the outputs of the engine copied as they are; no analysis)")
    for n, (s, _) in enumerate(SETS, 1):
        d = RUNS / s; P(f"== {n} {s} ==")
        if not d.exists(): P("   not run"); continue
        for l in (d / "start_and_end_time.txt").read_text().rstrip("\n").split("\n"): P(f"   {l}")
        P(f"   engine exit code: {(d / 'engine_exit_code.txt').read_text().strip()}")
        P(f"   stderr: {(d / 'engine_stderr.txt').stat().st_size} bytes; stdout: {(d / 'engine_stdout.txt').read_text().rstrip()!r}")
        P(f"   state files saved: {len(list((d / 'states').glob('state_tau_*.tri2'))) if (d / 'states').exists() else 0}; lines of states_sha256.tsv: {len((d / 'states_sha256.tsv').read_text().splitlines())}")
        for name, k in (("imaginary_part.tsv", 2), ("trajectory.tsv", 10)):
            p = d / name
            if not p.exists(): P(f"   {name}: missing"); continue
            rows = p.read_text().rstrip("\n").split("\n")
            P(f"   {name}: {len(rows)} lines (the heading included); first {min(k, len(rows))} lines and the last line:")
            for r in rows[:k]: P(f"      {r}")
            P(f"      (last) {rows[-1]}")
    (REP / "report.txt").write_text("\n".join(L) + "\n")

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
    say(f"pid {os.getpid()}, parent pid {os.getppid()}, process group {os.getpgid(0)}, session {os.getsid(0)}; started {now()}")
    t0 = time.time(); ok = run_all()
    if RUNS.exists(): report()
    say(f"finished {now()}, {time.time() - t0:.1f} s from the start; {'4 runs and report done' if ok else 'STOPPED before the end'}; sha256.tsv is written after this line and nothing is written after it")
    sys.stdout.flush(); log.flush(); os.fsync(log.fileno())
    write_list()
main()
