#!/usr/bin/env python3
"""対照実験（N = 8、複素数の 6 本）: 走行系 bitexact_v1_2 で 6 個の初期値を走らせ、状態ファイルの SHA-256 を v1_1 の走行と比べる。2026-12-27

走行（この 6 本だけ。下の順に 1 本ずつ）:
   走行系   unified_engine_v2/bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula の実行ファイル（作り直さない）
            ソースの SHA-256 が 418137326b42ec13c0863bacd60eae4ec47005dc2a015b669c5c0ffb2263283d、
            実行ファイルの SHA-256 が 3050e9fcb35145eb79c3feb100f4ef72db36eab8b15edcf6e9665f33bc8472ff
            （指図の先頭 8 桁 41813732・3050e9fc を持つ、走行系のフォルダの sha256.tsv の値）でなければ、1 本も走らせずに止まる。
   初期値   A = complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226/init/
            B = chirp_phase_plates_n8_twisted_shift_c8_equals_i_table_of_s_for_all_c_b_mod_32_and_initial_values_20261226/init/
              1 A set_2_shape_period_1_phase_fixed.tri2                        1a13e232aa97fd60
              2 A set_3_shape_period_2_phase_period_8.tri2                     57855b99eb57b88b
              3 A set_4_cells_of_different_sizes.tri2                          0f9f2aa7148c1a55
              4 A set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration.tri2    60ae4fdd66c684b4
              5 B chirp_c_1_b_3_moving_pattern.tri2                            f1b0bcf1a78f65ae
              6 B chirp_c_1_b_15_control_pattern_does_not_move.tri2            b30c4113ec7ba9d0
            どれかの SHA-256 の先頭 16 桁が指図の値（上の右の列）と違うか、初期値のフォルダの sha256.tsv の値と違えば、1 本も走らせずに止まる。
   引数     --normalize none --prec 576 --steps 1000 --save-steps 0..1000 --threads 2 --init-file <初期値> --out-dir runs/<名前>
            （v1_1 の走行の command.txt と同じ。走行系の名前だけが違う。種は入れない。ほかの引数は足さない）
起動: start は fork し、子が setsid して端末から切り離れる。子は親が 1（launchd）になるのを待って、PID・親の PID・プロセスグループを
      logs/pid_parent_pgid.txt に書く。
      走行系が 0 以外で終わったら、その記録を残して止まる（やり直さない。残りも走らせない。照合もしない）。
      「一致しなくても残りは走らせる」は照合の結果についての指図で、照合は 6 本とも走り終えてから行うので、走行の途中では一致を見ない。
照合（6 本とも終了コード 0 で終わったときだけ。ファイルの SHA-256 を比べるだけで、ほかの分析はしない）:
   v1_1 の走行: 1〜4 は run_n8_complex_initial_value_sets_5_sets_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226/runs/<名前>/
                5・6 は run_n8_chirp_phase_plates_2_files_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226/runs/<名前>/
   走行ごとに:
   1 保存された状態ファイル（0〜1,000 歩の 1,001 個）の SHA-256 を取って runs/<名前>/states_sha256.tsv に書き、
     v1_1 の走行の states_sha256.tsv と、歩ごとに 1 個ずつ比べる。一致した数、最初に違った歩、片方にしか無い歩を記録する。
   2 E_final.txt を、バイト列で比べる。
   3 imaginary_part.tsv の最後の行（1,000 歩目。0 でないセルの数と、成分 0〜7 ごとの 0 でないセルの数の 8 列）を結果の表に写す。
   原因の解釈や修正はしない。
出力: runs/<名前>/（走行系の出力一式、command.txt、engine_stdout.txt、engine_stderr.txt、engine_exit_code.txt、states_sha256.tsv）、
      comparison/per_step_<名前>.tsv（歩ごとの 2 つの SHA-256 と same / different）、comparison/result_table.tsv（6 本の表）、
      comparison/result.txt、logs/、sha256.tsv
      sha256.tsv はこのフォルダのファイルの一覧（状態ファイルそのものは states_sha256.tsv にあるので入れない）。最後に書き、そのあと何も書かない。
書き込む場所はこのフォルダの中だけ。v1_1・v1_2 のフォルダ、初期値のフォルダ、v1_1 の走行のフォルダ、実数の 1 本の走行のフォルダは読まないか、読むだけ。
ほかのプログラムを読み込まない。
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, os, subprocess, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
A = F / "complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226"
B = F / "chirp_phase_plates_n8_twisted_shift_c8_equals_i_table_of_s_for_all_c_b_mod_32_and_initial_values_20261226"
OLD_A = F / "run_n8_complex_initial_value_sets_5_sets_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226" / "runs"
OLD_B = F / "run_n8_chirp_phase_plates_2_files_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226" / "runs"
# (名前, 初期値のフォルダ, 指図にある SHA-256 の先頭 16 桁, v1_1 の走行の runs フォルダ)
SETS = [("set_2_shape_period_1_phase_fixed", A, "1a13e232aa97fd60", OLD_A),
        ("set_3_shape_period_2_phase_period_8", A, "57855b99eb57b88b", OLD_A),
        ("set_4_cells_of_different_sizes", A, "0f9f2aa7148c1a55", OLD_A),
        ("set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration", A, "60ae4fdd66c684b4", OLD_A),
        ("chirp_c_1_b_3_moving_pattern", B, "f1b0bcf1a78f65ae", OLD_B),
        ("chirp_c_1_b_15_control_pattern_does_not_move", B, "b30c4113ec7ba9d0", OLD_B)]
V12 = F / "unified_engine_v2" / "bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula"
NAME = "tri_bitexact_octonion_product_in_the_order_of_the_formula_engine"
EXE = V12 / NAME; SRC = V12 / f"{NAME}.cpp"
SRC_SHA = "418137326b42ec13c0863bacd60eae4ec47005dc2a015b669c5c0ffb2263283d"
EXE_SHA = "3050e9fcb35145eb79c3feb100f4ef72db36eab8b15edcf6e9665f33bc8472ff"
STEPS = 1000; PREC = 576; THREADS = 2
RUNS = HERE / "runs"; LOGS = HERE / "logs"; CMP = HERE / "comparison"
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def listed_in(folder):
    d = {}
    for l in (folder / "sha256.tsv").read_text().split("\n"):
        t = l.split()
        if len(t) == 2: d[t[1]] = t[0]
    return d

def check_inputs():
    ok = True
    for n, (s, sub, head, _) in enumerate(SETS, 1):
        key = f"init/{s}.tri2"; now = sha(sub / key); lst = listed_in(sub).get(key); same = now[:16] == head and now == lst; ok &= same
        say(f"initial value {n} {os.path.relpath(sub / key, HERE)}: sha256 {now}; first 16 digits in the instruction {head}; in sha256.tsv of its folder {lst}: {'same' if same else 'DIFFERENT'}")
    now = sha(SRC); same = now == SRC_SHA; ok &= same
    say(f"engine source {os.path.relpath(SRC, HERE)}: sha256 {now}; expected {SRC_SHA}: {'same' if same else 'DIFFERENT'}")
    now = sha(EXE); lst = listed_in(V12).get(NAME); same = now == EXE_SHA and now == lst; ok &= same
    say(f"engine binary {os.path.relpath(EXE, HERE)}: sha256 {now}; expected {EXE_SHA}; in sha256.tsv of its folder {lst}: {'same' if same else 'DIFFERENT'}")
    return ok

def run_all():
    t0 = time.time()
    if not check_inputs(): say("an input is not the expected file; nothing is run; stopped"); return False
    if RUNS.exists(): say("the folder runs exists already; nothing is overwritten; stopped"); return False
    RUNS.mkdir()
    for n, (s, sub, _, _) in enumerate(SETS, 1):
        d = RUNS / s; d.mkdir()
        args = ["--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS),
                "--init-file", os.path.relpath(sub / "init" / f"{s}.tri2", HERE), "--out-dir", os.path.relpath(d, HERE)]
        (d / "command.txt").write_text(os.path.relpath(EXE, HERE) + " " + " ".join(args) + "\n（実行した場所: このプログラムのあるフォルダ）\n")
        say(f"{n} {s}: started"); t1 = time.time()
        with open(d / "engine_stdout.txt", "w") as so, open(d / "engine_stderr.txt", "w") as se:
            rc = subprocess.run([str(EXE)] + args, stdout=so, stderr=se, cwd=str(HERE)).returncode
        (d / "engine_exit_code.txt").write_text(f"{rc}\n")
        say(f"{n} {s}: engine ended, exit code {rc}, {time.time() - t1:.1f} s; stderr {(d / 'engine_stderr.txt').stat().st_size} bytes")
        if rc != 0: say(f"{n} {s}: exit code is not 0; the record is kept; nothing is run again; the remaining files are not run; no comparison; stopped"); return False
    say(f"all 6 runs ended, {time.time() - t0:.1f} s from the start"); return True

def compare():
    CMP.mkdir(exist_ok=True); L = []; T = []
    def P(*a): s = " ".join(str(x) for x in a); L.append(s); print(s, flush=True)
    P(f"comparison made {time.strftime('%Y-%m-%d %H:%M:%S')}")
    names = [f"state_tau_{t:06d}.tri2" for t in range(STEPS + 1)]
    for n, (s, _, _, old_runs) in enumerate(SETS, 1):
        d = RUNS / s; o = old_runs / s; P(f"== {n} {s} ==")
        P(f"   new run (bitexact_v1_2): {os.path.relpath(d, HERE)}"); P(f"   old run (bitexact_v1_1): {os.path.relpath(o, HERE)}")
        files = sorted((d / "states").glob("state_tau_*.tri2"))
        new = {p.name: sha(p) for p in files}
        (d / "states_sha256.tsv").write_text("".join(f"{new[p.name]}\tstates/{p.name}\n" for p in files))
        old = {}
        for l in (o / "states_sha256.tsv").read_text().split("\n"):
            t = l.split("\t")
            if len(t) == 2: assert t[1].startswith("states/") and t[1][7:] not in old, l; old[t[1][7:]] = t[0]
        extra_new = sorted(set(new) - set(names)); extra_old = sorted(set(old) - set(names))
        P(f"   state files of the new run: {len(new)}; lines of states_sha256.tsv of the old run: {len(old)}; names outside steps 0..{STEPS}: in the new run {len(extra_new)} {extra_new[:5]}; in the old list {len(extra_old)} {extra_old[:5]}")
        same = diff = only_new = only_old = neither = 0; first_diff = None; first_missing = None
        with open(CMP / f"per_step_{s}.tsv", "w") as f:
            f.write("tau\tsha256_of_the_state_file_bitexact_v1_2\tsha256_of_the_state_file_bitexact_v1_1\tresult\n")
            for t, nm in enumerate(names):
                a, b = new.get(nm), old.get(nm)
                if a is None and b is None: r = "in neither"; neither += 1
                elif a is None: r = "only in the old run"; only_old += 1
                elif b is None: r = "only in the new run"; only_new += 1
                elif a == b: r = "same"; same += 1
                else: r = "different"; diff += 1
                if r == "different" and first_diff is None: first_diff = t
                if r not in ("same", "different") and first_missing is None: first_missing = t
                f.write(f"{t}\t{a}\t{b}\t{r}\n")
        fd = first_diff if first_diff is not None else "none"; fm = first_missing if first_missing is not None else "none"
        P(f"   1 state files, steps 0..{STEPS} ({len(names)} steps): same {same} / {len(names)}; different {diff}; only in the new run {only_new}; only in the old run {only_old}; in neither {neither}")
        P(f"     first step with a different state file: {fd}; first step with a file missing on one side: {fm}")
        ea = (d / "E_final.txt").read_bytes() if (d / "E_final.txt").exists() else None
        eb = (o / "E_final.txt").read_bytes() if (o / "E_final.txt").exists() else None
        e_same = "same bytes" if ea is not None and ea == eb else "NOT the same"
        P(f"   2 E_final.txt: new run {'missing' if ea is None else hashlib.sha256(ea).hexdigest()} ({'-' if ea is None else len(ea)} bytes); old run {'missing' if eb is None else hashlib.sha256(eb).hexdigest()} ({'-' if eb is None else len(eb)} bytes): {e_same}")
        im = [l.split("\t") for l in (d / "imaginary_part.tsv").read_text().rstrip("\n").split("\n")]
        head, lastrow = im[0], im[-1]
        P(f"   3 imaginary_part.tsv: {len(im) - 1} rows; columns: {head}")
        P(f"     last row: {lastrow}")
        assert len(head) == 10 and len(lastrow) == 10, "imaginary_part.tsv does not have 10 columns"
        T.append([str(n), s, f"{same} / {len(names)}", str(diff), str(fd), str(fm), e_same] + lastrow)
    cols = ["number", "name", "state_files_same", "state_files_different", "first_step_with_a_different_state_file", "first_step_with_a_file_missing_on_one_side", "E_final_txt",
            "last_row_of_imaginary_part_tsv_tau", "cells_not_zero", "part_0_not_zero", "part_1_not_zero", "part_2_not_zero", "part_3_not_zero", "part_4_not_zero", "part_5_not_zero", "part_6_not_zero", "part_7_not_zero"]
    (CMP / "result_table.tsv").write_text("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in T))
    P("== table (the same as comparison/result_table.tsv) =="); P("\t".join(cols))
    for r in T: P("\t".join(r))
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
    t0 = time.time(); ok = run_all()
    if ok: compare()
    say(f"finished {time.strftime('%Y-%m-%d %H:%M:%S')}, {time.time() - t0:.1f} s from the start; {'runs and comparison done' if ok else 'STOPPED before the end'}; sha256.tsv is written after this line and nothing is written after it")
    sys.stdout.flush(); log.flush(); os.fsync(log.fileno())
    write_list()
main()
