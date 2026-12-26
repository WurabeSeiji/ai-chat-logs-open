#!/usr/bin/env python3
"""複素数の初期値 5 組（N = 8、全マスの仮数部が 1 ビット）を走行系 bitexact_v1_1 で走らせ、保存された状態ファイルから読み出す。2026-12-26

走行の条件（5 組 × 1 条件 = 5 本。1 本ずつ順に）:
   走行系   unified_engine_v2/bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter の実行ファイル（ソースも実行ファイルも変えない）
   引数     --normalize none --prec 576 --steps 1000 --save-steps 0..1000 --threads 2 --init-file <初期値> --out-dir runs/<組>   （種は入れない）
   初期値   complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226/init/ の 5 個。
            走らせる前に、5 個の SHA-256 が同じフォルダの sha256.tsv と同じことを確かめる。違えば走らせずに止まる。
起動: start は fork し、子が setsid して端末から切り離れる。子は親が 1（launchd）になるのを待って、PID・親の PID・プロセスグループを logs/pid_parent_pgid.txt に書く。
      走行系が 0 以外で終わったら、その記録を残して止まる（やり直さない。残りの組も走らせない）。5 本が終わったら続けて readout を行う。
読出し（readout。保存された状態ファイルと走行系の出力を読むだけ。値の計算はしない）:
   1 走行の終わり方   run_meta.json の stopped_reason と final_tau、走行系の終了コード、エラー出力のバイト数、状態ファイルの数
   2 仮数部の長さ     各歩で、全マスの実部・虚部の仮数の有効ビット数（最上位の 1 から最下位の 1 まで）の最大、有効ビット数が 1 を超える部の数。
                      初めて 1 を超えた歩と、その歩で最大の部を持つ最初のマス（(i, j, k) の昇順）の行
   3 0 でないマスの数  各歩の、0 でないマス・実部が 0 でないマス・虚部が 0 でないマスの数（状態ファイルから数える。走行系の imaginary_part.tsv とも比べる）
   4 状態の繰り返し   状態ファイルの FORMAT の行より後（マスの行だけ。TAU と E_DEC の行は入らない）の SHA-256 を歩ごとに取り、
                      最後の歩と同じになる最小の間隔 p（周期）と、「s 歩目と s + p 歩目が同じ」が最後まで続く最初の歩 t0 を求める。
                      FORMAT の行（BIGEXP_HEX か BIGEXP_COMPLEX_HEX か）も歩ごとに記録する。
   5 指数             各歩の k_tri（trajectory.tsv）と E_DEC（状態ファイルの見出し）
   6 所要時間         step_times.tsv の合計と、起動から終了までの時間
出力: runs/<組>/（走行系の出力一式、command.txt、engine_stdout.txt、engine_stderr.txt、states_sha256.tsv）、
      readout/per_step_<組>.tsv（歩ごとの表）、readout/summary.txt、logs/、sha256.tsv
使い方（このフォルダで）: python3 このファイル start     （切り離して 5 本を走らせ、続けて読み出す）
                          python3 このファイル readout   （読出しだけをやり直す）"""
import hashlib, json, os, subprocess, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
SUB = F / "complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226"
V11 = F / "unified_engine_v2" / "bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter"
EXE = V11 / "tri_bitexact_complex_normalization_by_parameter_engine"; SRC = V11 / "tri_bitexact_complex_normalization_by_parameter_engine.cpp"
SETS = ["set_1_real_control_array_1", "set_2_shape_period_1_phase_fixed", "set_3_shape_period_2_phase_period_8", "set_4_cells_of_different_sizes", "set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration"]
STEPS = 1000; PREC = 576; THREADS = 2
RUNS = HERE / "runs"; LOGS = HERE / "logs"; RD = HERE / "readout"
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def check_inputs():
    listed = {}
    for l in (SUB / "sha256.tsv").read_text().split("\n"):
        t = l.split()
        if len(t) == 2: listed[t[1]] = t[0]
    ok = True
    for s in SETS:
        key = f"init/{s}.tri2"; now = sha(SUB / key); same = listed.get(key) == now; ok &= same
        say(f"initial value {key}: sha256 {now}, in sha256.tsv of its folder {listed.get(key)}: {'same' if same else 'DIFFERENT'}")
    say(f"engine binary sha256 {sha(EXE)}"); say(f"engine source sha256 {sha(SRC)}"); return ok

def run_all():
    t0 = time.time(); RUNS.mkdir(exist_ok=True)
    if not check_inputs(): say("the initial value files are not the files listed in sha256.tsv; nothing is run; stopped"); return False
    for s in SETS:
        d = RUNS / s
        if d.exists(): say(f"{s}: the folder runs/{s} exists already; nothing is overwritten; stopped"); return False
        d.mkdir()
        args = ["--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS),
                "--init-file", os.path.relpath(SUB / "init" / f"{s}.tri2", HERE), "--out-dir", os.path.relpath(d, HERE)]
        (d / "command.txt").write_text(os.path.relpath(EXE, HERE) + " " + " ".join(args) + "\n（実行した場所: このプログラムのあるフォルダ）\n")
        say(f"{s}: started"); t1 = time.time()
        with open(d / "engine_stdout.txt", "w") as so, open(d / "engine_stderr.txt", "w") as se:
            rc = subprocess.run([str(EXE)] + args, stdout=so, stderr=se, cwd=str(HERE)).returncode
        (d / "engine_exit_code.txt").write_text(f"{rc}\n"); say(f"{s}: engine ended, exit code {rc}, {time.time() - t1:.1f} s")
        if rc != 0: say(f"{s}: exit code is not 0; the record is kept; nothing is run again; stopped"); return False
    say(f"all 5 runs ended, {time.time() - t0:.1f} s from the start"); return True

def bits_of(m_tok):
    """仮数の文字 [-]0.<16 進>@0 か 0 → 有効ビット数（最上位の 1 から最下位の 1 まで）。0 は 0 ビット。走行系が書く形以外なら止まる。"""
    if m_tok == "0": return 0
    b = m_tok[1:] if m_tok[0] == "-" else m_tok
    assert b.startswith("0.") and b.endswith("@0"), m_tok
    v = int(b[2:-2], 16); assert v > 0, m_tok
    return v.bit_length() - ((v & -v).bit_length() - 1)

def read_state(p):
    raw = p.read_bytes(); head, sep, body = raw.partition(b"\nFORMAT "); assert sep, p
    fmt_line, _, cells = body.partition(b"\n"); fmt = fmt_line.decode(); H = dict(l.split(" ", 1) for l in head.decode().split("\n") if l and l[0] != "#")
    nz = n_re = n_im = 0; mx = 0; over = 0; first = None
    for l in cells.decode().split("\n"):
        if not l: continue
        t = l.split(" "); assert len(t) == (5 if fmt == "BIGEXP_HEX" else 7), l
        parts = [t[3]] if fmt == "BIGEXP_HEX" else [t[3], t[5]]; b = [bits_of(x) for x in parts]
        nz += 1; n_re += b[0] > 0; n_im += len(b) > 1 and b[1] > 0; over += sum(1 for x in b if x > 1)
        if max(b) > mx: mx = max(b); first = l
    assert int(H["NZ"]) == nz, p
    return dict(tau=int(H["TAU"]), E=H["E_DEC"], fmt=fmt, nz=nz, n_re=n_re, n_im=n_im, max_bits=mx, parts_over_1=over, first_cell_with_max=first, body=hashlib.sha256(cells).hexdigest(), file=hashlib.sha256(raw).hexdigest())

def readout():
    RD.mkdir(exist_ok=True); L = []
    def P(*a): s = " ".join(str(x) for x in a); L.append(s); print(s, flush=True)
    P(f"readout made {time.strftime('%Y-%m-%d %H:%M:%S')}")
    for s in SETS:
        d = RUNS / s; P(f"== {s} ==")
        if not d.exists(): P("   no run folder"); continue
        rc = (d / "engine_exit_code.txt").read_text().strip() if (d / "engine_exit_code.txt").exists() else "not recorded"
        meta = json.loads((d / "run_meta.json").read_text()) if (d / "run_meta.json").exists() else {}
        files = sorted((d / "states").glob("state_tau_*.tri2")); err = (d / "engine_stderr.txt").stat().st_size
        P(f"   1 end of the run: engine exit code {rc}; stopped_reason {meta.get('stopped_reason')}; final_tau {meta.get('final_tau')}; steps_requested {meta.get('steps_requested')}; stderr {err} bytes; state files {len(files)}")
        if not files: continue
        S = [read_state(p) for p in files]; assert [x["tau"] for x in S] == list(range(len(S))), "state files are not steps 0, 1, 2, ..."
        (d / "states_sha256.tsv").write_text("".join(f"{x['file']}\tstates/{p.name}\n" for x, p in zip(S, files)))
        traj = [l.split("\t") for l in (d / "trajectory.tsv").read_text().rstrip("\n").split("\n")]; ktri = {int(r[0]): r[1] for r in traj[1:]}
        imt = [l.split("\t") for l in (d / "imaginary_part.tsv").read_text().rstrip("\n").split("\n")][1:]; imd = {int(r[0]): r[1:] for r in imt}
        times = [l.split("\t") for l in (d / "step_times.tsv").read_text().rstrip("\n").split("\n")][1:]
        with open(RD / f"per_step_{s}.tsv", "w") as f:
            f.write("tau\tFORMAT\tmax_significant_bits_of_a_mantissa\tparts_with_more_than_1_bit\tcells_not_zero\treal_part_not_zero\timaginary_part_not_zero\tk_tri\tE_DEC\tsha256_of_the_cell_lines\n")
            for x in S: f.write(f"{x['tau']}\t{x['fmt']}\t{x['max_bits']}\t{x['parts_over_1']}\t{x['nz']}\t{x['n_re']}\t{x['n_im']}\t{ktri.get(x['tau'], '')}\t{x['E']}\t{x['body']}\n")
        last = len(S) - 1
        # 2
        mb = [x["max_bits"] for x in S]; inc = next((x for x in S if x["max_bits"] > 1), None)
        P(f"   2 mantissa: largest number of significant bits over all steps {max(mb)}; steps where it is 1: {sum(1 for v in mb if v == 1)} of {len(S)}; values met (bits: steps): " + ", ".join(f"{v}: {mb.count(v)}" for v in sorted(set(mb))))
        if inc is None: P("     no step with more than 1 significant bit")
        else: P(f"     first step with more than 1 bit: tau {inc['tau']}, largest {inc['max_bits']} bits, parts with more than 1 bit {inc['parts_over_1']}, first cell with the largest: {inc['first_cell_with_max'][:200]}")
        # 3
        cnt = [(x["nz"], x["n_re"], x["n_im"]) for x in S]; diff_engine = sum(1 for x in S if imd.get(x["tau"]) != [str(x["nz"]), str(x["n_re"]), str(x["n_im"])])
        runs_ = []
        for t, c in enumerate(cnt):
            if runs_ and runs_[-1][2] == c: runs_[-1][1] = t
            else: runs_.append([t, t, c])
        P(f"   3 counts (cells not zero, real part not zero, imaginary part not zero); steps where the counts differ from imaginary_part.tsv of the engine: {diff_engine}; stretches of steps with the same counts: {len(runs_)}")
        for a, b, c in runs_[:12]: P(f"     tau {a}..{b}: {c}")
        if len(runs_) > 12:
            P(f"     ... ({len(runs_) - 24 if len(runs_) > 24 else 0} more stretches not printed; all steps are in readout/per_step_{s}.tsv)")
            for a, b, c in runs_[-12:] if len(runs_) > 24 else runs_[12:]: P(f"     tau {a}..{b}: {c}")
        P(f"     FORMAT lines met (format: steps): " + ", ".join(f"{v}: {[x['fmt'] for x in S].count(v)}" for v in sorted({x['fmt'] for x in S})))
        # 4
        B = [x["body"] for x in S]; p = next((q for q in range(1, last + 1) if B[last] == B[last - q]), None)
        if p is None: P(f"   4 repetition: the cell lines of step {last} are not the same as those of any earlier step; different cell-line contents among all steps: {len(set(B))}")
        else:
            t0 = last - p
            while t0 > 0 and B[t0 - 1] == B[t0 - 1 + p]: t0 -= 1
            P(f"   4 repetition: smallest interval p with cell lines of step {last} = cell lines of step {last} - p: p = {p}; 'step s and step s + p are the same' holds for every s from {t0} to {last - p}; different cell-line contents among all steps: {len(set(B))}; among steps {t0}..{last}: {len(set(B[t0:]))}")
        # 5
        ks = [ktri.get(t, "") for t in range(len(S))]; Es = [x["E"] for x in S]
        P(f"   5 exponents: k_tri at steps 0..12: {ks[:13]}; values of k_tri met at steps 1..{last} (value: steps): " + ", ".join(f"{v}: {ks[1:].count(v)}" for v in sorted(set(ks[1:]), key=lambda z: int(z))[:20]) + (" ..." if len(set(ks[1:])) > 20 else ""))
        P(f"     E_DEC at steps 0..6: {Es[:7]}; number of decimal digits of E_DEC at step {last}: {len(Es[last].lstrip('-'))}; first 30 digits {Es[last][:30]}")
        # 6
        P(f"   6 time: sum of sec_step of step_times.tsv {sum(float(r[1]) for r in times):.2f} s over {len(times)} rows")
    (RD / "summary.txt").write_text("\n".join(L) + "\n")
    files = [Path(__file__).resolve()] + sorted(p for p in list(RD.glob("*")) + list(LOGS.glob("*")) + [q for s in SETS for q in (RUNS / s).glob("*") if q.is_file()])
    (HERE / "sha256.tsv").write_text("".join(f"{sha(p)}\t{os.path.relpath(p, HERE)}\n" for p in files))

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "readout": readout(); return
    if mode != "start": print(__doc__); return
    LOGS.mkdir(exist_ok=True)
    if (LOGS / "run_log.txt").exists(): print("logs/run_log.txt exists already; nothing is started"); return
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
    if ok: readout()
    say(f"finished {time.strftime('%Y-%m-%d %H:%M:%S')}, {time.time() - t0:.1f} s from the start; {'runs and readout done' if ok else 'STOPPED before the end'}")
main()
