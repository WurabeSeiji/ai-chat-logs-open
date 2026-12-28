#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
SVG (and PNG) of the 94 existing figures of 2026-12-27 (octonion, complex and real runs, N = 8),
made again by running the 12 original programs unchanged, with only their outputs redirected.
Definition (written before this program): the md file of this folder.
No Tri is computed, no engine is run; the saved state files are only read.
Version 2, 2026-12-28. Change from version 1: the original program is loaded without running its
entry block, and its function child() (the whole computation and drawing) is called directly.
Version 1 went through the entry block, which stops when the folder logs of the original exists.
  python3 <this file> --detached           run everything once in a process of its own
  python3 <this file> --child <number>     (used by the program itself) run one original program
"""
import sys, os, hashlib, datetime, subprocess, builtins, pathlib, warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
FIG = HERE / "figures"; SIDE = HERE / "side_outputs"; LOGS = HERE / "logs"
TARGETS = [
    ("01", "analysis_of_the_4_octonion_runs_n8_45_degree_steps_amplitude_and_phase_*", 8),
    ("02", "analysis_of_the_2_octonion_runs_n8_unit_size_steps_*_amplitude_and_phase_*", 4),
    ("03", "analysis_of_the_6_complex_control_runs_n8_bitexact_v1_2_amplitude_and_phase_angle_*", 12),
    ("04", "analysis_of_the_real_control_run_n8_set_1_bitexact_v1_2_amplitude_and_phase_*", 2),
    ("05", "analysis_of_the_6_octonion_runs_n8_zoomed_steps_and_angle_between_successive_values_*", 12),
    ("06", "analysis_of_the_6_octonion_and_6_complex_runs_n8_direction_read_with_the_sign_*", 24),
    ("07", "analysis_of_the_real_control_run_n8_set_1_direction_read_with_the_sign_*_v2_*", 2),
    ("08", "count_angle_to_the_direction_n_steps_before_*_octonion_45_degree_pattern_1_*_v1_*", 2),
    ("09", "count_angle_to_the_direction_n_steps_before_*_octonion_unit_size_2_patterns_*_v2_*", 6),
    ("10", "analysis_of_the_2_octonion_runs_n8_plate_j_along_e_j_commuting_real_tables_amplitude_and_phase_*", 4),
    ("11", "analysis_of_the_4_octonion_runs_n8_plate_j_along_e_j_with_a_seed_*_amplitude_and_phase_*", 8),
    ("12", "count_signed_angle_in_the_plane_of_the_2_parts_net_turns_and_back_and_forth_*_v1_*", 10),
]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def locate(number):
    for num, pat, n in TARGETS:
        if num == number:
            c = [d for d in sorted(BASE.glob(pat)) if d.is_dir()]
            if len(c) != 1:
                raise SystemExit(f"{num}: expected exactly one folder for {pat}, found {len(c)}")
            py = sorted(c[0].glob("*.py"))
            if len(py) != 1:
                raise SystemExit(f"{num}: expected exactly one program in {c[0].name}, found {len(py)}")
            return c[0], py[0], n
    raise SystemExit(f"unknown number {number}")


def child(number):
    """Run one original program unchanged. Nothing is written under its folder."""
    warnings.filterwarnings("ignore")
    folder, prog, _ = locate(number)
    side = SIDE / number; fig_dir = FIG / number
    side.mkdir(parents=True, exist_ok=True); fig_dir.mkdir(parents=True, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.figure
    root = str(folder.resolve())

    def inside(p):
        try:
            q = str(Path(os.fspath(p)).resolve())
            return q == root or q.startswith(root + os.sep)
        except Exception:
            return False

    def moved(p):
        t = side / os.path.relpath(str(Path(os.fspath(p)).resolve()), root)
        real_mk(t.parent, parents=True, exist_ok=True)
        return t

    real_open = builtins.open
    notes = real_open(side / "_redirected_outputs.txt", "w")
    real_savefig = matplotlib.figure.Figure.savefig
    real_wt, real_wb, real_mk = pathlib.Path.write_text, pathlib.Path.write_bytes, pathlib.Path.mkdir
    real_os_open = os.open

    def savefig(self, fname, *a, **k):
        b = Path(str(fname)).name
        real_savefig(self, fig_dir / b, *a, **k)
        k2 = dict(k); k2.pop("dpi", None)
        real_savefig(self, fig_dir / (Path(b).stem + ".svg"), *a, **k2)
        notes.write(f"figure\t{b}\n"); notes.flush()

    def new_open(file, mode="r", *a, **k):
        if isinstance(file, (str, os.PathLike)) and any(c in mode for c in "wax+") and inside(file):
            notes.write(f"file\t{os.path.relpath(str(Path(os.fspath(file)).resolve()), root)}\n"); notes.flush()
            return real_open(moved(file), mode, *a, **k)
        return real_open(file, mode, *a, **k)

    def os_open(path, flags, *a, **k):
        if isinstance(path, (str, os.PathLike)) and (flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_APPEND | os.O_TRUNC)) and inside(path):
            notes.write(f"file\t{os.path.relpath(str(Path(os.fspath(path)).resolve()), root)}\n"); notes.flush()
            return real_os_open(str(moved(path)), flags, *a, **k)
        return real_os_open(path, flags, *a, **k)

    def write_text(self, data, *a, **k):
        if inside(self):
            notes.write(f"file\t{os.path.relpath(str(self.resolve()), root)}\n"); notes.flush()
            return real_wt(moved(self), data, *a, **k)
        return real_wt(self, data, *a, **k)

    def write_bytes(self, data):
        if inside(self):
            notes.write(f"file\t{os.path.relpath(str(self.resolve()), root)}\n"); notes.flush()
            return real_wb(moved(self), data)
        return real_wb(self, data)

    def mkdir(self, *a, **k):
        if inside(self):
            return None
        return real_mk(self, *a, **k)

    matplotlib.figure.Figure.savefig = savefig
    builtins.open = new_open
    import io
    io.open = new_open
    os.open = os_open
    pathlib.Path.write_text = write_text; pathlib.Path.write_bytes = write_bytes; pathlib.Path.mkdir = mkdir
    os.fork = lambda: 0
    os.setsid = lambda: None
    os.chdir(folder); sys.path.insert(0, str(folder)); sys.argv = [str(prog)]
    sys.dont_write_bytecode = True
    import runpy
    try:
        ns = runpy.run_path(str(prog), run_name="original_program_loaded_by_the_svg_program")
        ns["child"]()
    finally:
        notes.close()


def main():
    for d in (FIG, SIDE, LOGS):
        d.mkdir(exist_ok=True)
    log = open(LOGS / "run_log.txt", "w")

    def say(s=""):
        log.write(s + "\n"); log.flush(); print(s, flush=True)

    import numpy as np
    import matplotlib.image as mpimg
    say(f"program {Path(__file__).name}  sha256 {sha(__file__)}")
    say(f"started {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; pid {os.getpid()}, parent {os.getppid()}")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    total_same = total_diff = total_new = total_old = 0
    for num, pat, expected in TARGETS:
        folder, prog, _ = locate(num)
        say(f"\n== {num}: {folder.name} ==")
        say(f"   program {prog.name}")
        before = {str(p.relative_to(folder)): sha(p) for p in sorted(folder.rglob("*")) if p.is_file() and "__pycache__" not in p.parts}
        old_png = sorted((folder / "figures").glob("*.png"))
        say(f"   sha256 of the original program {before[prog.name]}; files in the folder {len(before)}; original PNG {len(old_png)} (expected {expected})")
        out = open(LOGS / f"stdout_{num}.txt", "w")
        t0 = datetime.datetime.now()
        r = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--child", num], stdout=out, stderr=subprocess.STDOUT, env=env, timeout=3600)
        out.close()
        say(f"   exit code {r.returncode}; seconds {(datetime.datetime.now() - t0).total_seconds():.1f}")
        notes = SIDE / num / "_redirected_outputs.txt"
        figs = []; files = []
        if notes.exists():
            for line in notes.read_text().splitlines():
                kind, what = line.split("\t")
                (figs if kind == "figure" else files).append(what)
        figs = list(dict.fromkeys(figs)); files = list(dict.fromkeys(files))
        same = diff = 0
        for what in figs:
            new = FIG / num / what; old = folder / "figures" / what; svg = FIG / num / (Path(what).stem + ".svg")
            if not old.exists():
                say(f"   figure {what}: no original PNG"); diff += 1; continue
            a = mpimg.imread(new); b = mpimg.imread(old)
            if a.shape != b.shape:
                say(f"   figure {what}: DIFFERENT size, new {a.shape}, original {b.shape}"); diff += 1; continue
            d = np.abs(a.astype(float) - b.astype(float)); nd = int((d.max(axis=-1) > 0).sum())
            if nd or not svg.exists():
                say(f"   figure {what}: pixels that differ {nd} of {a.shape[0] * a.shape[1]}, largest difference {d.max():.6f}; svg written {svg.exists()}: DIFFERENT from the original"); diff += 1
            else:
                same += 1
        say(f"   figures made again {len(figs)}; same as the original PNG in every pixel and svg written: {same}; different: {diff}; original PNG not made again: {len([p for p in old_png if p.name not in figs])}")
        total_same += same; total_diff += diff; total_new += len(figs); total_old += len(old_png)
        for what in files:
            new = SIDE / num / what; old = folder / what
            top = what.split(os.sep)[0]
            if not old.exists():
                st = "no file at the original place"
            elif new.read_bytes() == old.read_bytes():
                st = "same bytes"
            else:
                st = "different bytes" + (" (contains times; not counted as an error)" if top == "logs" or what == "sha256.tsv" else " : DIFFERENT")
            say(f"   redirected {what}: {st}")
        after = {str(p.relative_to(folder)): sha(p) for p in sorted(folder.rglob("*")) if p.is_file() and "__pycache__" not in p.parts}
        changed = [k for k in set(before) | set(after) if before.get(k) != after.get(k)]
        say(f"   files of the original folder changed, added or removed by the run: {len(changed)}" + (" " + ", ".join(changed[:5]) if changed else ""))
    say(f"\ntotal: original PNG {total_old}; made again {total_new}; same in every pixel with svg {total_same}; different {total_diff}")
    say(f"finished {datetime.datetime.now():%Y-%m-%d %H:%M:%S}: ok")
    log.close()
    with open(HERE / "sha256.tsv", "w") as f:
        f.write("sha256\tfile\n")
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and p.name != "sha256.tsv" and "__pycache__" not in p.parts:
                f.write(f"{sha(p)}\t{p.relative_to(HERE)}\n")


if __name__ == "__main__":
    if "--child" in sys.argv:
        child(sys.argv[sys.argv.index("--child") + 1])
    else:
        if "--detached" in sys.argv:
            LOGS.mkdir(exist_ok=True)
            if os.fork() > 0:
                sys.exit(0)
            os.setsid()
            if os.fork() > 0:
                os._exit(0)
            o = open(LOGS / "stdout_and_stderr.txt", "w")
            os.dup2(o.fileno(), 1); os.dup2(o.fileno(), 2); os.dup2(os.open(os.devnull, os.O_RDONLY), 0)
        main()
