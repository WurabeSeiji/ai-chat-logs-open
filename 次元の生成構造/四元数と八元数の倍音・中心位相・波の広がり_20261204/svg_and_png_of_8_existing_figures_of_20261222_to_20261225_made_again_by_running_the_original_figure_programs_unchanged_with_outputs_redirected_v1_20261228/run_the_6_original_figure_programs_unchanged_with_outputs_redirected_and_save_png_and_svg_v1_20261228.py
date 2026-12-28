#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
SVG (and PNG) of 8 existing figures of 2026-12-22 to 12-25, made again by running the
original figure programs unchanged, with only their outputs redirected.
Definition (written before this program): the md file of this folder.
No Tri is computed, no engine is run.
Version 1, 2026-12-28.
  python3 <this file> --detached      run everything once in a process of its own
  python3 <this file> --child <name>  (used by the program itself) run one original program
"""
import sys, os, hashlib, datetime, subprocess, builtins, pathlib, warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
SRC = BASE / "unified_engine_v2" / "bigexp_v0_7_normalization_by_parameter"
FIG = HERE / "figures"; SIDE = HERE / "side_outputs"; LOGS = HERE / "logs"
PROGRAMS = [
    "figure_five_ways_of_normalization_seeded_and_table_of_30_runs_20261222.py",
    "figure_6_one_pair_phase_and_outside_20261222.py",
    "figure_9_one_pair_second_order_every_step_against_averaged_and_runs_20261224.py",
    "exact_9_tables_and_figures_of_the_second_order_equation_20261224.py",
    "exact_12_tables_and_figure_of_the_third_order_equation_20261224.py",
    "figure_14_15_rotating_levels_complex_version_and_quaternion_version_what_a_disturbance_does_20261225.py",
]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def child(name):
    """Run one original program unchanged. Outputs are redirected; nothing is written under SRC."""
    warnings.filterwarnings("ignore")
    stem = name[:-3]
    side = SIDE / stem
    side.mkdir(parents=True, exist_ok=True); FIG.mkdir(exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.figure
    src_root = str(SRC.resolve())

    def inside_src(p):
        try:
            return str(Path(p).resolve()).startswith(src_root)
        except Exception:
            return False

    notes = open(side / "_redirected_outputs.txt", "w")
    real_savefig = matplotlib.figure.Figure.savefig

    def savefig(self, fname, *a, **k):
        b = Path(str(fname)).name
        real_savefig(self, FIG / b, *a, **k)
        k2 = dict(k); k2.pop("dpi", None)
        real_savefig(self, FIG / (Path(b).stem + ".svg"), *a, **k2)
        notes.write(f"figure\t{b}\n"); notes.flush()

    matplotlib.figure.Figure.savefig = savefig
    real_open = builtins.open

    def new_open(file, mode="r", *a, **k):
        if isinstance(file, (str, os.PathLike)) and any(c in mode for c in "wax+") and inside_src(file):
            b = Path(os.fspath(file)).name
            notes.write(f"file\t{os.path.relpath(os.fspath(file), src_root)}\n"); notes.flush()
            return real_open(side / b, mode, *a, **k)
        return real_open(file, mode, *a, **k)

    builtins.open = new_open
    import io
    io.open = new_open
    real_wt, real_wb, real_mk = pathlib.Path.write_text, pathlib.Path.write_bytes, pathlib.Path.mkdir

    def write_text(self, data, *a, **k):
        if inside_src(self):
            notes.write(f"file\t{os.path.relpath(str(self.resolve()), src_root)}\n"); notes.flush()
            return real_wt(side / self.name, data, *a, **k)
        return real_wt(self, data, *a, **k)

    def write_bytes(self, data):
        if inside_src(self):
            notes.write(f"file\t{os.path.relpath(str(self.resolve()), src_root)}\n"); notes.flush()
            return real_wb(side / self.name, data)
        return real_wb(self, data)

    def mkdir(self, *a, **k):
        if inside_src(self):
            return None
        return real_mk(self, *a, **k)

    pathlib.Path.write_text = write_text; pathlib.Path.write_bytes = write_bytes; pathlib.Path.mkdir = mkdir
    os.chdir(SRC); sys.path.insert(0, str(SRC)); sys.argv = [str(SRC / name)]
    sys.dont_write_bytecode = True
    import runpy
    runpy.run_path(str(SRC / name), run_name="__main__")
    notes.close()


def main():
    for d in (FIG, SIDE, LOGS):
        d.mkdir(exist_ok=True)
    log = open(LOGS / "run_log.txt", "w")

    def say(s=""):
        log.write(s + "\n"); log.flush(); print(s, flush=True)

    say(f"program {Path(__file__).name}  sha256 {sha(__file__)}")
    say(f"started {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; pid {os.getpid()}, parent {os.getppid()}")
    old_png = {p.name: sha(p) for p in sorted((SRC / "figures").glob("*.png"))}
    say(f"PNG files in the original figures folder before the run: {len(old_png)}")
    before = {n: sha(SRC / n) for n in PROGRAMS}
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    for n in PROGRAMS:
        say(f"\n== {n} ==")
        say(f"   sha256 of the original program {before[n]}")
        out = open(LOGS / f"stdout_{n[:-3]}.txt", "w")
        t0 = datetime.datetime.now()
        r = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--child", n], stdout=out, stderr=subprocess.STDOUT, env=env, timeout=1800)
        out.close()
        say(f"   exit code {r.returncode}; seconds {(datetime.datetime.now() - t0).total_seconds():.1f}")
        notes = SIDE / n[:-3] / "_redirected_outputs.txt"
        if not notes.exists():
            say("   no record of redirected outputs"); continue
        import numpy as np
        import matplotlib.image as mpimg
        for line in notes.read_text().splitlines():
            kind, what = line.split("\t")
            if kind == "figure":
                new = FIG / what; old = SRC / "figures" / what; svg = FIG / (Path(what).stem + ".svg")
                if not old.exists():
                    say(f"   figure {what}: no original PNG to compare; svg {svg.exists()}"); continue
                a = mpimg.imread(new); b = mpimg.imread(old)
                if a.shape != b.shape:
                    say(f"   figure {what}: DIFFERENT size, new {a.shape}, original {b.shape}; svg written {svg.exists()}")
                else:
                    d = np.abs(a.astype(float) - b.astype(float))
                    nd = int((d.max(axis=-1) > 0).sum())
                    say(f"   figure {what}: size {a.shape[1]} x {a.shape[0]}; pixels that differ from the original PNG {nd} of {a.shape[0] * a.shape[1]}; largest difference {d.max():.6f}; "
                        + ("same figure" if nd == 0 else "DIFFERENT from the original") + f"; svg written {svg.exists()} ({svg.stat().st_size if svg.exists() else 0} bytes)")
            else:
                new = SIDE / n[:-3] / Path(what).name; old = SRC / what
                same = old.exists() and new.exists() and new.read_bytes() == old.read_bytes()
                say(f"   redirected {what}: " + ("same bytes as the file at the original place" if same else ("DIFFERENT from the file at the original place" if old.exists() else "no file at the original place")))
        say(f"   sha256 of the original program after the run {sha(SRC / n)}" + (" (unchanged)" if sha(SRC / n) == before[n] else " (CHANGED)"))
    after = {p.name: sha(p) for p in sorted((SRC / "figures").glob("*.png"))}
    say(f"\nPNG files in the original figures folder after the run: {len(after)}; changed or new: {sum(1 for k in after if old_png.get(k) != after[k])}; removed: {sum(1 for k in old_png if k not in after)}")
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
