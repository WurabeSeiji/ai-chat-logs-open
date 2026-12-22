"""Build the one-page handout (2026-12-22).

Public version (no e-mail): handout_tri_and_tensor_model_ja_20261222.pdf (in Git and in the Zenodo zip).
Print version (with e-mail): handout_tri_and_tensor_model_ja_20261222_print.pdf, kept local only (.gitignore).
The e-mail address is read from the environment variable HANDOUT_EMAIL and is not written in any file of the repository.
"""
import os
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
STEM = sys.argv[1] if len(sys.argv) > 1 else "handout_tri_and_tensor_model_ja_20261222"   # v1.3: handout_tri_and_tensor_model_v1_3_ja_20261222


def run(jobname, pre=""):
    cmd = ["lualatex", "-interaction=nonstopmode", f"-jobname={jobname}", pre + r"\input{" + STEM + ".tex}"]
    r = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
    for ext in ("aux", "log", "out"):
        (HERE / f"{jobname}.{ext}").unlink(missing_ok=True)
    print(jobname, "return code", r.returncode)


run(STEM)
email = os.environ.get("HANDOUT_EMAIL", "")
if email:
    run(STEM + "_print", r"\def\contactemail{" + email + "}")
else:
    print("HANDOUT_EMAIL is not set: print version not built")
