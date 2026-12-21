#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish the paper on the Tri map and the canonical tensor model (v1.0, 2026-12-22) on Zenodo.

  python3 zenodo_publish_paper_tri_and_tensor_model_20261222.py reserve   # new deposition; the reserved DOIs are saved
  python3 zenodo_publish_paper_tri_and_tensor_model_20261222.py zip       # build the attached zip only
  python3 zenodo_publish_paper_tri_and_tensor_model_20261222.py publish   # upload 7 files, put the metadata, publish

The zip keeps the folder layout of the repository so that the programs run after unpacking:
  Tri写像と正準テンソル模型の接続_笹倉論文の精読_20261221/   the git-tracked files of this folder (experiments 1 to 4,
      figure and bibliography programs with their outputs, build scripts, handout, reading record and analysis, draft),
      without the paper files themselves (they are attached separately);
  三次元正方配列の積と自己無撞着_20261127/   the three programs of [K1] that experiment 3 imports (experiments 6, 10, 11 of [K1]);
  四元数と八元数の倍音・中心位相・波の広がり_20261204/   the shared typesetting and Zenodo modules that the build and
      publish scripts import.
The original papers of Sasakura et al. are not in the repository and not in the zip (copyright; folder 原論文_ローカルのみ).
The print version of the handout with the e-mail address is not in the repository and not in the zip.
The functions reserve() and publish() are those of zenodo_publish_paper_seed_every_step_20261216.py; only the file lists are set here.
The token is read from the environment variable ZENODO_TOKEN.
"""
import pathlib
import subprocess
import sys
import zipfile

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
TOP = HERE.parent
FOLDER_B = TOP / "四元数と八元数の倍音・中心位相・波の広がり_20261204"
K1DIR = TOP / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(FOLDER_B))
import zenodo_publish_paper_seed_every_step_20261216 as Z  # noqa: E402

Z.BASE = HERE
Z.JA_STEM = "論文_三角形ループ積Triの反復とテンソル模型_波動関数の分母の中のTriと結晶Uスターと2005年の解の形_20261221"
Z.EN_STEM = "paper_triangle_loop_product_tri_iteration_and_tensor_models_tri_in_the_wavefunction_denominator_crystal_U_star_and_the_2005_ansatz_20261221_en"
ZIP_NAME = "programs_data_figures_paper_tri_and_tensor_model_20261222.zip"
Z.ZIP_PARTS = [(ZIP_NAME, None)]
Z.DEPOSIT_JSON = HERE / "zenodo_deposit_paper_tri_and_tensor_model_20261222.json"
Z.META_JSON = HERE / "zenodo_metadata_paper_tri_and_tensor_model_20261222.json"
Z.RESPONSE_JSON = HERE / "zenodo_publish_response_paper_tri_and_tensor_model_20261222.json"

K1_FILES = [
    "hexagon_exp6_54d_kappa_v0.py",
    "hexagon_exp10_54d_symmetry_restricted_v0.py",
    "hexagon_exp11_54d_crystal_su5_invariant_subspace_tangent_operator_in_exact_rational_arithmetic_multipliers_33over16_times_8_and_minus_21over8_20261221.py",
]
B_FILES = ["build_tex_and_pdf_of_paper_seed_every_step_20261216.py", "zenodo_publish_paper_seed_every_step_20261216.py"]


def tracked(folder: pathlib.Path) -> list:
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--", "."],
                         cwd=folder, capture_output=True, text=True, check=True).stdout
    return sorted(set(l for l in out.split("\n") if l))


def build_zip() -> list:
    paper = {f"{s}.{e}" for s in (Z.JA_STEM, Z.EN_STEM) for e in ("md", "tex", "pdf")}
    home = str(pathlib.Path.home()).encode()
    entries = [(HERE / f, f"{HERE.name}/{f}") for f in tracked(HERE) if f not in paper]
    entries += [(K1DIR / f, f"{K1DIR.name}/{f}") for f in K1_FILES]
    entries += [(FOLDER_B / f, f"{FOLDER_B.name}/{f}") for f in B_FILES]
    zp = HERE / ZIP_NAME
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arc in entries:
            data = src.read_bytes()
            assert home not in data, f"home path in {src}"
            assert b"@" + b"gmail" not in data, f"e-mail address in {src}"
            zf.writestr(zipfile.ZipInfo.from_file(src, arc), data, zipfile.ZIP_DEFLATED, 6)
    print(f"Built {zp.name}: {len(entries)} files, {zp.stat().st_size / 1e6:.1f} MB")
    return [zp]


Z.build_zip = build_zip

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "reserve":
        Z.reserve()
    elif mode == "zip":
        build_zip()
    elif mode == "publish":
        Z.publish()
    else:
        raise SystemExit(__doc__)
