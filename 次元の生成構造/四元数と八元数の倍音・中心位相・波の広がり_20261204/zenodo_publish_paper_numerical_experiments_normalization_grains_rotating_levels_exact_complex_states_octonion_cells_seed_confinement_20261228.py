#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish the paper of 2026-12-28 (numerical experiments on the triangle-loop product: normalization, grains,
rotating levels, exact complex states, octonion cells, seed confinement) on Zenodo.

  python3 zenodo_publish_paper_numerical_experiments_..._20261228.py reserve   # new deposition; the reserved DOIs are saved
  python3 zenodo_publish_paper_numerical_experiments_..._20261228.py list      # print the files of the zips and their sizes
  python3 zenodo_publish_paper_numerical_experiments_..._20261228.py zip       # build the attached zips only
  python3 zenodo_publish_paper_numerical_experiments_..._20261228.py publish   # upload the files, put the metadata, publish

The zips hold the files of the repository that Appendix A of the paper names (the file lists are in ZIP_PARTS,
TRACKED and PATTERNS below).  The state files (states/) and the engine binaries are not in the repository and
not in the zips.  Where a record holds an absolute path, the home folder is written as "~" in the zip.
The three folders that Appendix A writes as "../<name>" are stored in the zip under folders_of_the_parent_folder/.
The functions are those of zenodo_publish_paper_seed_every_step_20261216.py; only the file lists are set here.
The token is read from the environment variable ZENODO_TOKEN.
"""
import pathlib
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_seed_every_step_20261216 as Z

BASE = pathlib.Path(__file__).resolve().parent
TAG = "paper_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_20261228"
Z.JA_STEM = "論文_三次元正方配列の三角形ループ積の数値実験_正規化_粒_回転の段_厳密な複素数の状態_八元数のセル_種の閉じ込め_厳密さと発展はこの演算の形の中で両立しなかった_20261228"
Z.EN_STEM = "paper_triangle_loop_product_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_exactness_and_development_did_not_go_together_20261228_en"
Z.DEPOSIT_JSON = BASE / f"zenodo_deposit_{TAG}.json"
Z.META_JSON = BASE / f"zenodo_metadata_{TAG}.json"
Z.RESPONSE_JSON = BASE / f"zenodo_publish_response_{TAG}.json"

V7 = "unified_engine_v2/bigexp_v0_7_normalization_by_parameter/"
SVG = "svg_and_png_of_"
Z.ZIP_PARTS = [   # (file name, path prefix of the files it holds; the last one takes the rest)
    (f"programs_data_{TAG}_part1_old_engine_v0_7_and_its_runs.zip", V7),
    (f"programs_data_figures_{TAG}_part2_existing_figures_made_again_as_svg_and_png.zip", SVG),
    (f"programs_data_figures_{TAG}_part3_rebuilt_engines_runs_exact_computations_readouts_figures_and_paper_md.zip", None),
]
TRACKED = [
    V7.rstrip("/"),
    "unified_engine_v2/bigexp_v0_8_complex_cells_normalization_by_parameter",
    "unified_engine_v2/bitexact_v1_0_complex_cells",
    "unified_engine_v2/bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter",
    "unified_engine_v2/bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula",
    "../rejudgment_of_the_38_tri_papers_lines_that_compute_tri_in_every_named_program_calls_of_each_way_of_multiplying_per_paper_v1_20261228",
    "../audit_of_the_38_tri_papers_order_of_the_three_factors_in_the_formula_and_in_the_named_programs_v1_20261227",
    "../inventory_of_the_early_python_tri_papers_initial_values_steps_precision_for_the_reproduction_with_bitexact_v1_2_v1_20261227",
]
PARENT = "folders_of_the_parent_folder/"   # in the zip, a folder that Appendix A writes as "../<name>" is placed here
PATTERNS = [   # files and folders directly in the working folder
    "*_2026122[2-8]/*", "*_2026122[2-8]/**", "*_2026122[2-8].md", "*_2026122[2-8].py",
    f"build_tex_and_pdf_of_{TAG}.py", "build_tex_and_pdf_of_paper_seed_every_step_20261216.py",
    f"zenodo_*_{TAG}.*", "zenodo_publish_paper_seed_every_step_20261216.py",
]


def tracked_files():
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--"] + TRACKED + PATTERNS,
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    files = sorted(set(l for l in out.split("\n") if l))
    stems = (Z.JA_STEM, Z.EN_STEM)
    # the two .md of the paper are added by build_zip; .tex and .pdf are sent as separate files
    return [f for f in files if not f.startswith(stems)]


Z.tracked_files = tracked_files


def build_zip() -> list:
    """The same as Z.build_zip, except that a path that starts with "../" is stored under PARENT
    (a zip entry must not start with "../")."""
    import zipfile
    files = tracked_files()
    home = str(pathlib.Path.home()).encode()
    prefixes = [pre for _, pre in Z.ZIP_PARTS if pre]
    made = []
    for name, pre in Z.ZIP_PARTS:
        part = [f for f in files if (f.startswith(pre) if pre else not any(f.startswith(q) for q in prefixes))]
        zp = BASE / name
        with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            for rel in part:
                arc = PARENT + rel[3:] if rel.startswith("../") else rel
                assert not arc.startswith(("/", "..")), arc
                data = (BASE / rel).read_bytes()
                if home in data:   # a run record that wrote an absolute path: the home folder is written as "~"
                    data = data.replace(home, b"~")
                    print("  home path replaced by ~ in", rel)
                zf.writestr(zipfile.ZipInfo.from_file(BASE / rel, arc), data, zipfile.ZIP_DEFLATED, 6)
            n = len(part)
            if pre is None:
                for stem in (Z.JA_STEM, Z.EN_STEM):
                    zf.write(BASE / f"{stem}.md", f"{stem}.md")
                n += 2
        print(f"Built {zp.name}: {n} files, {zp.stat().st_size / 1e6:.1f} MB")
        made.append(zp)
    return made

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "reserve":
        Z.reserve()
    elif mode == "list":
        fs = tracked_files()
        prefixes = [pre for _, pre in Z.ZIP_PARTS if pre]
        for name, pre in Z.ZIP_PARTS:
            part = [f for f in fs if (f.startswith(pre) if pre else not any(f.startswith(q) for q in prefixes))]
            print(f"{len(part):6d} files {sum((BASE / f).stat().st_size for f in part) / 1e6:9.1f} MB  {name}")
    elif mode == "zip":
        build_zip()
    elif mode == "publish":
        Z.publish()
    else:
        raise SystemExit(__doc__)
