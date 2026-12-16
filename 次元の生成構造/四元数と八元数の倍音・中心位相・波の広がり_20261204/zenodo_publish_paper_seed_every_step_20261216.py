#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish the paper of 2026-12-16 (a seed added to every state at every step) on Zenodo.

  python3 zenodo_publish_paper_seed_every_step_20261216.py reserve   # new deposition; the reserved DOIs are saved
  python3 zenodo_publish_paper_seed_every_step_20261216.py zip       # build the 3 attached zips only
  python3 zenodo_publish_paper_seed_every_step_20261216.py publish   # upload 9 files, put the metadata, publish

The attachment is split into 3 zips (engine v0_3 with its runs, engine v0_4 with its runs, readouts and figures)
and the 3 are sent at the same time: one zip of 144 MB did not finish within 60 minutes (2026-12-16).
Unpack the 3 zips into the same folder.  The zips hold the files of the repository that Appendix B of the paper names: the two engines with their run
scripts and run records, the readout and plot programs, their outputs under results/, and the two .md files.
The state files (states/) are not in the repository and not in the zip (Appendix B).
Where a run record holds an absolute path, the home folder is written as "~" in the zip.
The token is read from the environment variable ZENODO_TOKEN.
"""
import json
import os
import pathlib
import subprocess
import sys
import zipfile

BASE = pathlib.Path(__file__).resolve().parent
JA_STEM = "論文_三角形ループ積の全ての状態に毎歩種を入れ続ける数値実験_8マスへの縮退は止まり残る状態は2x2x2の空間に入る_20261216"
EN_STEM = "paper_triangle_loop_seed_on_every_state_at_every_step_degeneration_to_8_cells_stops_state_enters_2x2x2_space_20261216_en"
ZIP_PARTS = [   # (file name, path prefix of the files it holds; the last one takes the rest)
    ("programs_data_paper_seed_every_step_20261216_part1_engine_v0_3_and_runs.zip", "unified_engine_v2/bigexp_v0_3_sparse_fullsave/"),
    ("programs_data_paper_seed_every_step_20261216_part2_engine_v0_4_and_runs.zip", "unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/"),
    ("programs_data_figures_paper_seed_every_step_20261216_part3_readouts_plots_results_and_paper_md.zip", None),
]
DEPOSIT_JSON = BASE / "zenodo_deposit_paper_seed_every_step_20261216.json"
META_JSON = BASE / "zenodo_metadata_paper_seed_every_step_20261216.json"
RESPONSE_JSON = BASE / "zenodo_publish_response_paper_seed_every_step_20261216.json"

# git-tracked files under these paths go into the zip
TRACKED = [
    "unified_engine_v2/bigexp_v0_3_sparse_fullsave",
    "unified_engine_v2/bigexp_v0_4_sparse_seed_every_step",
    "unified_engine_v2/bigexp_v0_1/runs/paper1_readouts_v1/bg_generation.json",
    "unity_tri_state_viewer_20261212/tools",
    "results/paper_seed_every_step_figures_20261215",
    "results/unity_viewer_screenshots_20261215",
]
PATTERNS = [   # files directly in the working folder and in results/
    "readout_n8_*_20261215*", "readout_seed_every_step_*", "plot_paper_seed_every_step_*",
    "build_tex_and_pdf_of_paper_seed_every_step_20261216.py", "zenodo_*_paper_seed_every_step_20261216.*",
    "results/readout_n8_*_20261215*", "results/readout_seed_every_step_*",
    "results/check_no_seed_precision_*_20261214*",
    "設計経緯と設計_Tri走行系_*_20261215.md", "実験結果_*_2026121[3-5].md",
    "*_20261214*.py", "results/*_20261214*",    # the readouts and plots of 12/14 that sections 8 and 9 cite
]


def tracked_files():
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--"] + TRACKED + PATTERNS,
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    return sorted(set(l for l in out.split("\n") if l))


def build_zip() -> list:
    files = tracked_files()
    home = str(pathlib.Path.home()).encode()
    prefixes = [pre for _, pre in ZIP_PARTS if pre]
    made = []
    for name, pre in ZIP_PARTS:
        part = [f for f in files if (f.startswith(pre) if pre else not any(f.startswith(q) for q in prefixes))]
        zp = BASE / name
        with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            for rel in part:
                data = (BASE / rel).read_bytes()
                if home in data:   # a run record that wrote an absolute path: the home folder is written as "~"
                    data = data.replace(home, b"~")
                    print("  home path replaced by ~ in", rel)
                zf.writestr(zipfile.ZipInfo.from_file(BASE / rel, rel), data, zipfile.ZIP_DEFLATED, 6)
            n = len(part)
            if pre is None:
                for stem in (JA_STEM, EN_STEM):
                    zf.write(BASE / f"{stem}.md", f"{stem}.md")
                n += 2
        print(f"Built {zp.name}: {n} files, {zp.stat().st_size / 1e6:.1f} MB")
        made.append(zp)
    return made


def curl(*args) -> str:
    token = os.environ["ZENODO_TOKEN"]
    r = subprocess.run(["curl", "-s", "--max-time", "14400", "-H", f"Authorization: Bearer {token}", *args],
                       capture_output=True, text=True)
    return r.stdout


def reserve() -> None:
    assert not DEPOSIT_JSON.exists(), "already reserved: " + DEPOSIT_JSON.name
    out = curl("-X", "POST", "https://zenodo.org/api/deposit/depositions",
               "-H", "Content-Type: application/json", "-d", "{}")
    d = json.loads(out)
    assert "id" in d, out[:2000]
    json.dump(d, open(DEPOSIT_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("deposition", d["id"], "version DOI", d["metadata"]["prereserve_doi"]["doi"],
          "concept DOI 10.5281/zenodo." + str(d["conceptrecid"]))


def publish() -> None:
    zips = [BASE / name for name, _ in ZIP_PARTS]
    assert all(z.exists() for z in zips), "build the zips first"
    dep = json.load(open(DEPOSIT_JSON, encoding="utf-8"))
    depid, bucket = dep["id"], dep["links"]["bucket"]
    doi = dep["metadata"]["prereserve_doi"]["doi"]
    files = [BASE / f"{JA_STEM}.{e}" for e in ("md", "tex", "pdf")] + \
            [BASE / f"{EN_STEM}.{e}" for e in ("md", "tex", "pdf")] + zips
    for fp in files[:6]:
        if fp.suffix in (".md", ".tex"):
            assert doi in fp.read_text(encoding="utf-8"), f"DOI not embedded in {fp.name}"
    have = {x["filename"] for x in json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files"))}
    def send(fp):
        assert fp.exists(), fp
        if fp.name in have:
            return fp.name, "already uploaded"
        code = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "PUT", f"{bucket}/{fp.name}",
                    "-H", "Content-Type: application/octet-stream", "--data-binary", f"@{fp}")
        return fp.name, code

    import concurrent.futures
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:   # the files go at the same time
        results = list(ex.map(send, files))
    for name, code in results:
        print(f"  upload {name} -> {code}", flush=True)
    assert all(code in ("200", "201", "already uploaded") for _, code in results), results
    meta = json.load(open(META_JSON, encoding="utf-8"))
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    tmp = BASE / "_tmp_meta_paper_seed_every_step.json"
    json.dump(meta, open(tmp, "w", encoding="utf-8"), ensure_ascii=False)
    out = curl("-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
               "-H", "Content-Type: application/json", "--data-binary", f"@{tmp}")
    tmp.unlink()
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok", flush=True)
    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    json.dump(d, open(RESPONSE_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED doi:", d.get("doi"), "concept:", d.get("conceptdoi"), d["links"].get("record_html") or d["links"].get("html"))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "reserve":
        reserve()
    elif mode == "zip":
        build_zip()
    elif mode == "publish":
        publish()
    else:
        raise SystemExit(__doc__)
