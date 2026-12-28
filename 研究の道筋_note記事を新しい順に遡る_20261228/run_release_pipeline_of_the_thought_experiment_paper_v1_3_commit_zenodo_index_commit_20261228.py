#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Release pipeline of v1.3 of the thought-experiment paper (2026-12-28), made to run detached from the chat session.

  python3 run_release_pipeline_..._20261228.py launch   # start the pipeline in its own session (os.setsid); returns at once
  python3 run_release_pipeline_..._20261228.py run      # run the steps in this process (what "launch" starts)
  python3 run_release_pipeline_..._20261228.py status   # print the state file

Steps (each is recorded in logs/release_v1_3_pipeline_state_20261228.json when done; a second run skips the finished steps):
  1 commit_1      commit and push the corrected Japanese and English md, the record of the check of the reviews, the scripts
  2 newversion    draft of a new version on Zenodo (from v1.2); the Version DOI is saved
  3 embed         write date, version, Version DOI and the version-history entry into the two md
  4 build         tex and pdf, Japanese and English
  5 metadata      the metadata file of v1.3
  6 zip           the attached zip (git-tracked files of this folder plus the two md)
  7 publish       remove the copied files, upload, metadata, publish.  Repeated with waits until the record is public
  8 verify        the public record has version v1.3 and 7 files identical (MD5) to the local files
  9 index         PAPERS and docs (tools/gen_paper_index.py --add-id), the Zenn article, the release note
 10 commit_2      commit and push

Zenodo was very slow on 2026-12-28 (504 after 60 s on requests that were in fact carried out), so every Zenodo step is
repeated patiently: up to 200 attempts, waiting 3 to 15 minutes between them.  Before each upload attempt the draft
is cleaned (a file stays only if its MD5 equals the local file), so a half-written file is never published.
Only the files of this paper are committed (git commit -o -- <paths>); files of other work that are staged stay staged.
XSci (browser only) is not part of this script.
"""
import datetime
import json
import os
import pathlib
import re
import subprocess
import sys
import time
import urllib.parse

sys.dont_write_bytecode = True
BASE = pathlib.Path(__file__).resolve().parent
ROOT = BASE.parent
LOGS = BASE / "logs"
LOG = LOGS / "release_v1_3_pipeline_run_log_20261228.txt"
STATE = LOGS / "release_v1_3_pipeline_state_20261228.json"
TAG = "the_thought_experiment_paper_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified"
PUB = BASE / f"zenodo_publish_{TAG}_v1_3_20261228.py"
BUILD = BASE / f"build_tex_and_pdf_of_{TAG}_ja_20261228.py"
DEPOSIT = BASE / f"zenodo_deposit_{TAG}_v1_3_20261228.json"
META = BASE / f"zenodo_metadata_{TAG}_v1_3_20261228.json"
RESPONSE = BASE / f"zenodo_publish_response_{TAG}_v1_3_20261228.json"
JA = "論文_思考実験_一般相対性理論と標準理論はなぜ近傍平坦で高精度でなぜ統合できないのか_20261228"
EN = ("paper_thought_experiment_why_general_relativity_and_the_standard_theory_are_highly_accurate_in_the_locally_flat_regime"
      "_and_not_unified_sums_are_right_on_self_consistent_states_where_cross_terms_cancel_20261228_en")
RECORD_OF_REVIEWS = "確認記録_XSciのv2へのAI査読3本の指摘を本文に照らして確かめた_思考実験論文v1.2_20261228.md"
RELEASE_NOTE = "RELEASE_NOTES_thought_experiment_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified_v1.md"
ZENN = ROOT / "articles" / "thought-experiment-gr-sm-locally-flat-cross-terms.md"
TRAILER = "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
ATTEMPTS = 200


def log(*a):
    line = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def sh(args, cwd=BASE, ok=(0,)):
    """Run a command; its output goes to the log.  Returns the exit code."""
    r = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
    out = (r.stdout + r.stderr).rstrip()
    log("$", " ".join(str(a)[:120] for a in args), "-> exit", r.returncode)
    if out:
        with open(LOG, "a", encoding="utf-8") as f:
            f.write("\n".join("    " + l[:400] for l in out.split("\n")[-60:]) + "\n")
    return r.returncode


def wait(attempt):
    s = min(180 + 60 * attempt, 900)
    log(f"waiting {s} s before the next attempt")
    time.sleep(s)


def state():
    return json.load(open(STATE, encoding="utf-8")) if STATE.exists() else {"done": []}


def mark(step, **info):
    s = state()
    s["done"].append(step)
    s.setdefault("info", {}).update(info)
    s["updated"] = datetime.datetime.now().isoformat(timespec="seconds")
    json.dump(s, open(STATE, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    log("STEP DONE:", step, info or "")


def commit_and_push(paths, message):
    paths = [str(p) for p in paths]
    assert sh(["git", "add", "--"] + paths, cwd=ROOT) == 0
    changed = subprocess.run(["git", "status", "--porcelain", "--"] + paths, cwd=ROOT, capture_output=True, text=True).stdout.strip()
    if changed:
        assert sh(["git", "commit", "-q", "-o", "-m", message + "\n\n" + TRAILER, "--"] + paths, cwd=ROOT) == 0
    else:
        log("nothing to commit for these paths")
    for attempt in range(ATTEMPTS):
        if sh(["git", "push", "-q", "origin", "main"], cwd=ROOT) == 0:
            break
        wait(attempt)
    else:
        raise RuntimeError("push failed")
    head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    return head


def rel(name):
    return BASE.name + "/" + name


def step_commit_1():
    paths = [rel(JA + ".md"), rel(EN + ".md"), rel(RECORD_OF_REVIEWS), rel(PUB.name), rel(pathlib.Path(__file__).name)]
    head = commit_and_push(paths, "Thought-experiment paper: draft of v1.3 after the 3 AI reviews of v2 on XSci: corrections in the Japanese and "
                                  "English md (Sections 3.1, 3.3, 4.1, 4.2, 5.1, 5.3, 6.1, 6.2, 8.2, 8.3, 8.6, 9), record of the check of the reviews, "
                                  "publish script of v1.3 and the release pipeline")
    mark("commit_1", commit_1=head)


def step_newversion():
    for attempt in range(ATTEMPTS):
        if DEPOSIT.exists() or sh([sys.executable, PUB, "newversion"]) == 0:
            break
        wait(attempt)
    else:
        raise RuntimeError("newversion failed")
    d = json.load(open(DEPOSIT, encoding="utf-8"))
    doi = d["metadata"]["prereserve_doi"]["doi"]
    assert d["id"] != 25716193 and doi.endswith(str(d["id"])), (d["id"], doi)
    assert "Bearer" not in DEPOSIT.read_text(encoding="utf-8")
    mark("newversion", record=d["id"], doi=doi)


def step_embed():
    doi = state()["info"]["doi"]
    edits = {
        JA + ".md": [
            ("**日付**：2026年12月28日（v1.2）", "**日付**：2026年12月28日（v1.3）"),
            ("**Version DOI**：10.5281/zenodo.25716193（v1.2。v1.1 は 10.5281/zenodo.25714735、v1.0 は 10.5281/zenodo.25710208）",
             f"**Version DOI**：{doi}（v1.3。v1.2 は 10.5281/zenodo.25716193、v1.1 は 10.5281/zenodo.25714735、v1.0 は 10.5281/zenodo.25710208）"),
            ("- v1.3 の下書き（2026-12-28。まだ公開していない。日付・版・Version DOI の行は v1.2 のままである）：", "- v1.3（2026-12-28）："),
        ],
        EN + ".md": [
            ("**Date**: December 28, 2026 (v1.2)", "**Date**: December 28, 2026 (v1.3)"),
            ("**Version DOI**: 10.5281/zenodo.25716193 (v1.2; v1.1 is 10.5281/zenodo.25714735, v1.0 is 10.5281/zenodo.25710208)",
             f"**Version DOI**: {doi} (v1.3; v1.2 is 10.5281/zenodo.25716193, v1.1 is 10.5281/zenodo.25714735, v1.0 is 10.5281/zenodo.25710208)"),
            ("- Draft of v1.3 (2026-12-28; not yet published; the lines of date, version and Version DOI are still those of v1.2):",
             "- v1.3 (2026-12-28):"),
        ],
    }
    for name, pairs in edits.items():
        p = BASE / name
        t = p.read_text(encoding="utf-8")
        for old, new in pairs:
            if new in t and old not in t:
                continue
            assert t.count(old) == 1, (name, old, t.count(old))
            t = t.replace(old, new)
        assert doi in t
        p.write_text(t, encoding="utf-8")
    mark("embed")


def step_build():
    doi = state()["info"]["doi"]
    start = time.time()
    assert sh([sys.executable, BUILD]) == 0
    pages = {}
    for stem in (JA, EN):
        assert doi in (BASE / f"{stem}.tex").read_text(encoding="utf-8"), stem
        pdf = BASE / f"{stem}.pdf"
        assert pdf.stat().st_mtime >= start - 5, "the pdf was not rebuilt: " + stem
        info = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True).stdout
        m = re.search(r"Pages:\s+(\d+)", info)
        pages[stem[:5]] = int(m.group(1)) if m else None
        text = subprocess.run(["pdftotext", str(pdf), "-"], capture_output=True, text=True).stdout
        pages[stem[:5] + "_unresolved_marks"] = text.count("??")      # recorded, not a stop condition
    mark("build", pages=pages)


def step_metadata():
    assert sh([sys.executable, PUB, "metadata"]) == 0
    assert sh(["git", "add", "--", rel(DEPOSIT.name), rel(META.name)], cwd=ROOT) == 0     # so that they are in the zip
    mark("metadata")


def step_zip():
    assert sh([sys.executable, PUB, "zip"]) == 0
    import zipfile
    zp = BASE / f"records_programs_data_figures_of_{TAG}_20261228.zip"
    names = zipfile.ZipFile(zp).namelist()
    longest = max(len(n.split("/")[-1].encode()) for n in names)
    assert longest <= 255, longest
    assert f"{JA}.md" in names and f"{EN}.md" in names and RECORD_OF_REVIEWS in names
    mark("zip", zip_files=len(names), zip_mb=round(zp.stat().st_size / 1e6, 1), longest_name_bytes=longest)


RELIST_TIMES, RELIST_EVERY_S = 10, 60


def step_publish():
    """One pass of uploads only.  A file whose upload answered 504 is NOT sent again by this program: Zenodo often
    stores it anyway and it shows up in the list of the draft later.  After the pass the list is read again every
    60 s (10 times).  If all 7 files are there, the record is published; if a file is still missing, the program
    stops with exit code 3 and leaves the decision to the operator (changed 2026-12-28 22:20 on the instruction of
    Kihara: the earlier form waited and sent the file again)."""
    if sh([sys.executable, PUB, "published"]) != 0:
        if sh([sys.executable, PUB, "verify"]) != 0:
            sh([sys.executable, PUB, "clean"])
            sh([sys.executable, PUB, "publish"])        # one pass; it publishes by itself if every upload answered 200/201
        for k in range(RELIST_TIMES):
            if sh([sys.executable, PUB, "published"]) == 0:
                break
            if sh([sys.executable, PUB, "verify"]) == 0:
                log("all 7 files are in the draft and identical to the local files; sending the publish action")
                sh([sys.executable, PUB, "publish"])    # every file is 'already uploaded'; only the publish action is sent
                time.sleep(30)
                continue
            log(f"list read again {k + 1}/{RELIST_TIMES}: a file is still missing; nothing is sent again; next reading in {RELIST_EVERY_S} s")
            time.sleep(RELIST_EVERY_S)
        else:
            log("HAND BACK: after one pass and the readings of the list the record is not public. Nothing more is sent. "
                "Decide by hand, then run this program again (finished steps are skipped).")
            raise SystemExit(3)
    mark("publish")


def step_verify():
    for attempt in range(ATTEMPTS):
        if sh([sys.executable, PUB, "published"]) == 0:
            break
        wait(attempt)
    else:
        raise RuntimeError("the public record could not be verified")
    assert RESPONSE.exists() and "Bearer" not in RESPONSE.read_text(encoding="utf-8")
    mark("verify")


def step_index():
    info = state()["info"]
    rec, doi = info["record"], info["doi"]
    for attempt in range(ATTEMPTS):
        if sh([sys.executable, "tools/gen_paper_index.py", "--add-id", str(rec)], cwd=ROOT) == 0 \
                and (ROOT / "docs" / "p" / f"{rec}.html").exists():
            break
        wait(attempt)
    else:
        raise RuntimeError("gen_paper_index failed")
    base = f"https://zenodo.org/records/{rec}/files/"
    lines = ZENN.read_text(encoding="utf-8").split("\n")
    n = 0
    for i, l in enumerate(lines):
        if l.startswith("- **Version DOI（v1."):
            lines[i] = (f"- **Version DOI（v1.3）**: https://doi.org/{doi}（v1.2 は https://doi.org/10.5281/zenodo.25716193 、v1.1 は https://doi.org/10.5281/zenodo.25714735 、"
                        "v1.0 は https://doi.org/10.5281/zenodo.25710208 。v1.2 と v1.3 は XSci の AI 査読を受けて本文を直した版）")
            n += 1
        elif l.startswith("- **日本語 PDF**"):
            lines[i] = "- **日本語 PDF**: " + base + urllib.parse.quote(JA + ".pdf")
            n += 1
        elif l.startswith("- **English PDF**"):
            lines[i] = "- **English PDF**: " + base + EN + ".pdf"
            n += 1
    assert n == 3, n
    ZENN.write_text("\n".join(lines), encoding="utf-8")
    note = BASE / RELEASE_NOTE
    t = note.read_text(encoding="utf-8")
    head = "## Zenodo に v1.3 を公開した（2026-12-28）"
    if head not in t:
        t = t.rstrip("\n") + f"""

{head}

- **Version DOI（v1.3）**：{doi}　https://zenodo.org/records/{rec}
- **Concept DOI**：10.5281/zenodo.25710207（変わらない）
- **前の版**：v1.2 は 10.5281/zenodo.25716193、v1.1 は 10.5281/zenodo.25714735、v1.0 は 10.5281/zenodo.25710208。どれも公開されたまま残っている。
- **変えたこと**：XSci の v2（Zenodo v1.2）への AI 査読 3 本（xPeerd、AI Review by XSci、Reviewer3）の指摘を本文と [数値実験] に照らして確かめ、食い違いと説明の足りない所を直した。直した所は論文の版管理の v1.3 の項に、指摘ごとの判断は `{RECORD_OF_REVIEWS}` にある。主張は弱めていない。
- **ページ数と zip**：{json.dumps(info.get('pages'), ensure_ascii=False)}、zip は {info.get('zip_files')} ファイル・{info.get('zip_mb')} MB（最長のファイル名 {info.get('longest_name_bytes')} バイト）。
- **公開の手順**：`{pathlib.Path(__file__).name}` を、チャットから切り離したプロセスで実行した。最初のコミット、新しい版の下書き、DOI の記入、tex と pdf、メタデータ、zip、公開、公開後の照合、目録と Zenn の更新、2 回目のコミットまでを 1 本で行う。Zenodo が不調だったので、失敗した段は間をおいてやり直す作りにした。実行の記録は `logs/{LOG.name}`、段ごとの完了の記録は `logs/{STATE.name}` にある。
- **公開後の確認**：公開 API で、版が v1.3 であること、7 ファイルの MD5 が手元と全部一致することを確かめた（スクリプトの verify の段）。
- **目録と Zenn**：`tools/gen_paper_index.py --add-id {rec}` で PAPERS と docs を v1.3 に切り替えた。Zenn の記事の Version DOI と pdf の直リンクを v1.3 に直した。
- **直していないもの**：note（日本語・英語）と Facebook のコメントにある pdf の直リンクは Zenodo v1.0 を指したままである。DOI のリンクは Concept DOI なので v1.3 に届く。
"""
        note.write_text(t, encoding="utf-8")
    mark("index")


def step_commit_2():
    info = state()["info"]
    rec, doi = info["record"], info["doi"]
    paths = [rel(f"{s}.{e}") for s in (JA, EN) for e in ("md", "tex", "pdf")] + \
            [rel(DEPOSIT.name), rel(META.name), rel(RESPONSE.name), rel(RELEASE_NOTE), rel("logs"),
             "PAPERS_ja.md", "PAPERS_en.md", "docs/index.html", "docs/papers.json", f"docs/p/{rec}.html",
             "articles/" + ZENN.name]
    log("pipeline finished up to the index; the commit follows (this log is committed as it is at this point)")
    head = commit_and_push(paths, f"Thought-experiment paper v1.3 on Zenodo ({doi}): text corrected after the 3 AI reviews of v2 on XSci; "
                                  "tex and pdf rebuilt; PAPERS, docs and the Zenn article point to v1.3; release note and the log of the pipeline")
    mark("commit_2", commit_2=head)


STEPS = [("commit_1", step_commit_1), ("newversion", step_newversion), ("embed", step_embed), ("build", step_build),
         ("metadata", step_metadata), ("zip", step_zip), ("publish", step_publish), ("verify", step_verify),
         ("index", step_index), ("commit_2", step_commit_2)]


def run():
    LOGS.mkdir(exist_ok=True)
    log("=== pipeline started, pid", os.getpid(), "parent", os.getppid(), "===")
    try:
        for name, fn in STEPS:
            if name in state()["done"]:
                log("skip (done):", name)
                continue
            log("STEP:", name)
            fn()
        log("=== ALL STEPS DONE ===")
    except BaseException as e:      # the reason is written to the log; the state file says where to resume
        import traceback
        log("=== STOPPED:", repr(e)[:500], "===")
        with open(LOG, "a", encoding="utf-8") as f:
            f.write(traceback.format_exc())
        raise


def launch():
    assert "ZENODO_TOKEN" in os.environ
    LOGS.mkdir(exist_ok=True)
    pid = os.fork()
    if pid:
        os.waitpid(pid, 0)
        return
    os.setsid()                                   # own session: the end of the chat does not reach this process
    if os.fork():
        os._exit(0)
    devnull = os.open(os.devnull, os.O_RDWR)
    out = os.open(str(LOGS / "release_v1_3_pipeline_stdout_20261228.txt"), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
    os.dup2(devnull, 0)
    os.dup2(out, 1)
    os.dup2(out, 2)
    os.chdir(BASE)
    os.execv(sys.executable, [sys.executable, str(pathlib.Path(__file__).resolve()), "run"])


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "launch":
        launch()
        print("launched; log:", LOG)
    elif mode == "run":
        run()
    elif mode == "status":
        print(json.dumps(state(), ensure_ascii=False, indent=1))
    else:
        raise SystemExit(__doc__)
