#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon（hexagonmath.org）への投稿：下書き作成 → 投稿用 ZIP のアップロード → 展開 → 主 tex の指定 → プレビュー。
確定（commit）はしない。commit は木原さんの確認の後に別に行う。

使い方:  HEXAGON_TOKEN=... python3 hexagon_submit_20261202.py prepare   （下書き〜プレビューまで）
         HEXAGON_TOKEN=... python3 hexagon_submit_20261202.py status    （下書きとプレビューの状態）
状態は hexagon_submission_state_20261202.json に保存する（鍵は保存しない）。
"""
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.request
import uuid
from pathlib import Path

BASE = Path(__file__).resolve().parent
API = "https://hexagonmath.org/api/v1"
TOKEN = os.environ["HEXAGON_TOKEN"]
STATE = BASE / "hexagon_submission_state_20261202.json"
ZIP = BASE / "hexagon_submission_en_20261202.zip"
MAIN = "hexagon_tri_specific_initial_data_en_20261202.tex"
MD_EN = BASE / "hexagon_tri_specific_initial_data_en_20261202.md"


def call(method, path, body=None, headers=None, raw=None, ctype="application/json"):
    """curl で API を呼ぶ（Python の urllib は Cloudflare に拒否されるため）。鍵はコマンド行に出さず、ヘッダファイルで渡す。"""
    import subprocess
    import tempfile
    url = path if path.startswith("http") else API + path
    data = raw if raw is not None else (json.dumps(body).encode() if body is not None else None)
    with tempfile.TemporaryDirectory() as d:
        hf = Path(d) / "h"
        hl = [f"Authorization: Bearer {TOKEN}", "Accept: application/json"]
        if data is not None:
            hl.append(f"Content-Type: {ctype}")
        hl += [f"{k}: {v}" for k, v in (headers or {}).items()]
        hf.write_text("\n".join(hl) + "\n")
        out = Path(d) / "o"
        cmd = ["curl", "-s", "--max-time", "300", "-X", method, "-H", f"@{hf}", "-o", str(out), "-w", "%{http_code} %{content_type}", url]
        if data is not None:
            bf = Path(d) / "b"
            bf.write_bytes(data)
            cmd[1:1] = ["--data-binary", f"@{bf}"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        code_s, _, ct = r.stdout.partition(" ")
        txt = out.read_bytes() if out.exists() else b""
    code = int(code_s or 0)
    if "json" in ct and txt:
        try:
            return code, json.loads(txt)
        except Exception:
            pass
    return code, txt


def abstract_text():
    s = MD_EN.read_text(encoding="utf-8")
    a = s.index("## Abstract") + len("## Abstract")
    b = s.index("**Keywords:**")
    paras = [p.strip() for p in s[a:b].strip().split("\n\n") if p.strip()]
    return "\n\n".join(paras)


def provenance_text():
    s = MD_EN.read_text(encoding="utf-8")
    a = s.index("## Provenance statement") + len("## Provenance statement")
    b = s.index("## References", a)
    lines = [re.sub(r"\*\*", "", l.strip()[2:]) for l in s[a:b].strip().splitlines() if l.strip().startswith("- ")]
    return "\n".join(lines)


def metadata(rights=False):
    return {
        "title": "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions",
        "abstract": abstract_text(),
        "comments": ("Also on Zenodo with the Japanese translation, all programs, outputs and figures, and A0 posters: "
                     "concept DOI 10.5281/zenodo.24734461 (paper as submitted here: version DOI 10.5281/zenodo.24734462). "
                     "83 pages including Appendix D, the complete program outputs."),
        "subject": "math.DS",
        "crossListSubjects": ["math.RT", "math.RA", "math.NT", "math-ph"],
        "tags": ["triangle-loop contraction", "cubic tensor map", "saddle-type singularity", "origin of symmetry",
                 "Schur's lemma", "golden field", "Fibonacci numbers", "octonions", "G2 3-form"],
        "mscCodes": ["15A69", "17B20", "17A35", "37C25", "65P20"],
        "authorshipMode": "no-human-author-claimed",
        "authors": [{"name": "Noriaki Kihara", "orcid": "0009-0004-6753-4020", "affiliation": "WF System Co., Ltd."}],
        "submittingContributorIndex": 0,
        "aiSystems": [
            {"provider": "Anthropic", "model": "Claude (claude.ai and Claude Code)", "version": "Claude Opus 5.5"},
            {"provider": "Google", "model": "Antigravity (Gemini)"},
            {"provider": "Python", "model": "Python with NumPy, SciPy, mpmath and SymPy", "version": "3"},
        ],
        "sponsorName": "Noriaki Kihara",
        "submittingOrganizationId": None,
        "humanUnderstanding": "some",
        "provenance": provenance_text(),
        "correctnessConfirmed": True,
        "communityInterestConfirmed": True,
        "citationsConfirmed": True,
        "license": "CC BY 4.0",
        "rightsConfirmed": rights,
    }


def load():
    return json.loads(STATE.read_text()) if STATE.exists() else {}


def save(st):
    STATE.write_text(json.dumps(st, ensure_ascii=False, indent=1))


def prepare():
    st = load()
    if "draftId" not in st:
        key = st.get("idem") or str(uuid.uuid4())
        st["idem"] = key
        code, r = call("POST", "/submissions", metadata(False), headers={"Idempotency-Key": key})
        print("create draft:", code, json.dumps(r)[:600] if not isinstance(r, bytes) else r[:200])
        assert code in (200, 201), "draft creation failed"
        st["draftId"] = r.get("id") or r.get("draftId") or (r.get("draft") or {}).get("id")
        save(st)
    did = st["draftId"]
    print("draft", did)
    if "uploadId" not in st:
        size = ZIP.stat().st_size
        code, r = call("POST", f"/submissions/{did}/uploads",
                       {"kind": "source-archive", "filename": ZIP.name, "relativePath": ZIP.name,
                        "contentType": "application/zip", "sizeBytes": size})
        print("create upload:", code, json.dumps(r)[:800])
        assert code in (200, 201), "upload creation failed"
        st["upload"] = r
        st["uploadId"] = r.get("id") or r.get("uploadId") or (r.get("upload") or {}).get("id")
        save(st)
    uid = st["uploadId"]
    if not st.get("uploaded"):
        up = st["upload"]
        part = up.get("partSizeBytes") or up.get("partSize") or (up.get("upload") or {}).get("partSizeBytes") or 8 * 1024 * 1024
        data = ZIP.read_bytes()
        n = math.ceil(len(data) / part)
        for i in range(n):
            code, r = call("PUT", f"/submissions/{did}/uploads/{uid}/parts/{i + 1}", raw=data[i * part:(i + 1) * part],
                           ctype="application/octet-stream")
            print(f"  part {i + 1}/{n}:", code)
            assert code in (200, 201), r
        code, r = call("POST", f"/submissions/{did}/uploads/{uid}/complete")
        print("complete:", code, json.dumps(r)[:400])
        assert code in (200, 201), r
        st["uploaded"] = True
        save(st)
    if not st.get("expanded"):
        code, r = call("POST", f"/submissions/{did}/uploads/{uid}/expand")
        print("expand:", code, json.dumps(r)[:1200])
        assert code in (200, 201), r
        st["expanded"] = True
        st["expand"] = r
        save(st)
    if not st.get("entry"):
        code, r = call("POST", f"/submissions/{did}/uploads/{uid}/entry-point", {"relativePath": MAIN})
        print("entry-point:", code, json.dumps(r)[:600])
        assert code in (200, 201), r
        st["entry"] = True
        save(st)
    code, r = call("GET", f"/submissions/{did}/preview/check")
    print("static check:", code, json.dumps(r)[:1500])
    if not st.get("previewQueued"):
        code, r = call("POST", f"/submissions/{did}/preview")
        print("preview queued:", code, json.dumps(r)[:600])
        assert code in (200, 202), r
        st["previewQueued"] = True
        save(st)
    for _ in range(60):
        code, r = call("GET", f"/submissions/{did}/preview")
        stat = json.dumps(r)
        if any(w in stat.lower() for w in ('"succeeded"', '"ready"', '"complete', '"failed"', '"error"')):
            break
        time.sleep(10)
    print("preview status:", code, stat[:1500])
    code, log = call("GET", f"/submissions/{did}/preview/log")
    (BASE / "hexagon_preview_log_20261202.txt").write_bytes(log if isinstance(log, bytes) else json.dumps(log).encode())
    code, pdf = call("GET", f"/submissions/{did}/preview/pdf")
    if isinstance(pdf, bytes) and pdf[:4] == b"%PDF":
        (BASE / "hexagon_preview_20261202.pdf").write_bytes(pdf)
        print("preview pdf saved:", len(pdf), "bytes")
    else:
        print("preview pdf:", code, str(pdf)[:300])


def status():
    st = load()
    code, r = call("GET", f"/submissions/{st['draftId']}")
    print(code, json.dumps(r, ensure_ascii=False)[:4000])


if __name__ == "__main__":
    {"prepare": prepare, "status": status}[sys.argv[1]]()
