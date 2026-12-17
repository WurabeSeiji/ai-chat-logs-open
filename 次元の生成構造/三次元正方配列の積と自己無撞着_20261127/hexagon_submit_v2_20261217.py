#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon（hexagonmath.org）の hexagon:2612.00191 に新しい版（v2）を出す：
revise（公開済みの版から訂正の下書きを作る）→ 投稿用 ZIP の上げ直し → 展開 → 主 tex の指定 → メタデータ → プレビュー。
確定（commit）はここでは行わない。commit は木原さんの確認の後に `commit` で行う。

使い方:  HEXAGON_TOKEN=... python3 hexagon_submit_v2_20261217.py prepare   （revise 〜 プレビューまで）
         HEXAGON_TOKEN=... python3 hexagon_submit_v2_20261217.py status
         HEXAGON_TOKEN=... python3 hexagon_submit_v2_20261217.py commit    （木原さんの確認の後だけ）
状態は hexagon_submission_state_v2_20261217.json に保存する（鍵は保存しない）。
API の呼び方・メタデータは最初の投稿の hexagon_submit_20261202.py のものを使う。
投稿する ZIP は Zenodo の v1.2（10.5281/zenodo.25329342）に入れた hexagon_submission_en_20261202.zip と同じファイル。
訂正の下書きには v1 の ZIP とその中身が同じ名前で残っていて、そのままでは上げられない（409。応答に existingUploadId が入る）。
`DELETE /submissions/{draftId}/uploads/{existingUploadId}` で下書きから外してから上げる（2026-12-17 は ZIP と中身 7 個が外れた。
公開済みの v1 は変わらない）。prepare はこの 409 を見たら外して、もう一度上げる。
"""
import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
import hexagon_submit_20261202 as H1

BASE = Path(__file__).resolve().parent
STATE = BASE / "hexagon_submission_state_v2_20261217.json"
ZIP = H1.ZIP
MAIN = H1.MAIN
call = H1.call
V1_DRAFT = json.loads(H1.STATE.read_text())["draftId"]

COMMENTS = ("v2 corrects v1 after three AI reviews on XSci (10.66977/xsci.2612.001g): three misstatements "
            "(Section 11.5; operator dimensions in Sections 2.2 and 2.3; orbits in Theorem 3.1(3) and Section 2.4), "
            "a proof of Proposition 8.5 for all pairs, an exact check of the so(8) seed in each of the three 35s, "
            "and the references as a bibliography. No theorem, number or claim changes; see Appendix B. "
            "Also on Zenodo with the Japanese translation, all programs, outputs and figures, and A0 posters: "
            "concept DOI 10.5281/zenodo.24734461 (paper as submitted here: version DOI 10.5281/zenodo.25329342). "
            "85 pages including Appendix D, the complete program outputs.")


def metadata(rights=False):
    m = H1.metadata(rights)
    m["comments"] = COMMENTS
    assert len(m["comments"]) <= 2000 and len(m["abstract"]) <= 8000 and len(m["title"]) <= 240
    return m


def load():
    return json.loads(STATE.read_text()) if STATE.exists() else {}


def save(st):
    STATE.write_text(json.dumps(st, ensure_ascii=False, indent=1))


def short(r, n=900):
    return json.dumps(r, ensure_ascii=False)[:n] if not isinstance(r, bytes) else r[:n]


def prepare():
    st = load()
    if "draftId" not in st:
        code, r = call("POST", f"/submissions/{V1_DRAFT}/revise")
        print("revise:", code, short(r, 1500))
        assert code == 200, "revise failed"
        st["revise"] = r
        st["draftId"] = r.get("id") or r.get("draftId") or (r.get("draft") or {}).get("id") or (r.get("submission") or {}).get("id")
        assert st["draftId"], "no draft id in the revise response"
        save(st)
    did = st["draftId"]
    print("draft", did)
    if "uploadId" not in st:
        body = {"kind": "source-archive", "filename": ZIP.name, "relativePath": ZIP.name,
                "contentType": "application/zip", "sizeBytes": ZIP.stat().st_size}
        code, r = call("POST", f"/submissions/{did}/uploads", body)
        print("create upload:", code, short(r))
        if code == 409 and isinstance(r, dict) and r.get("existingUploadId"):
            code, d = call("DELETE", f"/submissions/{did}/uploads/{r['existingUploadId']}")
            print("removed the archive of the earlier version from the draft:", code, short(d, 600))
            assert code == 200, d
            code, r = call("POST", f"/submissions/{did}/uploads", body)
            print("create upload:", code, short(r))
        assert code in (200, 201), "upload creation failed"
        st["upload"] = r
        st["uploadId"] = r.get("id") or r.get("uploadId") or (r.get("upload") or {}).get("id")
        save(st)
    uid = st["uploadId"]
    if not st.get("uploaded"):
        part = st["upload"].get("partSizeBytes") or 8 * 1024 * 1024
        data = ZIP.read_bytes()
        n = math.ceil(len(data) / part)
        for i in range(n):
            code, r = call("PUT", f"/submissions/{did}/uploads/{uid}/parts/{i + 1}", raw=data[i * part:(i + 1) * part],
                           ctype="application/octet-stream")
            print(f"  part {i + 1}/{n}:", code)
            assert code in (200, 201), r
        code, r = call("POST", f"/submissions/{did}/uploads/{uid}/complete")
        print("complete:", code, short(r, 400))
        assert code in (200, 201), r
        st["uploaded"] = True
        save(st)
    if not st.get("expanded"):
        code, r = call("POST", f"/submissions/{did}/uploads/{uid}/expand")
        print("expand:", code, short(r, 1200))
        assert code in (200, 201), r
        st["expanded"] = True
        save(st)
    if not st.get("entry"):
        code, r = call("POST", f"/submissions/{did}/uploads/{uid}/entry-point", {"relativePath": MAIN})
        print("entry-point:", code, short(r, 600))
        assert code in (200, 201), r
        st["entry"] = True
        save(st)
    if not st.get("metadata"):
        code, r = call("PATCH", f"/submissions/{did}", metadata(False))
        print("metadata:", code, short(r, 600))
        assert code == 200, r
        st["metadata"] = True
        save(st)
    code, r = call("GET", f"/submissions/{did}/preview/check")
    print("static check:", code, short(r, 1500))
    if not st.get("previewQueued"):
        code, r = call("POST", f"/submissions/{did}/preview")
        print("preview queued:", code, short(r, 600))
        assert code in (200, 202), r
        st["previewQueued"] = True
        save(st)
    stat = ""
    for _ in range(60):
        code, r = call("GET", f"/submissions/{did}/preview")
        stat = short(r, 1500)
        # 状態は preview.status で見る（応答には "ready" という別の鍵があるので、文字列の探索では早く抜けてしまう）
        if ((r.get("preview") or {}).get("status") if isinstance(r, dict) else None) in ("succeeded", "failed", "error"):
            break
        time.sleep(10)
    print("preview status:", code, stat)
    code, log = call("GET", f"/submissions/{did}/preview/log")
    (BASE / "hexagon_preview_log_v2_20261217.txt").write_bytes(log if isinstance(log, bytes) else json.dumps(log).encode())
    code, pdf = call("GET", f"/submissions/{did}/preview/pdf")
    if isinstance(pdf, bytes) and pdf[:4] == b"%PDF":
        (BASE / "hexagon_preview_v2_20261217.pdf").write_bytes(pdf)
        print("preview pdf saved:", len(pdf), "bytes")
    else:
        print("preview pdf:", code, str(pdf)[:300])


def status():
    st = load()
    code, r = call("GET", f"/submissions/{st['draftId']}")
    print(code, short(r, 4000))


def commit():
    """木原さんの確認の後だけ実行する。新しい版は審査に回る。"""
    st = load()
    did = st["draftId"]
    code, r = call("PATCH", f"/submissions/{did}", metadata(True))
    print("metadata with rights:", code, short(r, 400))
    assert code == 200, r
    code, r = call("POST", f"/submissions/{did}/commit")
    print("commit:", code, short(r, 1500))
    assert code in (200, 201, 202), r
    st["commit"] = r
    save(st)


if __name__ == "__main__":
    {"prepare": prepare, "status": status, "commit": commit}[sys.argv[1]]()
