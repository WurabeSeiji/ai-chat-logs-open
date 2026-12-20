#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon（hexagonmath.org）の hexagon:2612.00191 に、モデレーターの修正依頼（2026-12-20、2612.00191v2 に対する Changes requested）
への改訂版を出す：revise（差し戻された v2 の訂正の下書きを開く）→ 投稿用 ZIP の上げ直し → 展開 → 主 tex の指定 → メタデータ → プレビュー。
確定（commit）は `commit` で行う。

使い方:  HEXAGON_TOKEN=... python3 hexagon_submit_v3_20261220.py prepare   （revise 〜 プレビューまで）
         HEXAGON_TOKEN=... python3 hexagon_submit_v3_20261220.py status
         HEXAGON_TOKEN=... python3 hexagon_submit_v3_20261220.py commit
状態は hexagon_submission_state_v3_20261220.json に保存する（鍵は保存しない）。
API の呼び方・メタデータは最初の投稿の hexagon_submit_20261202.py のものを使う。
投稿する ZIP は Zenodo の v1.3（10.5281/zenodo.25443787）に入れた hexagon_submission_en_20261202.zip と同じファイル。
revise は差し戻された v2 の下書き（hexagon_submission_state_v2_20261217.json の draftId）から呼ぶ
（仕様書 1.13.0-beta：changes_requested の版があるあいだは、そこから同じ訂正が開く。識別子は変わらない）。
要旨の欄は 8000 字まで。論文の要旨（6 段落、8634 字）は入らないので、補助的な結果を並べた第 5 段落だけを
一文の案内に置き換えて入れる（ほかの 5 段落は論文のまま。PDF の要旨は全文）。
"""
import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
import hexagon_submit_20261202 as H1

BASE = Path(__file__).resolve().parent
STATE = BASE / "hexagon_submission_state_v3_20261220.json"
ZIP = H1.ZIP
MAIN = H1.MAIN
call = H1.call
V2_DRAFT = json.loads((BASE / "hexagon_submission_state_v2_20261217.json").read_text())["draftId"]

COMMENTS = ("This version answers the moderator's request on 2612.00191v2. The abstract, Section 1.1, the introduction "
            "to Section 11 and Sections 11.6 and 11.7 are restated to what is established: local attraction of the crystal "
            "within the invariant subspaces of Proposition 11.1 (it remains unstable in the full space), and seed valleys as "
            "statements about dwell time, with the capture of large deviations on the great circle cited from Result 6.5. "
            "The reading that the symmetry of the Standard Model is selected is stated as a hypothesis. No theorem, "
            "proposition or number changes; see Appendix B. It also contains the corrections of v1.2 after three AI reviews "
            "on XSci (10.66977/xsci.2612.001g). Also on Zenodo with the Japanese translation, all programs, outputs and "
            "figures: concept DOI 10.5281/zenodo.24734461 (paper as submitted here: version DOI 10.5281/zenodo.25443787). "
            "86 pages including Appendix D, the complete program outputs.")

ABRIDGED = ("(One paragraph of the abstract, listing the supporting results of Sections 2 to 10, is omitted here "
            "because of the length limit of this field; the abstract in the PDF is complete.)")


def abstract_for_field():
    paras = H1.abstract_text().split("\n\n")
    assert len(paras) == 6 and paras[4].startswith("The supporting results are the following."), "abstract changed"
    paras[4] = ABRIDGED
    return "\n\n".join(paras)


def metadata(rights=False):
    m = H1.metadata(rights)
    m["comments"] = COMMENTS
    m["abstract"] = abstract_for_field()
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
        code, r = call("POST", f"/submissions/{V2_DRAFT}/revise")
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
    (BASE / "hexagon_preview_log_v3_20261220.txt").write_bytes(log if isinstance(log, bytes) else json.dumps(log).encode())
    code, pdf = call("GET", f"/submissions/{did}/preview/pdf")
    if isinstance(pdf, bytes) and pdf[:4] == b"%PDF":
        (BASE / "hexagon_preview_v3_20261220.pdf").write_bytes(pdf)
        print("preview pdf saved:", len(pdf), "bytes")
    else:
        print("preview pdf:", code, str(pdf)[:300])


def status():
    st = load()
    code, r = call("GET", f"/submissions/{st['draftId']}")
    print(code, short(r, 4000))


def commit():
    """改訂版を確定する。審査に回る。"""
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
