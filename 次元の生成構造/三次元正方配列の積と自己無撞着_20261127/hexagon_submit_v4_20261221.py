#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon（hexagonmath.org）の hexagon:2612.00191 に、モデレーターの 2 回目の修正依頼（2026-12-20。メールの表記は 2612.00191v2 に対する Changes requested、対象は 12/20 に出し直した v1.3 の本文）
への改訂版を出す：revise（差し戻された v3 の訂正の下書きを開く）→ 投稿用 ZIP の上げ直し → 展開 → 主 tex の指定 → メタデータ → プレビュー。
確定（commit）は `commit` で行う。

使い方:  HEXAGON_TOKEN=... python3 hexagon_submit_v4_20261221.py prepare   （revise 〜 プレビューまで）
         HEXAGON_TOKEN=... python3 hexagon_submit_v4_20261221.py status
         HEXAGON_TOKEN=... python3 hexagon_submit_v4_20261221.py commit
状態は hexagon_submission_state_v4_20261221.json に保存する（鍵は保存しない）。
API の呼び方・メタデータは最初の投稿の hexagon_submit_20261202.py のものを使う。
投稿する ZIP は Zenodo の v1.4（10.5281/zenodo.25455733）に入れた hexagon_submission_en_20261202.zip と同じファイル。
revise は差し戻された v3 の下書き（hexagon_submission_state_v3_20261220.json の draftId）から呼ぶ。識別子は変わらない。

依頼の 2 点への対応：
 (1) 本文の由来の申告（authorshipMode）を "no-human-author-claimed" から "mixed" に変える。
     著者欄の人の著者と申告をそろえる。本文は AI が書き、著者が問題設定・指示・確認・取捨を行った（Provenance statement のとおり）。
 (2) 先行研究（Qi、Lim、Kolda–Mayo、Sasakura）を読み、新しい 2.5 節に関係を書いて引用した（論文 v1.4）。
要旨の欄は 8000 字まで。補助的な結果を並べた第 5 段落だけを一文の案内に置き換える（v3 と同じ。PDF の要旨は全文）。
"""
import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
import hexagon_submit_20261202 as H1

BASE = Path(__file__).resolve().parent
STATE = BASE / "hexagon_submission_state_v4_20261221.json"
ZIP = H1.ZIP
MAIN = H1.MAIN
call = H1.call
PREV_DRAFT = json.loads((BASE / "hexagon_submission_state_v3_20261220.json").read_text())["draftId"]

COMMENTS = ("This version answers the moderator's second request (2026-12-20). (1) The text-origin declaration is now "
            "'mixed', in agreement with the human author named: the text was drafted with AI systems under the direction of "
            "the author, who posed the problem, chose and checked the content and takes responsibility for it (Provenance "
            "statement). (2) The papers named in the request were read and are cited, and the new Section 2.5 states the "
            "relation: crystals inside the totally antisymmetric and totally symmetric tensors are Z-eigenpairs (Qi; Lim); "
            "the normalised iteration is S-HOPM and the damped map has the linearisation of SS-HOPM at a crystal, so the "
            "linear stability conditions are instances of Theorem 4.8 of Kolda and Mayo and are not claimed as new; on "
            "totally symmetric tensors the map is the renormalization procedure of Sasakura, whose study of the iterated "
            "triangle contraction is earlier. Section 2.5 also relates the paper to Klebanov-Tarnopolsky and to Lauret, "
            "and two errors in the text are corrected (Section 4.3; Section 2.4 and Theorem 3.1(3)). No theorem, "
            "proposition or number changes; see Appendix B. Also on Zenodo with the Japanese translation, all programs, "
            "outputs and figures: concept DOI 10.5281/zenodo.24734461 (paper as submitted here: version DOI "
            "10.5281/zenodo.25455733). 92 pages including Appendix D, the complete program outputs.")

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
    m["authorshipMode"] = "mixed"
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
        code, r = call("POST", f"/submissions/{PREV_DRAFT}/revise")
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
    (BASE / "hexagon_preview_log_v4_20261221.txt").write_bytes(log if isinstance(log, bytes) else json.dumps(log).encode())
    code, pdf = call("GET", f"/submissions/{did}/preview/pdf")
    if isinstance(pdf, bytes) and pdf[:4] == b"%PDF":
        (BASE / "hexagon_preview_v4_20261221.pdf").write_bytes(pdf)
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
