#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon（hexagonmath.org）の hexagon:2612.00191 に、論文 v1.5 を新しい版として出す：
revise（公開済みの v4 の訂正の下書きを開く）→ 投稿用 ZIP の上げ直し → 展開 → 主 tex の指定 → メタデータ → プレビュー。
確定（commit）は `commit` で行う（木原さんがプレビュー PDF を確かめた後）。

使い方:  HEXAGON_TOKEN=... python3 hexagon_submit_v5_20261221.py prepare   （revise 〜 プレビューまで）
         HEXAGON_TOKEN=... python3 hexagon_submit_v5_20261221.py status
         HEXAGON_TOKEN=... python3 hexagon_submit_v5_20261221.py commit
状態は hexagon_submission_state_v5_20261221.json に保存する（鍵は保存しない）。
API の呼び方・メタデータは最初の投稿の hexagon_submit_20261202.py のものを使う。
投稿する ZIP は Zenodo の v1.5（10.5281/zenodo.25466554）に入れた hexagon_submission_en_20261202.zip と同じファイル。
revise は公開済みの v4 の下書き（hexagon_submission_state_v4_20261221.json の draftId）から呼ぶ。識別子は変わらない。

v1.5 の変更：命題 11.1 の 2 つの乗数を有理数の厳密計算に置き換えた（実験 11）。概要に傾きの比較 5 つを全部入れた。
2.5 節 (c) で Sasakura の 2005 年・2008 年の論文と Sasakura–Sato の 2015 年の論文との関係を書き、引用した。値と主張は変わらない。
本文の由来の申告（authorshipMode）は v4 と同じ "mixed"。
要旨の欄は 8000 字まで。補助的な結果を並べた第 5 段落だけを一文の案内に置き換える（v3・v4 と同じ）。v1.5 で長くなった傾きの比較の括弧書きは、欄の中だけ同じ数を短い書き方にする。PDF の要旨は全文。
"""
import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
import hexagon_submit_20261202 as H1

BASE = Path(__file__).resolve().parent
STATE = BASE / "hexagon_submission_state_v5_20261221.json"
ZIP = H1.ZIP
MAIN = H1.MAIN
call = H1.call
PREV_DRAFT = json.loads((BASE / "hexagon_submission_state_v4_20261221.json").read_text())["draftId"]

COMMENTS = ("Changes in this version (paper v1.5). (1) The two multipliers used by Proposition 11.1, 33/16 (eight directions) "
            "and -21/8, are now obtained by an exact computation in rational arithmetic (new Experiment 11: the tangent "
            "operator on the 10-dimensional su(5)-invariant subspace has characteristic polynomial (x-3)(x+21/8)(x-33/16)^8), "
            "so the proposition holds exactly for real orthogonal copy groups. (2) The abstract lists all five slope "
            "comparisons (agreement to within 3.3%). (3) Section 2.5 (c) is extended and corrected: on totally symmetric and "
            "totally antisymmetric tensors the equation of the crystals is the equation of motion studied by Sasakura in 2005 "
            "(hep-th/0506192), who showed that its solutions can be constructed from the invariant tensors of Lie groups; the "
            "renormalization procedure by the triangle contraction was proposed by Sasakura in 2008 (arXiv:0710.0696), before "
            "the 2010 paper cited in the previous version; the procedure of Sasakura and Sato (2015) is a different, "
            "continuous flow. No value or claim changes; see Appendix B. Also on Zenodo with the Japanese translation, all "
            "programs, outputs and figures: concept DOI 10.5281/zenodo.24734461 (paper as submitted here: version DOI "
            "10.5281/zenodo.25466554). 96 pages including Appendix D, the complete program outputs.")

ABRIDGED = ("(One paragraph, listing the supporting results of Sections 2 to 10, is omitted and the list of slopes is "
            "shortened because of the length limit of this field; the abstract in the PDF is complete.)")


SLOPES_FULL = ("(in steps per decade, measured value and value from the multiplier in this order: $3.312$ and $3.322$ for the $G_2$ 3-form, "
               "$4.530$ and $4.508$ for the octonion table, $3.286$ and $3.322$ for $\\mathfrak{su}(3)$, $2.464$ and $2.386$ for the "
               "54-dimensional tensor of the pure map, $7.661$ and $7.600$ for the 54-dimensional tensor under damping; the largest difference "
               "is the 3.3% of the 54-dimensional tensor of the pure map, which is a double-precision measurement)")
SLOPES_SHORT = ("(steps per decade, measured and from the multiplier: $3.312$, $3.322$ ($G_2$ 3-form); $4.530$, $4.508$ (octonion table); "
                "$3.286$, $3.322$ ($\\mathfrak{su}(3)$); $2.464$, $2.386$ (54-dimensional, pure map, double precision); "
                "$7.661$, $7.600$ (54-dimensional, damped))")


def abstract_for_field():
    paras = H1.abstract_text().split("\n\n")
    assert len(paras) == 6 and paras[4].startswith("The supporting results are the following."), "abstract changed"
    paras[4] = ABRIDGED
    # v1.5 で概要に傾きの比較を 5 つ全部入れたので欄の上限を超える。欄の中だけ、同じ 5 組の数を短い書き方にする（PDF の要旨は全文）。
    assert paras[2].count(SLOPES_FULL) == 1, "abstract changed"
    paras[2] = paras[2].replace(SLOPES_FULL, SLOPES_SHORT)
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
    (BASE / "hexagon_preview_log_v5_20261221.txt").write_bytes(log if isinstance(log, bytes) else json.dumps(log).encode())
    code, pdf = call("GET", f"/submissions/{did}/preview/pdf")
    if isinstance(pdf, bytes) and pdf[:4] == b"%PDF":
        (BASE / "hexagon_preview_v5_20261221.pdf").write_bytes(pdf)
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
