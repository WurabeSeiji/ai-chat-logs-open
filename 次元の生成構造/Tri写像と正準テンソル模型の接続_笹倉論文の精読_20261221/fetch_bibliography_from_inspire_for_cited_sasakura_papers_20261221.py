#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""論文原稿で引く外部の論文（笹倉ほか）の書誌を INSPIRE-HEP の公開 API から取得する（2026-12-21）

送るのは arXiv 番号だけ。個人の情報は送らない。
出力：results/<このファイル名>.json（取得したままの必要な欄）と .txt（整形した参考文献の一覧）
"""
import json, pathlib, time, urllib.request

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem

KEYS = [
    ("S05a", "hep-th/0506192"), ("S05b", "hep-th/0511154"), ("S06", "hep-th/0606066"),
    ("S07a", "0706.1618"), ("S07b", "0710.0696"), ("S08", "0803.1717"),
    ("S09a", "0904.0046"), ("S09b", "0911.1170"), ("S10", "1005.3088"),
    ("S11a", "1104.1463"), ("S11b", "1111.2790"), ("S12a", "1203.0421"), ("S12b", "1203.6170"),
    ("S13a", "1302.1656"), ("S13b", "1305.6389"), ("NSS14", "1410.2683"),
    ("SS15a", "1501.05078"), ("SS15", "1506.04872"), ("CSS16", "1609.01946"),
    ("OS17a", "1704.02113"), ("OS17b", "1710.07449"), ("KOS18", "1805.04800"),
    ("ST19", "1907.06137"), ("S20a", "2004.07419"), ("S21", "2104.11845"), ("KS21", "2109.09896"),
]
FIELDS = "titles,authors.full_name,publication_info,dois,arxiv_eprints,preprint_date,imprints"


def fetch(arxiv_id):
    url = f"https://inspirehep.net/api/literature?q=arxiv:{arxiv_id}&fields={FIELDS}"
    req = urllib.request.Request(url, headers={"User-Agent": "bibliography-fetch/1.0", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        hits = json.load(r)["hits"]["hits"]
    return hits[0]["metadata"] if hits else None


def fmt(key, aid, m):
    if m is None:
        return f"[{key}] arXiv:{aid}（INSPIRE に見つからない）"
    names = []
    for a in m.get("authors", []):
        last, _, first = a["full_name"].partition(", ")
        names.append(f"{first[0]}. {last}" if first else last)
    title = m["titles"][0]["title"]
    pubs = [p for p in m.get("publication_info", []) if p.get("journal_title")]
    pub = ""
    if pubs:
        p = pubs[0]
        pub = f", {p['journal_title']} {p.get('journal_volume', '')}"
        if p.get("journal_issue"):
            pub += f"({p['journal_issue']})"
        pub += f" {p.get('artid') or p.get('page_start', '')} ({p.get('year', '')})"
    doi = f", doi:{m['dois'][0]['value']}" if m.get("dois") else ""
    return f"[{key}] {', '.join(names)}, \"{title}\"{pub}{doi}, arXiv:{aid}"


if __name__ == "__main__":
    raw, lines = {}, []
    for key, aid in KEYS:
        m = fetch(aid)
        raw[key] = {"arxiv": aid, "metadata": m}
        lines.append(fmt(key, aid, m))
        print(lines[-1], flush=True)
        time.sleep(0.5)
    OUT.parent.mkdir(exist_ok=True)
    pathlib.Path(str(OUT) + ".json").write_text(json.dumps(raw, ensure_ascii=False, indent=1), encoding="utf-8")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(lines) + "\n\n" + time.strftime("fetched at %Y-%m-%d %H:%M:%S") + "\n", encoding="utf-8")
