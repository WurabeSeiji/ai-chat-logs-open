#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Look up in Crossref the bibliographic data of the 3 external references added after the 3 reviews of 2026-12-28
(S-unit equation, Baker-Campbell-Hausdorff formula, Zech logarithm).  Output: results/..._v1_20261228.tsv
No personal data is sent; the User-Agent is a generic name."""
import json, pathlib, urllib.parse, urllib.request
HERE = pathlib.Path(__file__).resolve().parent.parent
Q = [("ESS", "Evertse Schlickewei Schmidt Linear equations in variables which lie in a multiplicative group"),
     ("BS", "Beukers Schlickewei The equation x+y=1 in finitely generated groups"),
     ("Hall", "Hall Lie Groups, Lie Algebras, and Representations An Elementary Introduction"),
     ("LN", "Lidl Niederreiter Finite Fields Encyclopedia of Mathematics and its Applications")]
rows = ["key\tdoi\tauthors\ttitle\tcontainer\tvolume\tpage\tyear"]
for key, q in Q:
    url = "https://api.crossref.org/works?rows=3&query.bibliographic=" + urllib.parse.quote(q)
    req = urllib.request.Request(url, headers={"User-Agent": "reference-check-script/1.0"})
    for it in json.load(urllib.request.urlopen(req, timeout=60))["message"]["items"]:
        au = "; ".join(a.get("family", "") for a in it.get("author", []))
        yr = (it.get("issued", {}).get("date-parts") or [[""]])[0][0]
        rows.append("\t".join(str(x) for x in [key, it.get("DOI", ""), au, (it.get("title") or [""])[0],
                    (it.get("container-title") or [""])[0], it.get("volume", ""), it.get("page", ""), yr]))
out = HERE / "results" / "external_references_added_after_the_3_reviews_crossref_lookup_v1_20261228.tsv"
out.write_text("\n".join(rows) + "\n", encoding="utf-8")
print("\n".join(rows))
