#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Look up every external DOI of the reference list of the thought-experiment paper (2026-12-28) at Crossref
and write the title, the year and the first author that Crossref returns next to the line of the paper.
Zenodo DOIs (the author's own papers) are not looked up here.  Nothing is corrected automatically: the table
is for reading.  Usage: python3 <this file>      Output: results/<...>.tsv
"""
import glob
import json
import pathlib
import re
import time
import urllib.parse
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent.parent
md = pathlib.Path(glob.glob(str(HERE / "論文_思考実験_*.md"))[0]).read_text(encoding="utf-8")
rows = [("tag", "doi", "http", "crossref_first_author", "crossref_year", "crossref_title", "line_of_the_paper")]
for line in md.split("\n"):
    m = re.match(r"- \[([^\]]+)\] (.*)", line)
    if not m or "zenodo" in line:
        continue
    for doi in re.findall(r"DOI (10\.\S+)", line):
        doi = doi.rstrip(".。")
        url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
        req = urllib.request.Request(url, headers={"User-Agent": "reference-check-script/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=40) as r:
                d = json.load(r)["message"]
            au = (d.get("author") or [{}])[0].get("family", "")
            yr = str((d.get("issued", {}).get("date-parts") or [[""]])[0][0])
            rows.append((m.group(1), doi, "200", au, yr, " ".join(d.get("title") or [""]), m.group(2)[:160]))
        except Exception as e:
            rows.append((m.group(1), doi, str(getattr(e, "code", e)), "", "", "", m.group(2)[:160]))
        time.sleep(0.5)
out = HERE / "results" / "all_external_reference_dois_crossref_lookup_title_year_first_author_v1_20261228.tsv"
out.write_text("\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")
print("looked up", len(rows) - 1, "| not 200:", [r[0] for r in rows[1:] if r[2] != "200"], "| written", out.name)
