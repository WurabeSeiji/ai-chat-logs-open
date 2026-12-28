# -*- coding: utf-8 -*-
"""For the external references that the thought experiment paper would cite for the first time,
fetch what can be read without a subscription and save it:
  - arXiv abstracts (4 papers), and the full text of 2 of them (Litvinov, Donoghue) with the passages
    that the paper would cite (found by fixed search strings),
  - the bibliographic data of 't Hooft and Veltman (1974) from its Numdam page,
  - abstracts of 10 papers from Crossref / Semantic Scholar / OpenAlex (first one that has it).
Output: results/new_external_references_abstracts_and_key_passages_v1_20261228.txt
No personal data is sent. pdftotext (poppler) is needed for the 2 full texts.
"""
import json, os, re, subprocess, tempfile, time, urllib.parse, urllib.request, datetime
UA = {"User-Agent": "reference-check-script/1.0"}
def get(url, t=60):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=t).read()
out = [f"run {datetime.datetime.now():%Y-%m-%d %H:%M:%S}", ""]

out.append("=== 1. arXiv abstracts")
x = get("http://export.arxiv.org/api/query?id_list=gr-qc/9405057,quant-ph/9609002,math/0507014,1111.2790&max_results=4").decode()
for e in re.findall(r"<entry>(.*?)</entry>", x, re.S):
    g = lambda tag: " ".join(re.search(rf"<{tag}>(.*?)</{tag}>", e, re.S).group(1).split())
    out += [f"## {g('id')} | {g('title')}", g("summary"), ""]

out.append("=== 2. passages in the full text (arXiv PDF -> pdftotext -layout)")
tmp = tempfile.mkdtemp()
for aid, keys in [("math/0507014", ["u ⊕h v = h ln", "u ⊕h v → max", "is called the Maslov dequantization", "well-known logarithmic"]),
                  ("gr-qc/9405057", ["first order in derivatives", "terms of order p4 are small", "bounding", "unmeasurably feeble"])]:
    pdf = os.path.join(tmp, aid.replace("/", "_") + ".pdf")
    open(pdf, "wb").write(get("https://arxiv.org/pdf/" + aid, 120))
    txt = subprocess.run(["pdftotext", "-layout", pdf, "-"], capture_output=True, text=True).stdout.split("\n")
    out.append(f"## {aid}: {len(txt)} lines of text")
    for k in keys:
        hit = [i for i, l in enumerate(txt) if k in l]
        out.append(f"-- search '{k}': {len(hit)} hit(s)")
        for i in hit[:1]:
            out += ["   | " + l.strip() for l in txt[max(0, i - 1): i + 3] if l.strip()]
    out.append("")
    time.sleep(3)

out.append("=== 3. 't Hooft and Veltman (1974), Numdam page AIHPA_1974__20_1_69_0")
h = get("http://www.numdam.org/item/AIHPA_1974__20_1_69_0/").decode("utf-8", "replace")
for k in ["citation_title", "citation_author", "citation_journal_title", "citation_volume", "citation_issue",
          "citation_firstpage", "citation_lastpage", "citation_publication_date"]:
    found = re.findall('name="%s" content="([^"]*)"' % k, h)
    out.append(k + ": " + str(found))
out.append("")

out.append("=== 4. abstracts from Crossref / Semantic Scholar / OpenAlex")
D = {"Wu-Yang 1975": "10.1103/PhysRevD.12.3845", "Aharonov-Bohm 1959": "10.1103/PhysRev.115.485",
     "Weinberg 1979": "10.1016/0378-4371(79)90223-1", "Goroff-Sagnotti 1986": "10.1016/0550-3213(86)90193-8",
     "Barbour-Bertotti 1982": "10.1098/rspa.1982.0102", "Page-Wootters 1983": "10.1103/PhysRevD.27.2885",
     "Rovelli-Smolin 1990": "10.1016/0550-3213(90)90019-A", "Kingsbury-Rayner 1971": "10.1049/el:19710039",
     "Sasakura 1991": "10.1142/S0217732391003055", "Ambrose-Singer 1953": "10.1090/S0002-9947-1953-0063739-1"}
for k, doi in D.items():
    ab, src = "", ""
    q = urllib.parse.quote(doi)
    for name, url in [("crossref", "https://api.crossref.org/works/" + q),
                      ("semanticscholar", "https://api.semanticscholar.org/graph/v1/paper/DOI:" + q + "?fields=abstract,title"),
                      ("openalex", "https://api.openalex.org/works/doi:" + q)]:
        try:
            j = json.loads(get(url, 30))
            if "message" in j: ab = j["message"].get("abstract", "")
            elif j.get("abstract_inverted_index"):
                ab = " ".join(w for _, w in sorted((p, w) for w, ps in j["abstract_inverted_index"].items() for p in ps))
            else: ab = j.get("abstract") or ""
        except Exception:
            ab = ""
        if ab: src = name; break
        time.sleep(1)
    out += [f"## {k} | {doi} | source: {src or 'none'}", " ".join(re.sub(r"<[^>]+>", "", ab).split()) or "(no abstract found)", ""]

p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "new_external_references_abstracts_and_key_passages_v1_20261228.txt")
open(p, "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(l for l in out if l.startswith(("--", "   |", "## ", "==="))))
