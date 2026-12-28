# -*- coding: utf-8 -*-
"""Look up, in Crossref, the bibliographic data of the external references that the thought experiment
paper would cite for the first time (not yet cited in the author's earlier papers).
Input: the list CANDIDATES below (written from memory; that is why it is checked).
Output: results/new_external_reference_candidates_crossref_lookup_v1_20261228.tsv (best match of each query)
No personal data is sent; the User-Agent is a generic client name.
"""
import json, sys, time, urllib.parse, urllib.request, datetime, os

CANDIDATES = [
    ("Einstein1916", "Einstein Die Grundlage der allgemeinen Relativitätstheorie Annalen der Physik 1916"),
    ("WuYang1975", "Wu Yang Concept of nonintegrable phase factors and global formulation of gauge fields Phys Rev D 1975"),
    ("AharonovBohm1959", "Aharonov Bohm Significance of electromagnetic potentials in the quantum theory Phys Rev 1959"),
    ("AmbroseSinger1953", "Ambrose Singer A theorem on holonomy Trans Amer Math Soc 1953"),
    ("tHooftVeltman1974", "'t Hooft Veltman One-loop divergencies in the theory of gravitation 1974"),
    ("GoroffSagnotti1986", "Goroff Sagnotti The ultraviolet behavior of Einstein gravity Nuclear Physics B 1986"),
    ("Weinberg1979", "Weinberg Phenomenological Lagrangians Physica A 1979"),
    ("Donoghue1994", "Donoghue General relativity as an effective field theory: the leading quantum corrections Phys Rev D 1994"),
    ("BarbourBertotti1982", "Barbour Bertotti Mach's principle and the structure of dynamical theories Proc R Soc 1982"),
    ("PageWootters1983", "Page Wootters Evolution without evolution: dynamics described by stationary observables Phys Rev D 1983"),
    ("Rovelli1996", "Rovelli Relational quantum mechanics Int J Theor Phys 1996"),
    ("RovelliSmolin1990", "Rovelli Smolin Loop space representation of quantum general relativity Nuclear Physics B 1990"),
    ("Wigner1960", "Wigner The unreasonable effectiveness of mathematics in the natural sciences 1960"),
    ("Litvinov2007", "Litvinov Maslov dequantization, idempotent and tropical mathematics: a brief introduction J Math Sci 2007"),
    ("KingsburyRayner1971", "Kingsbury Rayner Digital filtering using logarithmic arithmetic Electronics Letters 1971"),
    ("Sasakura1991", "Sasakura Tensor model for gravity and orientability of manifold Mod Phys Lett A 1991"),
    ("Sasakura2012", "Sasakura Canonical tensor models with local time Int J Mod Phys A 2012"),
]

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "..", "results", "new_external_reference_candidates_crossref_lookup_v1_20261228.tsv")
    rows = ["key\tquery\tcrossref_authors\tcrossref_title\tcontainer\tvolume\tpage\tyear\tdoi\tscore"]
    for key, q in CANDIDATES:
        url = "https://api.crossref.org/works?rows=1&query.bibliographic=" + urllib.parse.quote(q)
        req = urllib.request.Request(url, headers={"User-Agent": "reference-check-script/1.0"})
        try:
            it = json.load(urllib.request.urlopen(req, timeout=40))["message"]["items"][0]
            au = "; ".join((a.get("family", "") + " " + a.get("given", "")).strip() for a in it.get("author", []))
            yr = (it.get("issued", {}).get("date-parts") or [[""]])[0][0]
            rows.append("\t".join(str(x) for x in [key, q, au, (it.get("title") or [""])[0],
                        (it.get("container-title") or [""])[0], it.get("volume", ""), it.get("page", ""), yr,
                        it.get("DOI", ""), it.get("score", "")]))
        except Exception as e:
            rows.append(f"{key}\t{q}\tERROR {e}\t\t\t\t\t\t\t")
        time.sleep(1.0)
    rows.append(f"# run {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; {len(CANDIDATES)} queries; source api.crossref.org")
    open(out, "w", encoding="utf-8").write("\n".join(rows) + "\n")
    print("\n".join(r.split("\t", 2)[0] + " | " + " | ".join(r.split("\t")[2:9]) for r in rows[1:]))

if __name__ == "__main__":
    main()
