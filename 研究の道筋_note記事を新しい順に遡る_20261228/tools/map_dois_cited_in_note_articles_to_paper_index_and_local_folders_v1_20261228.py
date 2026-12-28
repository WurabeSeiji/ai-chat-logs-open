#!/usr/bin/env python3
"""note の記事が引いている Zenodo の DOI を、論文目録 PAPERS_ja.md の項目（題名・公開日・フォルダ）に対応づける。

入力: results/sel.json, results/txt/*.txt, リポジトリ直下の PAPERS_ja.md
出力: results/cited_papers_by_article_v1_20261228.json と .md
使い方: python3 tools/<this>.py   （作業フォルダ直下で実行。ネットワークは使わない）
"""
import json, re, os, sys, urllib.parse
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
repo = os.path.dirname(here)
papers = {}   # doi(数字) -> dict
cur_sec = None
lines = open(os.path.join(repo, 'PAPERS_ja.md'), encoding='utf-8').read().split('\n')
i = 0
while i < len(lines):
    L = lines[i]
    if L.startswith('## '):
        cur_sec = L[3:].strip()
    m = re.match(r'^(\d+)\. \*\*(.*)\*\*', L)
    if m:
        ent = {'section': cur_sec, 'no': int(m.group(1)), 'title_ja': m.group(2), 'title_en': '', 'date': '', 'folder': '', 'version_doi': '', 'concept_doi': ''}
        j = i + 1
        block = []
        while j < len(lines) and not re.match(r'^\d+\. \*\*', lines[j]) and not lines[j].startswith('## '):
            block.append(lines[j]); j += 1
        if block:
            ent['title_en'] = block[0].strip()
        b = '\n'.join(block)
        mm = re.search(r'DOI \[(10\.5281/zenodo\.\d+)\]', b)
        if mm: ent['version_doi'] = mm.group(1)
        mm = re.search(r'Concept \[(10\.5281/zenodo\.\d+)\]', b)
        if mm: ent['concept_doi'] = mm.group(1)
        mm = re.search(r'· (\d{4}-\d{2}-\d{2}) ·', b)
        if mm: ent['date'] = mm.group(1)
        mm = re.search(r'フォルダ: \[([^\]]*)\]\(([^)]*)\)', b)
        if mm:
            ent['folder'] = urllib.parse.unquote(mm.group(2)).split('/tree/main/')[-1]
        for d in (ent['version_doi'], ent['concept_doi']):
            if d: papers[d] = ent
        i = j
        continue
    i += 1
sel = json.load(open(os.path.join(here, 'results', 'sel.json'), encoding='utf-8'))
out = []
n_hit = n_miss = 0
for date, key, n, title in sel:
    t = open(os.path.join(here, 'results', 'txt', f'{date}_{key}.txt'), encoding='utf-8').read()
    dois = []
    for d in re.findall(r'10\.5281/zenodo\.\d+', t):
        if d not in dois: dois.append(d)
    items = []
    for d in dois:
        e = papers.get(d)
        if e: n_hit += 1
        else: n_miss += 1
        items.append({'doi': d, 'in_index': bool(e), **({k: e[k] for k in ('section', 'no', 'title_ja', 'date', 'folder')} if e else {})})
    out.append({'date': date, 'key': key, 'title': title, 'cited': items})
json.dump(out, open(os.path.join(here, 'results', 'cited_papers_by_article_v1_20261228.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
with open(os.path.join(here, 'results', 'cited_papers_by_article_v1_20261228.md'), 'w', encoding='utf-8') as f:
    f.write('# note の記事が引いている論文（DOI）と、論文目録・フォルダの対応\n\n自動生成。目録に無い DOI は「目録に無し」と書く。\n\n')
    for a in out:
        f.write(f"## {a['date']}　{a['title']}\n\n")
        if not a['cited']:
            f.write('- （DOI の記載なし）\n')
        for c in a['cited']:
            if c['in_index']:
                f.write(f"- {c['doi']}　{c['date']}　{c['title_ja']}　〔{c['folder']}〕\n")
            else:
                f.write(f"- {c['doi']}　目録に無し\n")
        f.write('\n')
print('papers in index (doi keys):', len(papers), ' articles:', len(out), ' cited found:', n_hit, ' not in index:', n_miss)
