#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
note の記事一覧と本文を取得し、日本語の理論物理の記事を選び、
新しい順に読むための束（約 1.7 万字ずつ）を作る。

2026-12-28 に対話の中で 4 回に分けて実行した手順を、1 本にまとめたもの。
処理の中身（一覧の取り方、選び方、HTML からテキストへの直し方、束ね方）は変えていない。

使い方:
  python3 -I fetch_note_articles_and_make_reading_bundles_v1_20261228.py 作業フォルダ
  python3 -I fetch_note_articles_and_make_reading_bundles_v1_20261228.py 作業フォルダ --no-fetch

  --no-fetch を付けると、作業フォルダに既にある list_N.json と body/キー.json だけを使い、
  note へは一切問い合わせない（保存済みのデータからの再現の確認用）。

作業フォルダに作るもの:
  list_1.json 〜 list_52.json   一覧 API の応答（1 ページ 6 件）
  index.json                    [公開日時, キー, 題] を新しい順に
  body/キー.json                本文 API の応答
  txt/日付_キー.txt             題・公開日時・URL・本文（テキスト）
  sel.json                      選んだ記事 [日付, キー, 本文の字数, 題]
  chunks/c01.txt 〜             新しい順の束

外部への問い合わせ:
  https://note.com/api/v2/creators/kiharanoriaki/contents?kind=note&page=N
  https://note.com/api/v3/notes/キー
  送るのは公開ページの利用者名と記事のキーだけ。User-Agent は "Mozilla/5.0"。

選び方:
  公開日が 2026-04-01 以降、題に日本語（かな・漢字）を含み、
  下の HIST の語（戦後史などの別系列の記事の題に出る語）を含まないもの。
  2026-12-28 の実行では 300 件中 96 本、本文の合計 471,240 字。
"""
import collections
import html
import json
import os
import re
import subprocess
import sys
import time

CREATOR = "kiharanoriaki"
LAST_PAGE = 52          # 2026-12-28 の時点で 300 件（6 件 × 50 ページ）。余裕を見て 52 まで取った
SINCE = "2026-04-01"
BUNDLE_CHARS = 17000
UA = "Mozilla/5.0"
HIST = ['引揚', '国会会議録', '長白山', '香港経由', 'ベリー・スモール', '帰れなかった', '舞鶴',
        '工場を解体', '聞かれたこと', '父は最後', '隠された北朝鮮', '電波を握った', '器を作った',
        '日本地下政府', 'MiG回廊', 'バード作戦', '反共', 'CIA秘密', 'K-POP', 'AI３原則', '同じ4か月']
END_MARK = '\n\n=========== 記事の終わり ===========\n\n'


def curl(url, out):
    subprocess.run(['curl', '-s', '-A', UA, url, '-o', out], check=False)


def is_ja(s):
    return re.search(r'[\u3040-\u30ff\u4e00-\u9fff]', s) is not None


def html_to_text(b):
    t = re.sub(r'<br\s*/?>', '\n', b)
    t = re.sub(r'</(p|h\d|li|blockquote|figure|pre)>', '\n', t)
    t = re.sub(r'<h(\d)[^>]*>', lambda m: '\n' + '#' * int(m.group(1)) + ' ', t)
    t = re.sub(r'<li[^>]*>', '- ', t)
    t = re.sub(r'<[^>]+>', '', t)
    t = html.unescape(t)
    t = re.sub(r'\n{3,}', '\n\n', t)
    return t


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    no_fetch = '--no-fetch' in sys.argv
    if len(args) != 1:
        print(__doc__)
        sys.exit(2)
    work = os.path.abspath(args[0])
    for d in ('', 'body', 'txt', 'chunks'):
        os.makedirs(os.path.join(work, d), exist_ok=True)
    os.chdir(work)

    # 1. 一覧
    if not no_fetch:
        for p in range(1, LAST_PAGE + 1):
            curl(f'https://note.com/api/v2/creators/{CREATOR}/contents?kind=note&page={p}', f'list_{p}.json')
            time.sleep(0.4)
    rows = []
    for p in range(1, LAST_PAGE + 1):
        try:
            d = json.load(open(f'list_{p}.json'))['data']
        except Exception as e:
            print('一覧の読み込みに失敗', p, e)
            continue
        for c in d.get('contents', []):
            rows.append((c['publishAt'], c['key'], c['name']))
    rows = sorted(set(rows), reverse=True)
    json.dump(rows, open('index.json', 'w'), ensure_ascii=False, indent=0)
    print('一覧の件数', len(rows))

    # 2. 選ぶ
    sel = []
    for pub, key, name in rows:
        if pub < SINCE:
            continue
        if not is_ja(name):
            continue
        if any(h in name for h in HIST):
            continue
        sel.append((pub, key, name))
    print('選んだ本数', len(sel))

    # 3. 本文
    out = []
    tot = 0
    for pub, key, name in sel:
        f = f'body/{key}.json'
        if not os.path.exists(f) or os.path.getsize(f) < 500:
            if no_fetch:
                print('本文が保存されていない', key)
                continue
            curl(f'https://note.com/api/v3/notes/{key}', f)
            time.sleep(0.3)
        try:
            b = json.load(open(f))['data'].get('body') or ''
        except Exception as e:
            print('本文の読み込みに失敗', key, e)
            continue
        t = html_to_text(b)
        open(f'txt/{pub[:10]}_{key}.txt', 'w').write(
            f'# {name}\n公開: {pub}\nhttps://note.com/{CREATOR}/n/{key}\n\n' + t)
        tot += len(t)
        out.append((pub[:10], key, len(t), name))
    json.dump(out, open('sel.json', 'w'), ensure_ascii=False)
    print('本文の合計の字数', tot)
    m = collections.Counter()
    for p, k, n, nm in out:
        m[p[:7]] += n
    print('月ごとの字数', sorted(m.items()))

    # 4. 束
    idx = {r[1]: r[0] for r in rows}
    out.sort(key=lambda r: (r[0], r[1]), reverse=True)
    out.sort(key=lambda r: idx[r[1]], reverse=True)   # 公開日時の新しい順
    chunks, cur, n = [], [], 0
    for p, k, l, nm in out:
        if cur and n + l > BUNDLE_CHARS:
            chunks.append(cur)
            cur, n = [], 0
        cur.append((p, k, l, nm))
        n += l
    if cur:
        chunks.append(cur)
    for i, c in enumerate(chunks, 1):
        with open(f'chunks/c{i:02d}.txt', 'w') as f:
            for p, k, l, nm in c:
                f.write(open(f'txt/{p}_{k}.txt').read() + END_MARK)
        print(f'c{i:02d}', sum(x[2] for x in c), [x[0][5:] for x in c])


if __name__ == '__main__':
    main()
