#!/usr/bin/env python3
"""note の編集画面の本文と note 用の原稿（md）を、本文をファイルに落とさずに突き合わせる。

ブラウザが本文のダウンロードを止めるときに使う。原稿を、もう 1 本の比較プログラム
（compare_note_editor_dump_with_note_manuscript_text_part4_20261231.py）と同じ決まりで正規化し、
200 文字（UTF-16 の単位）ごとの塊のハッシュ（FNV-1a 32 ビット）の並びを作る。
その並びを埋め込んだ JavaScript を書き出し、編集画面で実行すると、画面の本文に見つからない塊の番号と、
塊のあいだで画面にだけある文字が返る。

使い方:
  python3 この.py js <原稿の md> <書き出す js>          … 画面で実行する JavaScript を作る
  python3 この.py show <原稿の md> <塊の番号> [...]      … 見つからなかった塊の、原稿の文字を表示する
  末尾に --chunk=1000 を付けると、塊の長さを変えられる（js と show で同じ値にする）。
"""
import json, re, sys
from pathlib import Path

N = 200
if len(sys.argv) > 2 and sys.argv[-1].startswith("--chunk="):   # 長い記事では塊を大きくして、ハッシュの数を減らす
    N = int(sys.argv.pop().split("=")[1])


def normalized(md_path):
    out, code = [], False
    for l in Path(md_path).read_text(encoding="utf-8").split("\n")[1:]:
        if l.strip() == "```":
            code = not code
            continue
        if not code:
            if l.strip() == "---":
                continue
            head = re.match(r"^#{2,3} ", l)
            l = re.sub(r"^#{2,3} ", "", l)
            l = re.sub(r"^\s*- ", "", l)
            if not head:
                l = re.sub(r"^(\s*)\d+\. ", r"\1", l)
            l = re.sub(r"^(\s*\d+)\\\. ", r"\1. ", l)
            l = l.replace("**", "")
        out.append(l)
    return re.sub(r"[\s\u3000\u200b]+", "", "\n".join(out))


def units(s):
    b = s.encode("utf-16-le")
    return [int.from_bytes(b[i:i + 2], "little") for i in range(0, len(b), 2)]


def fnv(u):
    h = 0x811C9DC5
    for c in u:
        h ^= c
        h = (h * 0x01000193) & 0xFFFFFFFF
    return h


def chunks(md_path):
    u = units(normalized(md_path))
    return u, [u[i:i + N] for i in range(0, len(u), N)]


JS = r"""
(() => {
  const H = __HASHES__, N = __N__, TOTAL = __TOTAL__;
  const c = document.querySelector('.ProseMirror').cloneNode(true);
  c.querySelectorAll('figcaption').forEach(x => x.remove());
  const b = c.textContent.replace(/[\s\u3000\u200b]+/g, '');
  const fnv = (s, i, n) => { let h = 0x811C9DC5; for (let k = i; k < i + n && k < s.length; k++) { h ^= s.charCodeAt(k); h = Math.imul(h, 0x01000193) >>> 0; } return h; };
  let pos = 0; const miss = [], extra = [];
  for (let i = 0; i < H.length; i++) {
    const n = Math.min(N, TOTAL - i * N); let found = -1;
    for (let off = pos; off <= pos + 3000 && off + n <= b.length; off++) { if (fnv(b, off, n) === H[i]) { found = off; break; } }
    if (found < 0) { miss.push(i); continue; }
    if (found > pos && (miss.length === 0 || miss[miss.length - 1] !== i - 1)) extra.push([i, b.slice(pos, found).slice(0, 80)]);
    pos = found + n;
  }
  const clean = s => s.replace(/[?=%&]/g, '_');
  return JSON.stringify({manuscript: TOTAL, screen: b.length, chunks: H.length, miss: miss, extra: extra.map(e => [e[0], clean(e[1])]), tail: clean(b.slice(pos).slice(0, 80))});
})()
"""

if sys.argv[1] == "js":
    u, cs = chunks(sys.argv[2])
    js = JS.replace("__HASHES__", json.dumps([fnv(c) for c in cs])).replace("__N__", str(N)).replace("__TOTAL__", str(len(u)))
    Path(sys.argv[3]).write_text(js, encoding="utf-8")
    print("原稿:", len(u), "塊:", len(cs), "書き出し:", sys.argv[3], len(js), "文字")
elif sys.argv[1] == "show":
    u, cs = chunks(sys.argv[2])
    for k in sys.argv[3:]:
        c = cs[int(k)]
        print(k, "|", b"".join(x.to_bytes(2, "little") for x in c).decode("utf-16-le"))
