#!/usr/bin/env python3
"""note の編集画面の本文のうち、原稿（md）の 2 つの版のあいだで変わったブロックだけを差し替える JavaScript を作る。2026-12-31

全文を貼り直すと図とリンクを入れ直すことになるので、変わった注釈の枠（コードブロック）と、
変わった行（見出し、箇条書き、段落）だけを、編集画面（ProseMirror）の中で置き換える。

やり方:
  1. 古い版（git の HEAD に入っている原稿）と新しい版（作業ツリーの原稿）を、
     「コードブロック 1 個」か「行 1 本」の並びに分け、difflib で変わった所を取り出す。
     古い側と新しい側が同じ個数で対応する所だけを扱う。個数が違う所は、差し替えではなく
     「あとに足す行」として、直前の行の差し替えにつなげる（新しい行は、直前の行と同じ種類のブロックとして足す）。
  2. JavaScript は、編集画面の文書を歩いて、古い文字と一致するブロック（空白の違いは無視）を探す。
     mode が "check" のときは、項目ごとに「一致した数」「新しい文字がすでに入っている数」を返すだけで、何も変えない。
     mode が "apply" のときは、全部の項目が「古い文字がちょうど 1 か所、または新しい文字がすでに 1 か所」のときだけ、
     1 つの操作でまとめて差し替える。すでに新しい文字になっている項目は触らない（二重の編集を避ける）。

使い方:
  python3 この.py <原稿の md（作業ツリー）> <書き出す js> [--rev=HEAD]
  python3 この.py find_view   … 編集画面で最初に 1 回実行する JavaScript（view を window.__pmView に入れる）を表示する
  書き出した js を編集画面で実行し、続けて window.__patch("check") か window.__patch("apply") を呼ぶ。
"""
import difflib, json, re, subprocess, sys
from pathlib import Path


def units(text):
    """原稿を (種類, 文字) の並びに分ける。種類は code（``` の枠 1 個）か line（1 行）。空行と区切り線は入れない。"""
    out, cur = [], None
    for l in text.replace("\r\n", "\n").split("\n")[1:]:   # 1 行目は題
        if l.strip() == "```":
            if cur is None:
                cur = []
            else:
                out.append(("code", "\n".join(cur)))
                cur = None
        elif cur is not None:
            cur.append(l)
        elif l.strip() and l.strip() != "---":
            out.append(("line", l))
    return out


def shown(kind, s):
    """編集画面でそのブロックの文字として見える形にする（行頭の記号と太字の記号を取る）。"""
    if kind == "code":
        return s
    s = re.sub(r"^#{2,3} ", "", s)
    s = re.sub(r"^\s*- ", "", s)
    s = re.sub(r"^(\s*)\d+\. ", r"\1", s)
    return s.replace("**", "")


def segments(kind, s):
    """行を [文字, 太字かどうか] の並びにする（** で挟まれた所が太字）。枠は太字なしの 1 つ。"""
    if kind == "code":
        return [[s, False]]
    s = re.sub(r"^#{2,3} ", "", s)
    s = re.sub(r"^\s*- ", "", s)
    s = re.sub(r"^(\s*)\d+\. ", r"\1", s)
    parts = s.split("**")
    assert len(parts) % 2 == 1, ("太字の記号が対になっていない", s[:40])
    return [[t, i % 2 == 1] for i, t in enumerate(parts) if t]


def main():
    rev = "HEAD"
    args = [a for a in sys.argv[1:] if not a.startswith("--rev=")]
    for a in sys.argv[1:]:
        if a.startswith("--rev="):
            rev = a.split("=", 1)[1]
    md, out_js = Path(args[0]).resolve(), Path(args[1])
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=md.parent, capture_output=True, text=True).stdout.strip()
    rel = str(md.relative_to(Path(top).resolve()))
    old = subprocess.run(["git", "show", f"{rev}:{rel}"], cwd=top, capture_output=True, text=True, check=True).stdout
    a, b = units(old), units(md.read_text(encoding="utf-8"))
    items = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if tag == "equal":
            continue
        A, B = a[i1:i2], b[j1:j2]
        assert A and B and len(B) >= len(A), ("扱えない形の変更", tag, A[:1], B[:1])
        # 先頭から 1 対 1 に対応させ、余った新しい行は最後の対応の「あとに足す行」にする
        for k, (ka, sa) in enumerate(A):
            kb, sb = B[k]
            assert ka == kb, ("種類が変わっている", sa[:20], sb[:20])
            extra = [shown(kx, sx) for kx, sx in B[len(A):]] if k == len(A) - 1 else []
            assert all(kx == "line" for kx, _ in B[len(A):])
            items.append({"kind": ka, "old": shown(ka, sa), "new": shown(kb, sb), "after": extra,
                          "segs": segments(kb, sb)})
    js = r"""
(() => {
  const ITEMS = __ITEMS__;
  const norm = s => s.replace(/[\s\u3000\u200b]+/g, "");
  const el = document.querySelector(".ProseMirror");
  const view = window.__pmView;   // 先に find_view の部分（下の FIND_VIEW）を実行して入れておく
  window.__patch = (mode) => {
    if (!view) return "no view";
    const doc = view.state.doc, found = ITEMS.map(() => ({old: [], neu: 0}));
    const want = ITEMS.map(it => [norm(it.old), norm(it.new)]);
    doc.descendants((node, pos) => {
      if (!node.isTextblock) return true;
      const t = norm(node.textContent);
      ITEMS.forEach((it, k) => {
        const isCode = node.type.spec.code === true || /code/i.test(node.type.name);
        if ((it.kind === "code") !== isCode) return;
        if (t === want[k][0]) found[k].old.push({pos, size: node.nodeSize, name: node.type.name});
        else if (t === want[k][1]) found[k].neu += 1;
      });
      return false;
    });
    const status = found.map(f => f.old.length + ":" + f.neu).join(" ");
    const ok = found.every(f => (f.old.length === 1 && f.neu === 0) || (f.old.length === 0 && f.neu === 1));
    if (mode !== "apply") return "check " + (ok ? "OK " : "NG ") + status;
    if (!ok) return "not applied " + status;
    let tr = view.state.tr, n = 0;
    const todo = ITEMS.map((it, k) => ({it, f: found[k]})).filter(x => x.f.old.length === 1)
                      .sort((x, y) => y.f.old[0].pos - x.f.old[0].pos);      // 後ろから直す（前の位置がずれない）
    for (const {it, f} of todo) {
      const {pos, size} = f.old[0];
      const node = tr.doc.nodeAt(pos);
      const from = pos + 1, to = pos + size - 1;
      const marks = node.firstChild ? node.firstChild.marks : [];
      const schema = view.state.schema;
      // 足す行：同じ箇条書きの項目として、この項目の直後に入れる（先に入れる。位置は後ろなのでずれない）
      if (it.after.length) {
        const $p = tr.doc.resolve(pos);
        const parent = $p.parent;                       // listItem のはず
        const after = $p.after($p.depth);
        const nodes = it.after.map(s => parent.type.create(parent.attrs, node.type.create(node.attrs, schema.text(s))));
        tr = tr.insert(after, nodes);
      }
      const boldType = schema.marks.bold || schema.marks.strong;
      const keep = marks.filter(m => m.type !== boldType);     // 太字以外の印（あれば）は残す
      const nodes = it.segs.map(([t, bold]) => schema.text(t, it.kind === "code" ? [] : (bold ? keep.concat(boldType.create()) : keep)));
      tr = tr.replaceWith(from, to, nodes);
      n += 1;
    }
    view.dispatch(tr);
    return "applied " + n + " of " + ITEMS.length;
  };
  return "ready " + ITEMS.length + " marks=" + (view ? Object.keys(view.state.schema.marks).join(",") : "") + " view=" + (view ? "yes" : "no");
})()
""".replace("__ITEMS__", json.dumps(items, ensure_ascii=False))
    out_js.write_text(js, encoding="utf-8")
    print(f"変わったブロック {len(items)} 個（枠 {sum(i['kind']=='code' for i in items)}、行 {sum(i['kind']=='line' for i in items)}、足す行 {sum(len(i['after']) for i in items)}）")
    print(f"JavaScript {len(js)} 文字 -> {out_js}")


# 編集画面で最初に 1 回実行する。note の編集画面では、ProseMirror の view は React の props（editorView）の中にある。
FIND_VIEW = r"""
(() => { const el=document.querySelector('.ProseMirror'); const isView=o=>o&&typeof o==='object'&&o.state&&o.state.doc&&typeof o.dispatch==='function'; let found=null;
const seen=new Set(); const scan=(o,d)=>{ if(found||!o||typeof o!=='object'||seen.has(o)||d>4) return; seen.add(o); if(isView(o)){found=o;return;} let keys=[]; try{keys=Object.keys(o);}catch(e){return;} for(const k of keys.slice(0,60)){ let v; try{v=o[k];}catch(e){continue;} if(v instanceof Node||v===window) continue; scan(v,d+1); if(found) return; } };
let n=el; for(let up=0; up<8 && n && !found; up++, n=n.parentElement){ for(const k of Object.keys(n)){ if(k.startsWith('__reactFiber')){ let f=n[k], hops=0; while(f&&!found&&hops<30){ scan(f.memoizedProps,0); scan(f.memoizedState,0); f=f.return; hops++; } } } }
if(found && found.dom===el){ window.__pmView=found; return 'view found'; } return 'view not found'; })()
"""


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "find_view":
        print(FIND_VIEW.strip())
        sys.exit(0)
    main()
