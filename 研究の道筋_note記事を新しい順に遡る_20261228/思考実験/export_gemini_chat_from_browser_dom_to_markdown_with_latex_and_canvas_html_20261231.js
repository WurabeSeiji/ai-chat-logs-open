// Gemini のチャット（gemini.google.com/app/<id>）を、ブラウザの中で md に書き出す。2026-12-31
//
// 使い方（Claude Code がブラウザ操作の道具でページの中に流し込む。開発者ツールのコンソールに貼っても動く）
//   1. チャットを開く。
//   2. 過去の発言を全部読み込ませる。1 回に 10 往復ずつしか出ない。
//      プログラムからのスクロール（scrollTop = 0）では途中で止まるので、
//      先頭の発言を画面に出してから、実際のマウスホイールで上へ送り、4 秒待つ。往復の数が増えなくなるまで繰り返す。
//        document.querySelector('user-query').scrollIntoView({block: 'center'})
//        document.querySelectorAll('user-query').length      // 増えなくなったら先頭まで来ている
//   3. 下の exportChat('題') を実行する。md がダウンロードフォルダに落ちる。
//   4. Gemini が作った HTML（キャンバス）は、チャットの中の「開く」→「コード」を押してから exportCanvas('名前.html')。
//
// 注意
//   - 画面に出ていない回答は innerText が空になる。textContent と data-math 属性から読む。
//   - 数式は KaTeX の見た目ではなく、data-math 属性の LaTeX をそのまま取る（inline は $…$、独立した式は $$…$$）。
//   - 著者の発言は .query-text-line の行をつなぐ（user-query の textContent は読み上げ用の文と二重になる）。

function inl(el) {            // 行の中身（太字・斜体・コード・数式）
  let o = '';
  for (const c of el.childNodes) {
    if (c.nodeType === 3) { o += c.data.replace(/\s+/g, ' '); continue; }
    if (c.nodeType !== 1) continue;
    const dm = c.getAttribute('data-math');
    if (dm !== null) { o += c.classList.contains('math-block') ? '\n\n$$' + dm.trim() + '$$\n\n' : '$' + dm.trim() + '$'; continue; }
    const t = c.tagName;
    if (/^(SCRIPT|STYLE|BUTTON|MAT-ICON|SOURCES-CAROUSEL-INLINE|SOURCE-FOOTNOTE)$/.test(t)) continue;
    if (t === 'BR') { o += '\n'; continue; }
    if (t === 'STRONG' || t === 'B') { const s = inl(c).trim(); o += s ? '**' + s + '**' : ''; continue; }
    if (t === 'EM' || t === 'I') { const s = inl(c).trim(); o += s ? '*' + s + '*' : ''; continue; }
    if (t === 'CODE') { o += '`' + c.textContent + '`'; continue; }
    o += inl(c);
  }
  return o;
}

function blk(el, ind) {       // 段落・見出し・箇条書き・表・コード
  let o = '';
  ind = ind || '';
  for (const c of el.childNodes) {
    if (c.nodeType === 3) { const s = c.data.replace(/\s+/g, ' '); if (s.trim()) o += ind + s.trim() + '\n\n'; continue; }
    if (c.nodeType !== 1) continue;
    const t = c.tagName;
    const dm = c.getAttribute('data-math');
    if (dm !== null) { o += ind + '$$' + dm.trim() + '$$\n\n'; continue; }
    if (/^(SCRIPT|STYLE|BUTTON|MAT-ICON|SOURCES-CAROUSEL-INLINE|SOURCE-FOOTNOTE)$/.test(t)) continue;
    if (t === 'IMMERSIVE-ENTRY-CHIP') {
      const ti = (c.querySelector('[data-test-id="artifact-text"], .title, h3') || c).textContent.replace(/\s+/g, ' ').replace(/開く\s*$/, '').trim();
      o += ind + '（Gemini が HTML を作成：' + ti + '）\n\n';
      continue;
    }
    if (/^H[1-6]$/.test(t)) { o += ind + '#'.repeat(Math.min(6, +t[1] + 1)) + ' ' + inl(c).trim() + '\n\n'; continue; }
    if (t === 'P') { const s = inl(c).trim(); if (s) o += s.split('\n').map(x => ind + x).join('\n') + '\n\n'; continue; }
    if (t === 'UL' || t === 'OL') {
      let k = +(c.getAttribute('start') || 1);
      for (const li of c.children) {
        if (li.tagName !== 'LI') continue;
        const mark = t === 'UL' ? '- ' : (k++) + '. ';
        o += ind + mark + blk(li, ind + '  ').replace(/^\s+/, '').replace(/\n+$/, '') + '\n';
      }
      o += '\n';
      continue;
    }
    if (t === 'TABLE') {
      const rows = [...c.querySelectorAll('tr')].map(r => [...r.children].map(x => inl(x).replace(/\n+/g, ' ').replace(/\|/g, '\\|').trim()));
      if (rows.length) {
        o += ind + '| ' + rows[0].join(' | ') + ' |\n' + ind + '|' + rows[0].map(() => '---').join('|') + '|\n';
        for (const r of rows.slice(1)) o += ind + '| ' + r.join(' | ') + ' |\n';
        o += '\n';
      }
      continue;
    }
    if (t === 'PRE') { o += ind + '```\n' + c.textContent.replace(/\n$/, '') + '\n```\n\n'; continue; }
    if (t === 'CODE-BLOCK') { const pre = c.querySelector('pre,code'); o += ind + '```\n' + (pre ? pre.textContent : c.textContent).replace(/\n$/, '') + '\n```\n\n'; continue; }
    if (t === 'HR') { o += ind + '---\n\n'; continue; }
    if (t === 'BLOCKQUOTE') { o += blk(c, ind + '> '); continue; }
    if (/^(STRONG|B|EM|I|CODE|SPAN|A|SUP|SUB)$/.test(t)) { const s = inl({ childNodes: [c] }).trim(); if (s) o += ind + s + '\n\n'; continue; }
    o += blk(c, ind);
  }
  return o;
}

function download(name, text) {
  const b = new Blob([text], { type: 'text/plain;charset=utf-8' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(b);
  a.download = name;
  document.body.appendChild(a);
  a.click();
  a.remove();
}

function exportChat(title, fileName) {
  const u = [...document.querySelectorAll('user-query')];
  const m = [...document.querySelectorAll('model-response')];
  let md = '# ' + title + '\n\n';
  for (let i = 0; i < u.length; i++) {
    const lines = [...u[i].querySelectorAll('.query-text-line')];
    const q = lines.length ? lines.map(l => l.textContent.trim()).join('\n') : (u[i].querySelector('.query-text') || u[i]).textContent.trim();
    const a = m[i].querySelector('message-content .markdown') || m[i].querySelector('.markdown') || m[i];
    md += '## ' + (i + 1) + '\n\n**著者**\n\n' + q.replace(/\n{3,}/g, '\n\n').trim() + '\n\n**Gemini**\n\n' + blk(a).replace(/\n{3,}/g, '\n\n').trim() + '\n\n---\n\n';
  }
  download(fileName, md);
  return { turns: u.length, chars: md.length };
}

function exportCanvas(fileName) {   // 「開く」→「コード」を押して、エディタが出ている状態で呼ぶ
  const v = window.monaco.editor.getModels()[0].getValue();
  download(fileName, v);
  return { chars: v.length, head: v.slice(0, 15), tail: v.trim().slice(-7) };
}

// 2026-12-31 に実行したもの:
//   exportChat('Gemini との会話の書き出し：ノートの精読分析（2026-12-30〜31、52 往復）', 'gemini_chat_note_reading_analysis_export_20261231.md')
//   exportCanvas('emergent_gravity_workbench.html')     // 43 番目の回答のキャンバス
//   exportCanvas('photon_zigzag_workbench.html')        // 52 番目の回答のキャンバス
