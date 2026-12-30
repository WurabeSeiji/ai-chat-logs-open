// Gemini が作った HTML（タブつきのワークベンチ）を、ヘッドレスの Chrome で実際に動かして確かめる。2026-12-31
//
//   - ページを開き、JavaScript の例外とコンソールのエラーを全部集める
//   - タブ（.tab-btn）を 1 つずつ押し、少し走らせてから画面を png に撮る
//   - タブごとに、キャンバスに何か描かれているか（全部同じ色でないか）を数える
//
// 使い方（このフォルダで）:
//   node run_gemini_workbench_html_in_headless_chrome_click_every_tab_collect_errors_and_screenshots_20261231.mjs <html> <出力フォルダ> [幅] [高さ] [待ち秒]
// 出力: <出力フォルダ>/tab1.png … と、標準出力に結果の JSON
// 必要なもの: Google Chrome、Node 22 以上（組み込みの WebSocket と fetch を使う。追加のパッケージは不要）

import { spawn } from 'node:child_process';
import { mkdirSync, writeFileSync, mkdtempSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const [html, outDir, W = '1500', H = '1100', WAIT = '4'] = process.argv.slice(2);
if (!html || !outDir) { console.error('使い方: node この.mjs <html> <出力フォルダ> [幅] [高さ] [待ち秒]'); process.exit(1); }
mkdirSync(outDir, { recursive: true });
const CHROME = '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome';
const PORT = 9300 + Math.floor(Math.random() * 500);
const profile = mkdtempSync(join(tmpdir(), 'chrome_run_'));
const chrome = spawn(CHROME, ['--headless=new', '--disable-gpu', '--hide-scrollbars', `--remote-debugging-port=${PORT}`,
  `--user-data-dir=${profile}`, `--window-size=${W},${H}`, '--force-device-scale-factor=1.5', 'about:blank'], { stdio: 'ignore' });
const sleep = ms => new Promise(r => setTimeout(r, ms));

async function target() {
  for (let i = 0; i < 50; i++) {
    try {
      const list = await (await fetch(`http://127.0.0.1:${PORT}/json`)).json();
      const page = list.find(t => t.type === 'page');
      if (page) return page.webSocketDebuggerUrl;
    } catch { /* まだ起動していない */ }
    await sleep(200);
  }
  throw new Error('Chrome につながらない');
}

const ws = new WebSocket(await target());
await new Promise(r => ws.addEventListener('open', r));
let id = 0;
const waiting = new Map();
const errors = [];
ws.addEventListener('message', ev => {
  const m = JSON.parse(ev.data);
  if (m.id && waiting.has(m.id)) { waiting.get(m.id)(m.result ?? m); waiting.delete(m.id); return; }
  if (m.method === 'Runtime.exceptionThrown') errors.push('例外: ' + (m.params.exceptionDetails.exception?.description || m.params.exceptionDetails.text).slice(0, 300));
  if (m.method === 'Runtime.consoleAPICalled' && m.params.type === 'error') errors.push('console.error: ' + m.params.args.map(a => a.value ?? a.description ?? '').join(' ').slice(0, 300));
  if (m.method === 'Log.entryAdded' && m.params.entry.level === 'error') errors.push('ログ: ' + m.params.entry.text.slice(0, 300));
});
const send = (method, params = {}) => new Promise(r => { const n = ++id; waiting.set(n, r); ws.send(JSON.stringify({ id: n, method, params })); });
const evalJs = async expr => (await send('Runtime.evaluate', { expression: expr, returnByValue: true, awaitPromise: true })).result?.value;

await send('Runtime.enable');
await send('Log.enable');
await send('Page.enable');
await send('Page.navigate', { url: pathToFileURL(resolve(html)).href });
await sleep(1500);

// キャンバスごとに、色の種類がいくつあるかを粗く数える（1 種類なら何も描かれていない）
const CANVAS_CHECK = `(() => [...document.querySelectorAll('canvas')].filter(c => c.offsetParent !== null).map(c => {
  try {
    const x = c.getContext('2d'); if (!x) return { id: c.id, note: '2d でない' };
    const d = x.getImageData(0, 0, c.width, c.height).data; const seen = new Set();
    for (let i = 0; i < d.length; i += 4 * 97) seen.add((d[i] << 16) | (d[i + 1] << 8) | d[i + 2]);
    return { id: c.id, w: c.width, h: c.height, colors: seen.size };
  } catch (e) { return { id: c.id, note: String(e).slice(0, 60) }; }
}))()`;

const tabs = await evalJs(`[...document.querySelectorAll('.tab-btn')].map(b => b.textContent.trim())`);
const result = { html, title: await evalJs('document.title'), tabs: [] };
for (let i = 0; i < Math.max(1, tabs.length); i++) {
  if (tabs.length) await evalJs(`document.querySelectorAll('.tab-btn')[${i}].click()`);
  await sleep(Number(WAIT) * 1000);
  const before = errors.length;
  const canv = await evalJs(CANVAS_CHECK);
  const nan = await evalJs(`(document.body.innerText.match(/NaN|undefined|Infinity/g) || []).length`);
  const shot = await send('Page.captureScreenshot', { format: 'png' });
  const png = join(outDir, `tab${i + 1}.png`);
  writeFileSync(png, Buffer.from(shot.data, 'base64'));
  result.tabs.push({ tab: tabs[i] || '(タブなし)', png, canvases: canv, 'NaN・undefined・Infinity の表示': nan, 'このタブで増えたエラー': errors.length - before });
}
result.errors = errors;
console.log(JSON.stringify(result, null, 1));
ws.close();
chrome.kill();
