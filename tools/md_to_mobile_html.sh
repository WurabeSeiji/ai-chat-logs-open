#!/bin/zsh
# md をスマホで読める 1 枚の HTML にする（数式は MathML、図は埋め込み、表は横スクロール）。
# 使い方: tools/md_to_mobile_html.sh 入力.md 出力.html
set -e
in="$1"; out="$2"
[ -f "$in" ] || { echo "入力がありません: $in"; exit 1; }
css=$(mktemp -t mobilecss).html
cat > "$css" <<'CSS'
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
html{-webkit-text-size-adjust:100%}
body{font-family:-apple-system,"Hiragino Sans","Noto Sans JP",sans-serif;font-size:17px;line-height:1.85;
 max-width:46em;margin:0 auto;padding:14px 16px 60px;color:#1c1c1e;background:#fff;word-break:break-word}
h1{font-size:1.3em;line-height:1.45;margin:.4em 0}
h2{font-size:1.15em;line-height:1.5;margin-top:2em;padding-top:.6em;border-top:1px solid #d0d0d5}
h3{font-size:1.05em;margin-top:1.6em}
img{max-width:100%;height:auto;display:block;margin:1em auto}
.tablewrap{overflow-x:auto;-webkit-overflow-scrolling:touch;margin:1em 0;border:1px solid #d0d0d5;border-radius:6px}
table{border-collapse:collapse;font-size:.86em;white-space:nowrap;min-width:100%}
th,td{border-bottom:1px solid #e3e3e8;padding:6px 10px;vertical-align:top}
th{background:#f2f2f7;text-align:left}
math[display="block"]{display:block;overflow-x:auto;overflow-y:hidden;padding:.5em 0;max-width:100%}
math{font-size:1.02em}
code{font-family:ui-monospace,Menlo,monospace;font-size:.86em;background:#f2f2f7;padding:1px 4px;border-radius:4px;word-break:break-all}
hr{border:0;border-top:1px solid #d0d0d5;margin:2em 0}
li{margin:.5em 0}
ul,ol{padding-left:1.3em}
@media (prefers-color-scheme:dark){body{background:#111;color:#e8e8ea}th{background:#222}code{background:#222}
 th,td{border-color:#333}.tablewrap,h2,hr{border-color:#333}img{background:#fff}}
</style>
CSS
tmp=$(mktemp -t mobilehtml).html
( cd "$(dirname "$in")" && pandoc "$(basename "$in")" -f markdown+hard_line_breaks -t html5 --standalone --mathml \
    --embed-resources --metadata pagetitle="$(basename "$in" .md)" --metadata lang=ja -H "$css" -o "$tmp" )
python3 - "$tmp" "$out" <<'PY'
import re,sys
s=open(sys.argv[1],encoding='utf-8').read()
s=re.sub(r'<table', '<div class="tablewrap"><table', s)
s=s.replace('</table>','</table></div>')
open(sys.argv[2],'w',encoding='utf-8').write(s)
PY
rm -f "$css" "$tmp"
ls -la "$out"
