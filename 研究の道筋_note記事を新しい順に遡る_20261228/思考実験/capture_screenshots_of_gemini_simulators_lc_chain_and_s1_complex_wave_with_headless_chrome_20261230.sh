#!/bin/zsh
# Gemini が作ったシミュレータ 2 本（HTML）の起動直後の画面を、ヘッドレスの Chrome で png に撮る。
# 使い方：このフォルダで  zsh capture_screenshots_of_gemini_simulators_lc_chain_and_s1_complex_wave_with_headless_chrome_20261230.sh
cd "$(dirname "$0")"
CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
shot() {  # $1 = html, $2 = png, $3 = 幅, $4 = 高さ
  "$CHROME" --headless=new --disable-gpu --hide-scrollbars --force-device-scale-factor=1.5 \
    --window-size=$3,$4 --virtual-time-budget=6000 \
    --screenshot="$PWD/$2" "file://$PWD/$1" 2>/dev/null
}
shot "LC連鎖振動回路_離散位相の進行波シミュレータ_Gemini作成_20261230.html" \
     "図_LC連鎖振動回路シミュレータの起動直後の画面_連続正弦波駆動_周波数比0.45_整合終端_20261230.png" 1500 1250
shot "S1大円上の複素波シミュレータ_実効半径Reffと位相ゲージの比較_Gemini作成_20261230.html" \
     "図_S1大円上の複素波シミュレータの起動直後の画面_並列比較_定常波_振幅比0.42_n2_20261230.png" 1500 900
ls -l 図_*シミュレータ*.png
