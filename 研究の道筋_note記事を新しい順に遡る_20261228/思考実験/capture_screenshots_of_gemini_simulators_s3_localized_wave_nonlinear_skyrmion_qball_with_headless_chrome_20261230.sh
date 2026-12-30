#!/bin/zsh
# Gemini が作った S³ のシミュレータ 5 本（HTML）の起動直後の画面を、ヘッドレスの Chrome で png に撮る。
# 使い方：このフォルダで  zsh capture_screenshots_of_gemini_simulators_s3_localized_wave_nonlinear_skyrmion_qball_with_headless_chrome_20261230.sh
cd "$(dirname "$0")"
CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
shot() {  # $1 = html, $2 = png, $3 = 幅, $4 = 高さ
  "$CHROME" --headless=new --disable-gpu --hide-scrollbars --force-device-scale-factor=1.5 \
    --window-size=$3,$4 --virtual-time-budget=6000 \
    --screenshot="$PWD/$2" "file://$PWD/$1" 2>/dev/null
}
shot "S3局在定常波シミュレータ_次数0から8_複素係数9個_Gemini作成_20261230.html" \
     "図_S3局在定常波シミュレータの起動直後の画面_熱核局在_次数0から8_20261230.png" 1500 1000
shot "S3上の局在定常波_ユークリッド空間への写像ビューア_Gemini作成_20261230.html" \
     "図_S3上の局在定常波の写像ビューアの起動直後の画面_並列比較_熱核局在_20261230.png" 1500 900
shot "S3局在定常波_3D高さ表現と側波帯の比較ビューア_Gemini作成_20261230.html" \
     "図_S3局在定常波の3D高さ表現と側波帯の比較ビューアの起動直後の画面_デルタ打ち切り_N8_20261230.png" 1500 1000
shot "S3非線形定常波シミュレータ_曲率半径Rの変動とゲージの歪み_見かけの倍音と意図的倍音_Gemini作成_20261230.html" \
     "図_S3非線形定常波シミュレータの起動直後の画面_単一AとBのパリティ対比_振幅比0.52_20261230.png" 1500 1320
shot "S3スカーミオンとS3Qボールの時間発展シミュレータ_Gemini作成_20261230.html" \
     "図_S3スカーミオンとS3Qボールの時間発展シミュレータの起動直後の画面_20261230.png" 1500 1100
ls -l 図_S3*.png
