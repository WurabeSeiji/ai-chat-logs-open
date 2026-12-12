# 三角形ループ積の状態の 3D 表示（Unity、2026-12-12）

「走行系の初期値を作るための走行」の 3 つを、N×N×N の配列のまま 3D で見るためのビューアです。

| 選択 | 表示するもの | τ |
|---|---|---|
| N = 8 | O₈ ＋ 種 (0,1,0) = 1/10000 | 0 だけ（N = 8 には前段の走行がない） |
| N = 64 | O₈⊗O₈ ＋ 種 (0,1,0) = 1/10000（512 ビット） | 0〜5,000 の 89 個（400 までは N = 512 と同じ 61 個、1,000 までは 50 歩おき、その先は 250 歩おき） |
| N = 512 | O₈⊗O₈⊗(O₈ ＋ 種 1/640000)、全区画に均一（512 ビット） | 0〜400 の 61 個 |

## 画面

- 値のあるマス (i, j, k) に球を 1 つ置く。赤がプラス、緑がマイナス。
- τ のスライダーは、状態が保存されている歩にだけ止まる。初期の選択は N = 64。Auto は初期が ON で、0.6 秒ごとに次の歩へ進む（最後の歩のあと最初に戻る）。スライダーを動かすと Auto は止まる。
- 「値の大きさの分布」の帯：横軸は d ＝「その歩の最大の |値| から何ビット下か」。左端が最大。色の濃さはその d にあるマスの数（対数）。黄色の線がカットオフ。
- カットオフ：d がこれより大きい（＝小さい値の）マスは 3D に出さない。初期は 32 ビット。
- 球の半径 ＝（マスの間隔の半分）×（球の大きさ %）×（1 − d ÷ カットオフ）。マスの間隔は 1/N なので、基準の大きさは N = 8、64、512 で 1 : 1/8 : 1/64。
- ドラッグで回転、ホイールで拡大縮小、右ドラッグで移動。

## 読出しとしての変換（申告）

- 各歩で d ＝ log₂(その歩の最大の |x|) − log₂|x| を取る。歩ごとに最大値が違うので、歩どうしで球の大きさを比べることはできない。
- 状態ファイルには触らない。全体に共通の指数は差で消える。
- 帯の右端は 2,048 ビット。それより小さいマスは右端の升に数え、3D には出さない。
- 球の位置は配列の添字そのもの。添字を場所や距離と読む意図はない。

## 作り直し方

```
# 1. 表示用データを作る（Assets/StreamingAssets/tri_states に出る。約 340MB、Git には入れない）
python3 tools/export_states_for_unity_viewer_20261212.py

# 2. ビルドする（Builds/TriStateViewer.app ができる）
/Applications/Unity/Hub/Editor/6000.3.28f1/Unity.app/Contents/MacOS/Unity -batchmode -quit \
    -projectPath "$PWD" -executeMethod BuildViewer.Build -logFile build.log
```

入力の状態ファイル：

- N = 8：`unified_engine_v2/bigexp_v0_1/runs/n8_control_bigexp_v0_1/I1_prec512/states`
- N = 64：`unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/states`
- N = 512：`unified_engine_v2/bigexp_v0_2_sparse/runs/n512_uniform_thin_seed_tau400_20261210/run_p512/states`

各歩の入力の sha256 は `tri_states/n<N>/index.json` に記録される。

ファイル：`Assets/Scripts/TriStateViewer.cs`（表示）、`Assets/Resources/TriPointSphere.shader`（球）、`Assets/Editor/BuildViewer.cs`（ビルド）、`tools/export_states_for_unity_viewer_20261212.py`（変換）。

動作確認用に、画面を 1 枚保存して終了する起動方法がある：
`Builds/TriStateViewer.app/Contents/MacOS/TriStateViewer --shot out.png --n 64 --tau 100`
