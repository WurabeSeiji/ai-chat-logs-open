# Antigravity 連携手順（Claude Code から読む・送る・止める）

作成日：2026-12-03
対象：VS Code 拡張として動いている Antigravity（拡張 `google.google-antigravity` 1.13.0、ハブ `agy` 1.5.22）

Claude Code から Antigravity の会話を読み、チャットを送り、長時間実行を強制中断するための仕組みをまとめる。道具は同じフォルダの `agy_send.py` 1 本で、`~/agy_send.py` はそこへのシンボリックリンクである。

## 1. 仕組み

### 1.1 Antigravity の構成

- 画面側の Antigravity は、VS Code の拡張が起動するハブ（`~/.gemini/bin/agy --hub --app_data_dir=antigravity`）として動いている。
- ハブは 127.0.0.1 で待ち受けている。ポート番号と認証用トークン（csrfToken）は `~/.gemini/antigravity/daemon/hub_<ポート>.json` に書かれている。ハブを起動し直すと両方とも変わるので、スクリプトは毎回このファイルを読む。
- 画面は `LanguageServerService` という RPC を HTTP（JSON）で呼んでいる。`agy_send.py` は同じ RPC を、ヘッダー `x-codeium-csrf-token` にトークンを付けて呼ぶ。

### 1.2 ターミナルの agy では届かない

- ターミナルの `agy`（`~/.local/bin/agy`、1.5.8）は会話を `~/.gemini/antigravity-cli` に保存する。
- 画面側の会話は `~/.gemini/antigravity` にある。
- 保存場所が別なので、`agy --conversation <会話ID> -p "…"` は「trajectory not found」で拒否される（2026-12-03 に確認）。

### 1.3 データの場所

| 内容 | 場所 |
|---|---|
| 会話記録（読み取り用） | `~/.gemini/antigravity/brain/<会話ID>/.system_generated/logs/transcript.jsonl` |
| 会話の本体 | `~/.gemini/antigravity/conversations/<会話ID>.db` |
| ハブのログ | `~/.gemini/antigravity/log/cli-*.log` |
| ハブの接続情報 | `~/.gemini/antigravity/daemon/hub_<ポート>.json` |
| 実行中コマンドのログ | `~/.gemini/antigravity/brain/<会話ID>/.system_generated/tasks/task-<番号>.log` |

## 2. 使い方

```
python3 ~/agy_send.py list                       会話の一覧と状態
python3 ~/agy_send.py status [会話ID]            状態と最後の応答（省略で最新の会話）
python3 ~/agy_send.py tasks [会話ID]             実行中のコマンドの一覧
python3 ~/agy_send.py send [会話ID] "本文"       送信（省略で最新の会話）
python3 ~/agy_send.py send --wait 600 "本文"     応答が終わるまで待って表示
python3 ~/agy_send.py send --force "本文"        実行中でも送る
python3 ~/agy_send.py new "本文"                 新しい会話を作って送る
python3 ~/agy_send.py stop 会話ID                強制中断（長時間実行の中断専用）
python3 ~/agy_send.py stop --tree 会話ID         サブエージェントも含めて強制停止
```

### 2.1 送信（send）

- 送る前に会話の状態を調べる。次のどちらかに当たるときは送らずに終了する。
  - 会話が実行中（RUNNING）のとき。
  - 会話が IDLE でも、その会話のコマンドがまだ動いているとき。
- `--force` を付けたときだけ、上の確認を飛ばして送る。
- 送信には、その会話が最後に使った設定（plannerConfig とモデル）を付ける。設定を省くとハブの既定値になり、モデルが変わるおそれがある。

### 2.2 強制中断（stop）

長時間実行を止めるための専用コマンドである。会話ID の省略は認めない（取り違えを防ぐため）。次の順に実行する。

1. `CancelCascadeInvocation` でエージェントの手番を止める。
2. `ListBackgroundTasks` で、その会話の実行中コマンドを調べる。
3. コマンドが残っていれば `CancelCascadeSteps` に該当ステップ番号を渡して止める。
4. `--tree` のときは `ForceStopCascadeTree` でサブエージェントも止める。

手番の中断だけでは、実行中のコマンドは残る。1 回目のテストで、`CancelCascadeInvocation` のあとも `sleep` のプロセスが生きていた。コマンドまで止めるには 3 の手順が要る。

### 2.3 状態の読み方

- IDLE は「エージェントの手番が終わっている」という意味で、「何も動いていない」という意味ではない。長いコマンドはバックグラウンドのタスクになり、会話は IDLE のまま走り続けることがある。
- 動いているコマンドの有無は `tasks` で確かめる。

## 3. 使っている RPC

| RPC | 渡す項目 | 用途 |
|---|---|---|
| `GetAllCascadeTrajectories` | なし | 会話の一覧と状態 |
| `GetCascadeTrajectoryGeneratorMetadata` | `cascadeId` | 最後に使った設定とモデルの取得 |
| `StartCascade` | `cascadeId`、`source` | 新しい会話の作成 |
| `SendUserCascadeMessage` | `cascadeId`、`items`、`cascadeConfig` | 送信 |
| `ListBackgroundTasks` | なし | 実行中コマンドの一覧 |
| `CancelCascadeInvocation` | `cascadeId` | 手番の中断 |
| `CancelCascadeSteps` | `cascadeId`、`stepIndices` | 実行中コマンドの停止 |
| `ForceStopCascadeTree` | `conversationId` | サブエージェントも含めた停止 |

`ForceStopCascadeTree` だけ項目名が `conversationId` である。`cascadeId` で渡すと「conversation id is required」で拒否される。

## 4. 確認の記録（2026-12-03）

| 確認したこと | 結果 |
|---|---|
| ターミナルの `agy --conversation` で画面側の会話へ送信 | 届かない（trajectory not found） |
| 読み取り用 RPC で会話の一覧と状態を取得 | 取得できた |
| 新しい会話を作って送信（`new`） | Gemini 4 Neon (Medium) から「受信しました」が返った |
| `sleep 573` を走らせて `CancelCascadeInvocation` | 会話は IDLE になったが、`sleep` は残った |
| 続けて `CancelCascadeSteps`（ステップ 2） | `sleep` が止まった |
| `ForceStopCascadeTree`（`conversationId`） | 停止した会話ID が返った |
| `sleep 571` を走らせて `stop` を通しで実行 | 手番の中断とコマンドの停止が 1 回で済んだ |

まだ確かめていないこと：

- 既存の会話（作業に使っている会話）への送信。
- 送った発言と中断が、VS Code の画面のチャットにその場で表示されるかどうか。
- 実行中（RUNNING）の会話へ `--force` で送ったときの振る舞い（割り込むのか、順番待ちになるのか）。
- サブエージェントが動いている会話での `--tree` の効き方。

テストで作った会話は 3 つ残っている（`ef953683-…` 接続テスト、`5e84c274-…` 中断テスト、`2d7325a9-…` 中断テスト 2）。

## 5. 注意

- 作業中の会話へ送ると、同じファイルを二重に編集するおそれがある。送るのは会話が止まってからにする。
- `stop` と `--force` は、本人の指示があるときだけ使う。
- Antigravity の更新で RPC の名前や項目が変わると動かなくなる。動かなくなったら、ハブの画面のスクリプト（`http://127.0.0.1:<ポート>/main.js`）で呼び出しの形を調べ直す。
- トークンはスクリプトに書かず、毎回ハブの接続情報から読む。会話やファイルにトークンを貼らない。
