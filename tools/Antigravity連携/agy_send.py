#!/usr/bin/env python3
"""Antigravity（VS Code 拡張のハブ）へ Claude Code からチャットを送る。

ハブは 127.0.0.1 で待ち受けていて、接続情報は
~/.gemini/antigravity/daemon/hub_<port>.json にある（port と csrfToken）。
画面と同じ RPC（LanguageServerService）を呼ぶので、送った発言は画面の会話に入る。

使い方:
  agy_send.py list                      会話の一覧と状態
  agy_send.py status [会話ID]           状態と最後の応答（会話ID省略で最新）
  agy_send.py send  [会話ID] "本文"     送信。実行中(RUNNING)なら送らずに終了
  agy_send.py send  --force [会話ID] "本文"   実行中でも送る
  agy_send.py send  --wait 600 ...      応答が終わるまで待って最後の応答を表示
  agy_send.py new "本文"                新しい会話を作って送る（動作確認用）
  agy_send.py tasks [会話ID]            実行中のコマンド（バックグラウンドタスク）の一覧
  agy_send.py stop 会話ID               強制中断（長時間実行の中断専用）。手番と実行中のコマンドを止める
  agy_send.py stop --tree 会話ID        サブエージェントも含めて強制停止

stop は会話ID の省略を認めない（取り違えを防ぐため）。

モデルなどの設定は、指定した会話（new のときは最新の会話）が最後に使った
plannerConfig をそのまま付けて送る。設定を省くとハブの既定値になり、
モデルが変わるおそれがあるため。
"""
import glob, json, os, sys, time, urllib.request, uuid

HOME = os.path.expanduser('~')
BASE = os.path.join(HOME, '.gemini', 'antigravity')
SVC = '/exa.language_server_pb.LanguageServerService/'


_HUB = None


def _post(url, tok, name, body, timeout):
    req = urllib.request.Request(
        url + SVC + name, data=json.dumps(body).encode(),
        headers={'Content-Type': 'application/json', 'x-codeium-csrf-token': tok})
    return json.load(urllib.request.urlopen(req, timeout=timeout))


def hub():
    """会話を持っているハブを選ぶ。

    ハブが複数動いていることがある（2026-12-04：新しく起動した側は会話が 0 件で、
    会話は古い側にあった）。接続情報が新しい順に試し、会話が 1 件以上あるものを使う。
    どれにも会話が無ければ、応答した中でいちばん新しいものを使う。
    """
    global _HUB
    if _HUB:
        return _HUB
    files = sorted(glob.glob(os.path.join(BASE, 'daemon', 'hub_*.json')), key=os.path.getmtime, reverse=True)
    if not files:
        sys.exit('ハブの接続情報がありません（Antigravity が起動していない）')
    alive = None
    for f in files:
        try:
            d = json.load(open(f))
            cand = ('http://127.0.0.1:%d' % d['httpPort'], d['csrfToken'])
            n = len(_post(cand[0], cand[1], 'GetAllCascadeTrajectories', {}, 10).get('trajectorySummaries', {}))
        except Exception:
            continue
        if n:
            _HUB = cand
            return _HUB
        alive = alive or cand
    if not alive:
        sys.exit('応答するハブがありません（Antigravity が起動していない）')
    _HUB = alive
    return _HUB


def rpc(name, body, timeout=120):
    url, tok = hub()
    try:
        return _post(url, tok, name, body, timeout)
    except urllib.error.HTTPError as e:
        sys.exit('RPC %s 失敗: %s %s' % (name, e.code, e.read().decode('utf-8', 'replace')[:800]))


def summaries():
    return rpc('GetAllCascadeTrajectories', {}).get('trajectorySummaries', {})


def latest_id(s=None):
    s = s or summaries()
    return max(s, key=lambda k: s[k].get('lastModifiedTime', ''))


def transcript(cid):
    p = os.path.join(BASE, 'brain', cid, '.system_generated', 'logs', 'transcript.jsonl')
    if not os.path.exists(p):
        return []
    out = []
    for line in open(p):
        try:
            out.append(json.loads(line))
        except ValueError:
            pass
    return out


def last_reply(cid):
    for x in reversed(transcript(cid)):
        if x.get('type') == 'PLANNER_RESPONSE' and (x.get('content') or '').strip():
            return x
    return None


def planner_config(cid):
    g = rpc('GetCascadeTrajectoryGeneratorMetadata', {'cascadeId': cid}).get('generatorMetadata', [])
    for x in reversed(g):
        pc = x.get('plannerConfig')
        if pc:
            pc = dict(pc)
            model = (x.get('chatModel') or {}).get('model')
            if model and not pc.get('planModel'):
                pc['planModel'] = model
            return pc, (x.get('chatModel') or {}).get('modelDisplayName') or model
    return None, None


def show_status(cid):
    s = summaries()
    if cid not in s:
        sys.exit('会話が見つかりません: ' + cid)
    v = s[cid]
    print(cid, v.get('status'), 'steps=%s' % v.get('stepCount'), v.get('lastModifiedTime'), '|', v.get('summary'))
    r = last_reply(cid)
    if r:
        print('--- 最後の応答 [%s] %s %s' % (r.get('step_index'), r.get('created_at'), r.get('model', '')))
        print(r['content'].strip())
    return v


def send(cid, text, force=False, wait=0, src_cid=None):
    s = summaries()
    st = s.get(cid, {}).get('status', '')
    if st.endswith('RUNNING') and not force:
        sys.exit('会話は実行中です（%s）。送っていません。止まってから送るか --force を付けてください。' % st)
    if cid in s and tasks(cid) and not force:
        show_tasks(cid)
        sys.exit('会話は IDLE ですが、上のコマンドが実行中です。送っていません。終わってから送るか --force を付けてください。')
    pc, model = planner_config(src_cid or cid)
    body = {'cascadeId': cid, 'items': [{'text': text}]}
    if pc:
        body['cascadeConfig'] = {'plannerConfig': pc}
    before = len(transcript(cid))
    rpc('SendUserCascadeMessage', body)
    print('送信しました: %s（モデル設定: %s）' % (cid, model))
    if wait:
        t0 = time.time()
        time.sleep(5)
        while time.time() - t0 < wait:
            st = summaries().get(cid, {}).get('status', '')
            if not st.endswith('RUNNING'):
                break
            time.sleep(5)
        print('状態:', st)
        for x in transcript(cid)[before:]:
            if x.get('type') == 'PLANNER_RESPONSE' and (x.get('content') or '').strip():
                print('--- 応答 [%s] %s %s' % (x.get('step_index'), x.get('created_at'), x.get('model', '')))
                print(x['content'].strip())
            elif x.get('type') == 'ERROR_MESSAGE':
                print('!!! エラー [%s] %s' % (x.get('step_index'), (x.get('content') or '')[:300]))


def tasks(cid=None):
    """実行中のバックグラウンドコマンド（run_command）の一覧。"""
    out = []
    for t in rpc('ListBackgroundTasks', {}).get('tasks', []):
        if cid is None or t.get('conversationId') == cid:
            out.append(t)
    return out


def show_tasks(cid=None):
    ts = tasks(cid)
    if not ts:
        print('実行中のコマンドはありません')
    for t in ts:
        k = t.get('task', {})
        print(t.get('conversationId'), 'step=%s' % k.get('stepIndex'), k.get('startTime', '')[:19], '|', k.get('description'))


def stop(cid, tree=False):
    """長時間実行の強制中断。
    1) CancelCascadeInvocation でエージェントの手番を止める（これだけでは実行中のコマンドは残る）
    2) ListBackgroundTasks で残っているコマンドを調べ、CancelCascadeSteps でコマンドを止める
    --tree のときは最後に ForceStopCascadeTree でサブエージェントも止める
    """
    s = summaries()
    if cid not in s:
        sys.exit('会話が見つかりません: ' + cid)
    print('中断前:', s[cid].get('status'), 'steps=%s' % s[cid].get('stepCount'))
    show_tasks(cid)
    rpc('CancelCascadeInvocation', {'cascadeId': cid})
    print('手番を中断しました（CancelCascadeInvocation）')
    time.sleep(2)
    idx = sorted({t['task']['stepIndex'] for t in tasks(cid) if 'stepIndex' in t.get('task', {})})
    if idx:
        rpc('CancelCascadeSteps', {'cascadeId': cid, 'stepIndices': idx})
        print('実行中のコマンドを止めました（CancelCascadeSteps）: step', idx)
    if tree:
        r = rpc('ForceStopCascadeTree', {'conversationId': cid})
        print('ツリーを停止しました（ForceStopCascadeTree）:', r.get('stoppedConversationIds'))
    st, v = '', {}
    for _ in range(12):
        time.sleep(2.5)
        v = summaries().get(cid, {})
        st = v.get('status', '')
        if not st.endswith('RUNNING') and not tasks(cid):
            break
    print('中断後:', st, 'steps=%s' % v.get('stepCount'))
    left = tasks(cid)
    if st.endswith('RUNNING') or left:
        print('まだ残っています。--tree を付けて再度試してください。')
        show_tasks(cid)


def main():
    a = sys.argv[1:]
    if not a:
        sys.exit(__doc__)
    cmd, a = a[0], a[1:]
    force = '--force' in a
    tree = '--tree' in a
    a = [x for x in a if x not in ('--force', '--tree')]
    wait = 0
    if '--wait' in a:
        i = a.index('--wait')
        wait = int(a[i + 1])
        del a[i:i + 2]
    if cmd == 'list':
        s = summaries()
        for k in sorted(s, key=lambda k: s[k].get('lastModifiedTime', ''), reverse=True):
            v = s[k]
            print(k, v.get('status', '').replace('CASCADE_RUN_STATUS_', ''), 'steps=%s' % v.get('stepCount'),
                  v.get('lastModifiedTime', '')[:19], '|', v.get('summary'))
    elif cmd == 'status':
        show_status(a[0] if a else latest_id())
    elif cmd == 'send':
        if len(a) == 1:
            cid, text = latest_id(), a[0]
        elif len(a) == 2:
            cid, text = a
        else:
            sys.exit(__doc__)
        send(cid, text, force=force, wait=wait)
    elif cmd == 'tasks':
        show_tasks(a[0] if a else None)
    elif cmd == 'stop':
        if len(a) != 1:
            sys.exit('stop は会話ID を必ず指定してください')
        stop(a[0], tree=tree)
    elif cmd == 'new':
        if len(a) != 1:
            sys.exit(__doc__)
        src = latest_id()
        cid = str(uuid.uuid4())
        rpc('StartCascade', {'cascadeId': cid, 'source': 'CORTEX_TRAJECTORY_SOURCE_CASCADE_CLIENT'})
        print('新しい会話:', cid)
        send(cid, a[0], wait=wait, src_cid=src)
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main()
