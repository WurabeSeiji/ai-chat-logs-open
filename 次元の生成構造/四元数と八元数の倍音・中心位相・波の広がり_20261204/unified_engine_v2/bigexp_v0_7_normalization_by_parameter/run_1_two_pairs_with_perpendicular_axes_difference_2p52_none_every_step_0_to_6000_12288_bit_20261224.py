#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""軸が直角の粒 2 つ（差 2^-52）を、同じ初期値で 6,000 歩まで延ばす。正規化なし、粒の外の乱れなし、12,288 ビット、全部の歩を保存。2026-12-24
run_1_two_pairs_with_perpendicular_axes_…0_to_1000…py との違いは歩数だけ。初期値・精度・エンジンは同じプログラムをそのまま使う。
問い: 450 歩ごろからほぼ正反対の向きで並んだ 2 粒は、1,000 歩の後で離れるか、また近づくか。
桁の見込み: 丸めは 1 歩に最大 3 倍で育つので、6,000 歩で 2^(9510-12288) = 2^-2778 まで。角を読むには足りる。
確認: 0..1000 歩の状態ファイルが、1,000 歩の走行とバイト単位で同じこと。
出力: runs/two_pairs_perpendicular_axes_6000_steps_20261224/none__difference_2p52/、init_difference_2p52.tri2、check_same_bytes.json
"""
import importlib, json, shutil
R = importlib.import_module("run_1_two_pairs_with_perpendicular_axes_difference_2p52_none_every_step_0_to_1000_12288_bit_20261224")
OLD, OLD_STEPS = R.OUT, 1000; OUT = R.H / "runs/two_pairs_perpendicular_axes_6000_steps_20261224"; STEPS = 6000

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); assert shutil.disk_usage(OUT).free > 6e9, "less than 6 GB free"
    R.OUT, R.STEPS = OUT, STEPS; R.main()
    L = lambda o: dict(l.split("\t") for l in (o / f"none__{R.CASE}" / "states_sha256.tsv").read_text().splitlines()[1:]); a, b = L(OLD), L(OUT); same = sum(b[k] == v for k, v in a.items()); (OUT / "check_same_bytes.json").write_text(json.dumps(dict(steps_shared=len(a), same_bytes=same)) + "\n"); print("shared", len(a), "same bytes", same); assert same == len(a) == OLD_STEPS + 1
