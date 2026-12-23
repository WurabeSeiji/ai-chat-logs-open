#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""スカスカ N=8 の 2×2×2（種なし・種あり、正規化なし、512 ビット）を、正式なエンジン v0_7 で 0..100 歩まで走らせ、全部の歩を保存する。2026-12-23
初期値・精度・設定は run_30_five_ways_…py の none の 2 本と同じファイル・同じ値。違うのは保存する歩だけ。
確認: 前の走行と共通する歩の状態ファイルを、バイト単位で全部照合する。違えば止まる。
出力: runs/sparse_n8_2x2x2_every_step_20261223/<noseed|seed>/、summary.json
"""
import hashlib, json, pathlib, shutil, subprocess
H = pathlib.Path(__file__).resolve().parent; ROOT = next(p for p in H.parents if (p / ".git").exists()); EXE = H / "tri_normalization_by_parameter_engine"; OLD = H / "runs/five_ways_20261222/none"; OUT = H / "runs/sparse_n8_2x2x2_every_step_20261223"; LAST = 100
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest(); name = lambda t: f"state_tau_{t:06d}.tri2"


def main():
    OUT.mkdir(parents=True, exist_ok=True); R = {}
    for c in ("noseed", "seed"):
        d = OUT / c; old = OLD / f"sparse_n8__{c}" / "states"; init = OUT / f"init_{c}.tri2"; shutil.copyfile(old / name(0), init); d.mkdir(exist_ok=True)
        r = subprocess.run([str(EXE), "--normalize", "none", "--prec", "512", "--steps", str(LAST), "--save-steps", ",".join(map(str, range(LAST + 1))), "--threads", "8", "--init-file", str(init.relative_to(ROOT)), "--out-dir", str(d.relative_to(ROOT))], capture_output=True, text=True, cwd=ROOT); assert r.returncode == 0, r.stderr
        new = sorted((d / "states").glob("*.tri2")); assert len(new) == LAST + 1; both = [p for p in new if (old / p.name).exists()]; same = sum(sha(p) == sha(old / p.name) for p in both); assert same == len(both), (c, same, len(both))
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "".join(f"{p.name}\t{sha(p)}\n" for p in new)); R[c] = dict(steps=LAST, saved=len(new), steps_shared_with_the_past_run=len(both), same_bytes=same, init_sha256=sha(init), engine_source_sha256=sha(EXE.with_suffix(".cpp")), engine_sha256=sha(EXE)); print(c, R[c])
    (OUT / "summary.json").write_text(json.dumps(R, indent=1) + "\n")


if __name__ == "__main__":
    main()
