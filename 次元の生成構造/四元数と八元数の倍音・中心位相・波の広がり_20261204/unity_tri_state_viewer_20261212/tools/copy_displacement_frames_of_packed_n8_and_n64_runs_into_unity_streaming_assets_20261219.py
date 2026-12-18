#!/usr/bin/env python3
"""基準の走行からの変位のコマ（N = 8 と N = 64 のギチギチ、マス (0,0,0) を (1+ε) 倍）を、
Unity のビューアの StreamingAssets/tri_states へ写す。

写すのは index.json と frame_*.trz だけ（frame_*.json は読出しの控えで、ビューアは使わない）。
写したあと、全ファイルの sha256 を元と照合する。コマそのものは読出しスクリプトが書く：
  readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_..._20261218.py
  readout_n64_packed_64x64x64_cell_000_times_1_plus_eps_displacement_..._20261218.py
ボタンの番号は (1) = 1/16、(2) = 1/1024、(3) = 1/640000。

使い方: python3 このファイル [n8|n64|all]   （既定は all）
"""
import hashlib, pathlib, shutil, sys
HERE = pathlib.Path(__file__).resolve().parent
B = HERE.parent.parent
REPO = B.parent.parent
DST = REPO / "Unity" / "Assets" / "StreamingAssets" / "tri_states"
SRC = {
    "n8": B / "results" / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218_frames",
    "n64": B / "results" / "readout_n64_packed_64x64x64_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_step_by_step_while_the_runs_proceed_20261218_frames",
}
RUNS = ["cell_000_times_1_plus_1over16", "cell_000_times_1_plus_1over1024", "cell_000_times_1_plus_1over640000"]
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    for key in (["n8", "n64"] if which == "all" else [which]):
        for i, run in enumerate(RUNS, 1):
            s = SRC[key] / run
            d = DST / f"{key}_packed_displacement_{i}"
            files = [s / "index.json"] + sorted(s.glob("frame_*.trz"))
            d.mkdir(parents=True, exist_ok=True)
            bad = 0
            for f in files:
                shutil.copyfile(f, d / f.name)
                bad += sha(f) != sha(d / f.name)
            size = sum((d / f.name).stat().st_size for f in files)
            print(f"{key} ({i}) {run}: {len(files)} files, {size} bytes, mismatches {bad} -> {d.relative_to(REPO)}")

if __name__ == "__main__":
    main()
