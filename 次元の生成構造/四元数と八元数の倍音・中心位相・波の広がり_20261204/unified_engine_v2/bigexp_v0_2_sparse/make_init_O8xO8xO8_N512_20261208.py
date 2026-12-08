#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の初期状態 O8 ⊗ O8 ⊗ O8（八元数の積表の 3 重のクロネッカー積）を作り、検算する（2026-12-08）。

論文 1 の背景は、エンジンの組み込みの積表 O8xO8（N = 64）に種 (0,1,0) = 1/10000 を足して走らせたもの
（bigexp_v0_1/run_and_analyze_n64_control.py の I1）。エンジンの組み込みは O8xO8 までなので、N = 512 の
O8xO8xO8 はファイル（.tri2、FORMAT DEC、値は厳密な整数 ±1）として書き出し、--init-file で渡す。
種はこのファイルには入れず、走らせるときに --seed で与える（N = 64 と同じやり方）。

作り方（エンジンの kron_tables と同じ添字の規約）:
  O8[a][b][c]：bm_product_algebra_tables_v0.make_mult_table(8)（論文 1 のスクリプトが使っているもの、読むだけ）
  A ⊗ B：i = i1*Nb + i2, j = j1*Nb + j2, k = k1*Nb + k2, 値 = A[i1][j1][k1] * B[i2][j2][k2]
  O8xO8xO8 = (O8 ⊗ O8) ⊗ O8

検算:
  V1  同じ作り方の O8（N = 8）と O8xO8（N = 64）のファイルを新エンジンに --init-file で読ませ、τ = 0 の
      保存状態が、エンジンの組み込み（--init O8 / --init O8xO8）の τ = 0 の保存状態とバイト単位で一致する
  V2  O8xO8 のファイルに種 (0,1,0) = 1/10000 を足して 256・512 ビットで 500 歩走らせ、論文 1 の背景の
      保存データ（bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec256・I1_prec512）と、軌跡・全保存状態・
      累積指数がバイト単位で一致する
  V3  N = 512 のファイルを読み直し、全成分が定義 O8[i1][j1][k1]*O8[i2][j2][k2]*O8[i3][j3][k3] と一致する。
      非零成分は 512^2 = 262,144 個で、各 (i, j) にちょうど 1 個（±1）。(O8⊗O8)⊗O8 と O8⊗(O8⊗O8) が一致する
  V4  N = 512 のファイルを新エンジンに読ませ（種なし、τ = 0 のみ）、エンジンが書き出した τ = 0 の状態の
      非零成分数が 262,144 で、値がすべて ±1 である
  V5  同じスクリプトでファイルを 2 回作り、sha256 が一致する（作り方に揺らぎがない）

出力：runs/init_O8xO8xO8_N512_20261208/
  init_O8xO8xO8_N512.tri2（本体）、init_O8_N8.tri2・init_O8xO8_N64.tri2（検算用）、各検算の走行、summary.json
"""
import hashlib
import json
import pathlib
import platform
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
OLD_DIR = HERE.parent / "bigexp_v0_1"
REF_DIR = HERE.parents[2] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(REF_DIR))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "init_O8xO8xO8_N512_20261208"
SEED = "0,1,0,1/10000"


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def table_to_dict(T, N) -> dict:
    return {(i, j, k): T[i][j][k] for i in range(N) for j in range(N) for k in range(N) if T[i][j][k] != 0}


def kron(A: dict, Na: int, B: dict, Nb: int) -> dict:
    """エンジンの kron_tables と同じ規約。値は整数の積。"""
    C = {}
    for (i1, j1, k1), va in A.items():
        for (i2, j2, k2), vb in B.items():
            C[(i1 * Nb + i2, j1 * Nb + j2, k1 * Nb + k2)] = va * vb
    return C


def write_dec(path: pathlib.Path, N: int, entries: dict) -> None:
    """FORMAT DEC の .tri2 を書く（bigexp_v0_1/tri_bigexp_io.write_bigexp_state_dec と同じ書式）。
    改行は LF、通し番号の昇順、値は整数の 10 進。"""
    items = sorted(entries.items())
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("# TRI_BIGEXP_STATE_V1\n")
        f.write(f"N {N}\n")
        f.write("PREC_BITS 512\n")
        f.write("TAU 0\n")
        f.write("E_DEC 0\n")
        f.write(f"NZ {len(items)}\n")
        f.write("FORMAT DEC\n")
        for (i, j, k), v in items:
            f.write(f"{i} {j} {k} {int(v)}\n")


def read_dec(path: pathlib.Path) -> tuple[int, dict]:
    N = None
    entries = {}
    body = False
    for line in path.read_text(encoding="utf-8").split("\n"):
        if not line or line.startswith("#"):
            continue
        if not body:
            key, val = line.split(" ", 1)
            if key == "N":
                N = int(val)
            if key == "FORMAT":
                assert val == "DEC"
                body = True
            continue
        i, j, k, v = line.split(" ")
        entries[(int(i), int(j), int(k))] = int(v)
    return N, entries


def build_all() -> dict:
    O8 = table_to_dict(make_mult_table(8), 8)
    O64 = kron(O8, 8, O8, 8)
    O512 = kron(O64, 64, O8, 8)
    return {"O8": O8, "O64": O64, "O512": O512}


def engine(args, out_dir: pathlib.Path) -> str:
    if out_dir.exists():
        shutil.rmtree(out_dir)
    p = subprocess.run([str(ENGINE)] + args + ["--out-dir", str(out_dir)], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)
    return p.stdout.strip()


def same_tree(a: pathlib.Path, b: pathlib.Path, names) -> dict:
    res = {}
    for n in names:
        res[n] = sha256(a / n) == sha256(b / n)
    return res


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    rep = {
        "python": sys.version.split()[0], "platform": platform.platform(),
        "engine_sha256": sha256(ENGINE), "mult_table_module_sha256": sha256(REF_DIR / "bm_product_algebra_tables_v0.py"),
        "script_sha256": sha256(pathlib.Path(__file__)),
    }
    T = build_all()
    f8, f64, f512 = OUT / "init_O8_N8.tri2", OUT / "init_O8xO8_N64.tri2", OUT / "init_O8xO8xO8_N512.tri2"
    write_dec(f8, 8, T["O8"])
    write_dec(f64, 64, T["O64"])
    write_dec(f512, 512, T["O512"])
    rep["files"] = {p.name: {"sha256": sha256(p), "bytes": p.stat().st_size} for p in (f8, f64, f512)}
    print("written:", json.dumps(rep["files"], indent=1), flush=True)

    # V1: 組み込みの積表との一致（τ = 0 の保存状態）
    v1 = {}
    for name, f, N in (("O8", f8, 8), ("O8xO8", f64, 64)):
        for prec in ("256", "512"):
            a = OUT / "V1" / f"{name}_p{prec}_builtin"
            b = OUT / "V1" / f"{name}_p{prec}_file"
            engine(["--init", name, "--prec", prec, "--steps", "0", "--threads", "1", "--save-steps", "0"], a)
            engine(["--init-file", str(f), "--prec", prec, "--steps", "0", "--threads", "1", "--save-steps", "0"], b)
            v1[f"{name}_p{prec}"] = same_tree(a, b, ["states/state_tau_000000.tri2", "trajectory.tsv", "E_final.txt"])
    rep["V1_builtin_vs_file_tau0"] = v1
    rep["V1_pass"] = all(all(x.values()) for x in v1.values())
    print("V1", rep["V1_pass"], v1, flush=True)

    # V2: O8xO8 のファイル＋種で 500 歩、論文 1 の背景の保存データと照合
    v2 = {}
    for prec in ("256", "512"):
        old = OLD_DIR / "runs" / "n64_control_bigexp_500" / f"I1_prec{prec}"
        saves = ",".join(str(int(p.stem.split("_")[-1])) for p in sorted((old / "states").glob("*.tri2")))
        new = OUT / "V2" / f"I1_from_file_p{prec}"
        engine(["--init-file", str(f64), "--seed", SEED, "--prec", prec, "--steps", "500", "--threads", "10",
                "--save-steps", saves], new)
        names = ["trajectory.tsv", "E_final.txt"] + [f"states/{p.name}" for p in sorted((old / "states").glob("*.tri2"))]
        r = same_tree(old, new, names)
        v2[f"p{prec}"] = {"compared": len(r), "identical": sum(r.values()), "save_steps": saves}
    rep["V2_file_plus_seed_vs_paper1_background"] = v2
    rep["V2_pass"] = all(x["compared"] == x["identical"] for x in v2.values())
    print("V2", rep["V2_pass"], v2, flush=True)

    # V3: N = 512 のファイルを読み直して定義と照合
    N, E = read_dec(f512)
    O8 = T["O8"]
    o8 = [[[O8.get((a, b, c), 0) for c in range(8)] for b in range(8)] for a in range(8)]
    bad = 0
    for (i, j, k), v in E.items():
        d = [(i // 64, j // 64, k // 64), ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8), (i % 8, j % 8, k % 8)]
        w = o8[d[0][0]][d[0][1]][d[0][2]] * o8[d[1][0]][d[1][1]][d[1][2]] * o8[d[2][0]][d[2][1]][d[2][2]]
        if w != v:
            bad += 1
    per_ij = {}
    for (i, j, k) in E:
        per_ij[(i, j)] = per_ij.get((i, j), 0) + 1
    # 定義から数えた非零成分の総数（全 512^3 を回さず、各因子の非零の積として数える）
    expected_nz = len(O8) ** 3
    other_assoc = kron(O8, 8, kron(O8, 8, O8, 8), 64)
    v3 = {
        "N": N, "nz": len(E), "expected_nz": expected_nz, "entries_not_matching_definition": bad,
        "values": sorted(set(E.values())), "ij_pairs_with_entries": len(per_ij),
        "each_ij_has_exactly_one": all(c == 1 for c in per_ij.values()) and len(per_ij) == 512 * 512,
        "assoc_(O8xO8)xO8_equals_O8x(O8xO8)": other_assoc == T["O512"],
        "identity_e0": all(E.get((0, a, a)) == 1 and E.get((a, 0, a)) == 1 for a in range(512)),
    }
    rep["V3_definition_check"] = v3
    rep["V3_pass"] = (N == 512 and len(E) == expected_nz == 262144 and bad == 0 and v3["values"] == [-1, 1]
                      and v3["each_ij_has_exactly_one"] and v3["assoc_(O8xO8)xO8_equals_O8x(O8xO8)"]
                      and v3["identity_e0"])
    print("V3", rep["V3_pass"], v3, flush=True)

    # V4: エンジンが読めて、τ = 0 の状態が 262,144 個の ±1 であること
    v4dir = OUT / "V4" / "N512_load_tau0_p512"
    out = engine(["--init-file", str(f512), "--prec", "512", "--steps", "0", "--threads", "10", "--save-steps", "0"], v4dir)
    st = (v4dir / "states" / "state_tau_000000.tri2").read_text(encoding="utf-8").split("\n")
    head = {ln.split(" ")[0]: ln.split(" ", 1)[1] for ln in st[:8] if ln and not ln.startswith("#")}
    body = [ln for ln in st if ln and ln[0].isdigit() and len(ln.split(" ")) == 5]
    toks = {(ln.split(" ")[3], ln.split(" ")[4]) for ln in body}
    rep["V4_engine_load"] = {"stdout": out, "NZ_header": head.get("NZ"), "lines": len(body),
                             "distinct_mantissa_exponent_tokens": sorted(toks)}
    rep["V4_pass"] = head.get("NZ") == "262144" and len(body) == 262144 and toks == {("0.8@0", "1"), ("-0.8@0", "1")}
    print("V4", rep["V4_pass"], rep["V4_engine_load"], flush=True)

    # V5: もう一度作って sha256 が同じ
    T2 = build_all()
    g = OUT / "_regen_check.tri2"
    write_dec(g, 512, T2["O512"])
    rep["V5_regenerated_sha256_identical"] = sha256(g) == rep["files"][f512.name]["sha256"]
    g.unlink()
    print("V5", rep["V5_regenerated_sha256_identical"], flush=True)

    rep["ALL_PASS"] = all(rep[k] for k in ("V1_pass", "V2_pass", "V3_pass", "V4_pass", "V5_regenerated_sha256_identical"))
    (OUT / "summary.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False), encoding="utf-8")
    print("ALL_PASS", rep["ALL_PASS"])


if __name__ == "__main__":
    main()
