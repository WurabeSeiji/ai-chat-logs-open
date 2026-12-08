#!/usr/bin/env python3
"""tri_bigexp_sparse_engine.cpp の VERBATIM 区間が、元の bigexp_v0_1/tri_bigexp_mp_engine.cpp の
該当行と 1 文字も違わないことを確かめる。"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "bigexp_v0_1" / "tri_bigexp_mp_engine.cpp"
NEW = HERE / "tri_bigexp_sparse_engine.cpp"

old = OLD.read_text(encoding="utf-8").replace("\r\n", "\n").split("\n")
new = NEW.read_text(encoding="utf-8").replace("\r\n", "\n")
pat = re.compile(r"// ===== VERBATIM BEGIN: bigexp_v0_1 lines (\d+)-(\d+)[^\n]*\n(.*?)\n// ===== VERBATIM END: bigexp_v0_1 lines \1-\2 =====", re.S)
ok = True
n = 0
for m in pat.finditer(new):
    a, b, body = int(m.group(1)), int(m.group(2)), m.group(3)
    ref = "\n".join(old[a - 1:b])
    same = body == ref
    n += 1
    print(f"lines {a}-{b}: {'identical' if same else 'DIFFERENT'} ({b - a + 1} lines)")
    ok &= same
print(f"{n} verbatim blocks; all identical: {ok}")
sys.exit(0 if ok and n == 4 else 1)
