# 元のエンジン v0_1 の N = 512・1 歩のメモリ測定（2026-12-08、Claude Code）

疎表現エンジンを作る前に、元のエンジンが N = 512 でどれだけメモリを使うかを測った走行の記録。
作業用フォルダで走らせた出力（trajectory.tsv、states/、E_final.txt、run_meta.json）をここへ写した。

## コマンド（bigexp_v0_1 フォルダで実行。出力は作業用フォルダ）

```
/usr/bin/time -l ./tri_bigexp_mp_engine --init-file runs/bench_large_N/init_N512.tri2 \
    --prec 256 --steps 1 --threads 10 --save-steps 0 --out-dir <作業用フォルダ>/mem_N512_p256
```

## /usr/bin/time -l の出力（grep で抜き出した行をそのまま）

```
Done [bigexp]: N=512 prec=256 final_tau=1 status=completed elapsed=26.880s
       45.25 real        19.74 user        20.72 sys
         11449483264  maximum resident set size
         45553565928  peak memory footprint
```

直後の vm_stat / sysctl vm.swapusage（同じく抜き出し）：

```
Pages stored in compressor:                  1640655.
Pages occupied by compressor:                 368843.
Decompressions:                             64271154.
Swapouts:                                    1412792.
vm.swapusage: total = 7168.00M  used = 6747.31M  free = 420.69M  (encrypted)
```

計算機：MacBook Air（Apple シリコン、実メモリ 24 GB）。time -l の全文は保存していない（上の行だけを表示させた）。
