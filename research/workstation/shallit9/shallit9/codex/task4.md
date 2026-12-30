工作目录 /data/projects/shallit9/shallit9，只在 codex/ 下写文件，不改 tools/，不联网发布。先读 REPORT2.md、REPORT3.md。
任务：奇素数 p=3,5,7 的 p 进赋值结构。
1. 在 REPORT2 的数据上（hankel_*.tsv.gz）按 (n,k) 的 2 进展开，找 v_p(H_n(k)) 的峰值位置规律（是否只出现在 n、k 靠近 2^m 的位置），并对 n≤65 全起点（窗口闭包）给出 v_p 的精确最大值表。
2. 试验"模 p^2、p^3 的数字墙是否有 2 进块结构"：对 p=3，算 H mod 3^j (j=1..4) 的数字墙并比较二维 2-核计数（与 REPORT1 的 mod p 对照）。
3. 如实写 REPORT4.md（复现命令、哈希、未验证项）。
