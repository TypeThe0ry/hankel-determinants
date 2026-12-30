工作目录 /data/projects/shallit9/shallit9，只在 codex/ 下写文件，不改 tools/，不联网发布。先读 CLAUDE.md 与 data/INITIAL_RESULTS.md。序列 a：态射 1→12,2→23,3→14,4→32 不动点；H_n(k)=det(a_{k+i+j})。
任务（p 进赋值路线）：
1. 用精确整数（Bareiss 或模多个大素数+CRT，对每个格子独立复核）算 H_n(k) 的 v_2,v_3,v_5,v_7，范围 n≤64,k≤512（尽量更大）。
2. 找规律：v_p(H_n(k)) 对 (n,k) 的 2 进结构（如 n、k 在 2 的幂附近的峰值）；拟合上界 v_p ≤ c·log2(n+k)? 给出数据支持的猜想与反例，尤其检查 n=2^m+1 的峰值。
3. 检查 H_n(k)/(2^{v2}·3^{v3}) 的奇素因子分布、是否出现 |H|=1 型小值。
4. 如实写入 codex/REPORT2.md（含复现命令、哈希、未验证项）。
