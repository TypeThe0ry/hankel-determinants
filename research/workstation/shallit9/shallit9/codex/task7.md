工作目录 /data/projects/shallit9/shallit9，只在 codex/ 下写文件，不改 tools/，不联网发布。先读 REPORT6.md 与 codex/report6/ 下的 certify.cpp。
任务A（复核）：独立重写一个窗口枚举+行列式检查程序（不要复制 certify.cpp 的代码，算法也尽量不同，例如每个因子用 LU/Bareiss 或 Berlekamp-Massey 线性复杂度剖面），换用另一个 >2^61 的素数（或两个~2^31 的素数），对 1≤n≤131072 全量复核"全因子非零"。零或回退用精确整数裁定。结果和 REPORT6 的因子数、候选格数逐阶对比。写入 REPORT7.md。
任务B（全 n 论证，探索）：研究 σ^m 块替换下 Hankel 矩阵的块结构，能否把 H_n(k) ≠ 0 从 n 归约到 ⌈n/2⌉ 或类似（如 Schur 补/正交多项式递推），先在小 n 上用数据检验猜想的恒等式（如 H_{2n}(2k) 与 H_n(k)、H_n(k+1) 的关系）。只写已被数据验证的关系和反例，不要声称证明。写入 REPORT7.md 第二部分。
