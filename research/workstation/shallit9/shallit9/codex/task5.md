工作目录 /data/projects/shallit9/shallit9，只在 codex/ 下写文件，不改 tools/，不联网发布。先读 REPORT3.md。
任务：A,B 结构。A_n(k)=det(d_{k+i+j})，d=2a-5；B 为二阶差分 Hankel 行列式（见 REPORT3）。
1. 把 A、B 的零点分类：A=0 的 170 格、B=0 的 37 格，找出可由 σ^5 块（长度 32 对齐块）证明的无限族，并列出剩余零点，范围扩到 n≤96,k≤1024（精确整数，GMP，逐格独立复核）。
2. 统计 R=-A/B 的 p 进性质：对 p=2,3,5,7，v_p(A+5B) 与 v_p(A)、v_p(B) 的关系（是否 A+5B 总是 min 取到或有进位），寻找可证明 A+5B≠0 的同余/进位论证（例如存在素数 q 使 A≢-5B mod q 有规律）。
3. 如实写 REPORT5.md（复现命令、哈希、未验证项）。
