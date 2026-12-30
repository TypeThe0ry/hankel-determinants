工作目录 /data/projects/shallit9/shallit9，只在 codex/ 下写文件，不改 tools/，不联网发布。序列同上；记 d_i=2a_i-5∈{-3,-1,1,3}，则 a_i=(5+d_i)/2，Hankel 矩阵 M=(D+tJ)/2 型，t=5，J 为全1矩阵。
任务（秩一结构路线）：H_n(k)=2^{-n}(det D + 5·1ᵀadj(D)1)，D=(d_{k+i+j})。令 A_n(k)=det D，B_n(k)=1ᵀadj(D)1（精确整数）。
1. 计算 A,B 在 n≤48,k≤300 的表，检查 H=2^{-n}(A+5B) 与直接行列式一致。
2. 对 A_n(k)≠0 的情形看比值 -A/B（H=0 当且仅当 A=-5B）；统计 -A/B 的取值分布，是否远离 5（例如 |A/B+5| 的最小值），是否有可证的界或规律（如 A/B 的符号、模 p 同余、p 进性质）。
3. 检查 A_n(k) 本身是否全非零（若 D 部分对应 Cavalcante 类问题），以及 gcd(A,B) 规律。
4. 如实写入 codex/REPORT3.md（复现命令、哈希、未验证项）。
