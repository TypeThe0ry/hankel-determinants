工作目录 /data/projects/shallit9/shallit9（只读 CLAUDE.md、data/INITIAL_RESULTS.md、tools/ 了解背景）。只在 codex/ 子目录写文件，不要改 tools/ 里已有文件，不要联网发布任何内容。
任务：Shallit 第9题，序列 a 为态射 1→12,2→23,3→14,4→32 的不动点，H_n(k)=det(a_{k+i+j})。
1. 用 C 或 Python+numpy 实现模 p（p=2,3,5,7）数字墙的 Lunnon frame theorem 每格 O(1) 算法（正确处理零窗口），并与 tools/wall.py 逐格比对（n≤60,k≤400）。
2. 用它算 n≤512,k≤4096 的模 p 数字墙，然后对 e=0..8 统计 (n,k)→(2^e n + r, 2^e k + s) 的 2 维 2-核（子数组）个数，看是否出现平台（自动性证据）。数字墙按 n 方向与 k 方向都按 2 的幂展开。
3. 把结果与脚本写入 codex/REPORT1.md，如实写出失败或未验证之处。
