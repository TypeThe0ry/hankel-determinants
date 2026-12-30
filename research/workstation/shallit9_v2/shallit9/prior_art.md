# Prior art：Shallit Open Problem 9

截至 2026-12-03。每次开工前按第 4 节重新核实。

## 1. 题目本身

- **原始出处**：J. Shallit, *Open Problems in Automata Theory: An Idiosyncratic View*，LMS Keynote，BCTCS 2014，第 31–35 页。https://cs.uwaterloo.ca/~shallit/Talks/bc4.pdf
  - 第 32 页定义：n×n Hankel 行列式取自 (a_k, a_{k+1}, …)，**任意起点 k**。序列如果含有 overlap（axaxa），对应的行列式必为 0。
  - 第 33 页：两个实数值的序列，最长只有 14 项能让所有 Hankel 行列式非零（例：1,1,2,1,1,2,2,1,2,1,1,2,1,2）。Open Problem 8（£100）问三个实数值的情形。
  - 第 35 页：Open Problem 9（**£50**）："the following morphism seems to generate such a sequence on 4 symbols: 1 → 12, 2 → 23, 3 → 14, 4 → 32. This generates the sequence 1223231423141232⋯. Does this sequence have all nonzero Hankel determinants? We have checked up to length 800."
- **Shallit 的最新状态记录**：https://cs.uwaterloo.ca/~shallit/talks.html （bc4 条目下的备注）
  - 第 9 题**没有**任何解决记录。
  - 关于第 8 题的备注："solved by Claudemir de Souza Cavalcante on July 31 2026, using an LLM … the much more interesting variant for 3 or 4 *integers* is still unresolved." 第 9 题的序列恰好取 4 个整数，所以 Shallit 认为它仍然开放，而且比第 8 题**更难**（"much more interesting"）。
- **Prize Problem Ledger 条目**：https://prizeproblems.org/problems/036/

## 2. 直接相关的已有工作

| 工作 | 内容 | 对本题的意义 |
|---|---|---|
| Cavalcante，Zenodo，2026-07/09：[v2](https://zenodo.org/records/22253667)、[v1](https://zenodo.org/records/21728308) | 解决第 8 题：Dakota 序列 s_n = t + d_n（t 为无理数）的所有平移 Hankel 行列式非零。方法：数字墙；每个行列式是 t 的至多一次多项式，所以实根都是有理数；F₉ 上的二维 2-替换（1358 个状态、8×8 分块编码）生成数字墙；独立的精确算术验证器检查 6,202 种相邻 2×2 tile 和 1,215,592 个 Desnanot–Jacobi 局部恒等式 | 最接近的模板。但它依赖 t 是无理数；本题的值是整数，"线性多项式的根是有理数"这一步不能直接用 |
| Allouche, Peyrière, Wen, Wen (1998) | Thue–Morse 序列的 Hankel 行列式模 2 构成二维自动结构，且非零 | 模 p 数字墙自动性方法的起点 |
| Han, *Hankel continued fraction and its applications*，[arXiv:1406.1593](http://arxiv.org/abs/1406.1593v1) | Hankel 连分式（H-fraction）：Hankel 行列式非零的位置由连分式的结构决定 | 另一条路：在 F_p[[x]] 或 Q[[x]] 上研究 H-fraction 的结构 |
| Han, *Hankel Determinant Calculus for the Thue-Morse and related sequences*，[arXiv:1406.1586](http://arxiv.org/abs/1406.1586v1)；[arXiv:1406.1594](http://arxiv.org/abs/1406.1594v1) | Thue–Morse 类序列的 Hankel 行列式 | 技术参考 |
| Fu, Han, *Computer assisted proof for Apwenian sequences related to Hankel determinants*，[arXiv:1601.04370](https://arxiv.org/pdf/1601.04370) | 计算机辅助证明"Hankel 行列式模 2 全不为 0"（Apwenian 序列） | 计算机辅助证明的范式 |
| *Criteria for apwenian sequences*，[arXiv:2001.10246](http://arxiv.org/abs/2001.10246v5)；*Perfect linear complexity profile and Apwenian sequences*，[arXiv:2008.12160](http://arxiv.org/abs/2008.12160v1) | Apwenian 判据 | 同上 |
| *On the automaticity of the Hankel determinants of a family of automatic sequences*，[arXiv:1806.05864](http://arxiv.org/abs/1806.05864v2) | 一类自动序列的 Hankel 行列式（模 p）是自动的 | 自动性定理的可能来源 |
| *Hankel determinants of a Sturmian sequence*，[arXiv:2007.09940](https://arxiv.org/pdf/2007.09940)；*Hankel determinants of the Cantor sequence*，arXiv:1407.3578；*On the regularity of the Hankel determinant sequence of the characteristic sequence of powers*，arXiv:1806.08729；*Hankel determinants, Padé approximations, and irrationality exponents*，arXiv:1503.02797 | 其他特定序列的 Hankel 行列式 | 技术参考 |
| *Hankel determinants of weighted binary sums of digits*，[arXiv:2607.09376](https://arxiv.org/abs/2607.09376)（2026-07） | 新近同类工作 | 技术参考，也说明这个方向在升温 |
| W. F. Lunnon，*The number-wall algorithm: an LFSR cookbook*（J. Integer Sequences, 2001）；*Number walls in combinatorics and cryptography* 等 | 数字墙、零窗口与 frame theorem | 高效、正确地计算模 p 数字墙的必需工具 |

## 3. 相邻的 2026 年 AI 辅助 Hankel 研究（竞争信号）

Zenodo 上 2026 年 11 月底到 12 月初有好几篇借助 LLM 研究 OEIS 中 Hankel 行列式问题的预印本，例如：
- *The prime Hankel determinant problem (OEIS A024356): a subexponential bound on gaps between nonzero terms*：https://zenodo.org/records/24700110
- *The Square-Indicator Hankel Problem (OEIS A228624)*，2026-12-01
- *Perry's Conjecture for OEIS A024356*，2026-12-01

说明这个方向正被 AI 用户集中挖掘，有人转到第 9 题的可能性不小。

## 4. 没有找到的东西（= 目前没人在做）

| 查了哪里 | 结果（2026-12-03） |
|---|---|
| OEIS 搜索 1,2,2,3,2,3,1,4,2,3,1,4,1,2,3,2 | 无结果，这个序列没被收录 |
| Zenodo："Shallit" AND Hankel；"open problem 9" AND Hankel；Hankel AND morphism | 没有针对本题的记录 |
| arXiv：Hankel AND (morphism OR automatic OR substitution) | 没有针对本题的论文 |
| Left to Solve（lefttosolve.com API） | 没收录 |
| GitHub | 只有 https://github.com/vibemathing/problem-shallit-9 ：2026-09 自动生成的空壳，2 次提交、0 星，没有任何尝试 |

**每次会话开头都重查这一节的所有来源**，再加上 Cavalcante 在 Zenodo 上的新记录。
