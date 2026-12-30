# REPORT7 · QD 全量复核与块结构探索

日期：2026-12-04

本报告只记录已经运行并读回的结果。源文件、日志和逐阶表都在 `codex/report7/`；没有改动 `tools/`，没有联网发布。

## 1. 任务 A：独立窗口枚举与全量非零复核

### 1.1 实现和覆盖

独立程序是 [`report7/qd.cpp`](report7/qd.cpp)，没有复制 `report6/certify.cpp` 的代码或凝缩实现。它采用商差（quotient-difference, QD）表递推：初始商为相邻字母比值，随后用 QD 的 `e` 差分和商更新，不用 Desnanot–Jacobi 逐格求商。

行列式记为
\[
D_n(k)=H_n(k)=\det(a_{k+i+j})_{0\le i,j<n}.
\]
对每个 QD 阶，程序在独立的精确整数小阶审计中检查了对应的关系
\[
e_{n-1}(k)H_{n-1}(k)H_{n-1}(k+1)
  =H_n(k)H_{n-2}(k+1),
\]
以及
\[
q_{n-1}(k)H_n(k)H_{n-1}(k+1)
  =H_n(k+1)H_{n-1}(k).
\]
这两式把非零 `e` 主元与目标 Hankel 行列式连接起来；`n=1` 的初值是字母本身，全部为非零整数。

窗口覆盖没有扫描固定点的长前缀，而是用二进制位直接生成
\(\sigma^{18}(x)\) 的字母。取
\(B=2^{18}=262144\ge2N-1\)。两个实际出现的轨迹为：

- `423141`，边集 `42,23,31,14,41`，覆盖 5 个邻对；
- `32122`，边集 `32,21,12,22`，覆盖 4 个邻对。

两组边合起来正好是闭包的 9 个邻对：
`12 14 21 22 23 31 32 41 42`。每条边都在 `σ^6(1)` 中作了出现性检查。对一条边的每个偏移 `0..B-1`，其长度至多 `B` 的窗口包含在该边的 `σ^18` 展开中。因此两条轨迹共处理每阶
\[
9B=2,359,296
\]
个候选起点。

### 1.2 模数和零处理

主复核模数为
\[
P=2^{64}-59=18446744073709551557>2^{61}.
\]
程序用 \(P-1=2^2\cdot11\cdot137\cdot547\cdot5594472617641\) 的 Lucas 检验验证模数，并对 200,000 组伪随机乘加减边界值做了 `__int128` 模运算自校准。

如果 QD 的 `e` 主元为零，程序停止该阶，用 GMP 分数无关 Bareiss 消元直接计算对应整数行列式；目标格若精确值仍为零则失败。这个回退路径用常数序列烟测实际触发：在 `n=2,k=0` 得到精确零，并被程序拒绝。真实固定点的全量运行没有触发 QD 零主元，因此没有需要写入的固定点精确回退值；`exceptions.tsv` 只有表头。

小阶独立审计命令为：

```text
codex/report7/qd 20 12 codex/report7/audit audit
```

它对两条轨迹到 20 阶逐格用精确整数行列式校验 QD 关系；退出状态为 0，`qd_counts.tsv` 中 `zero_mod=0`。

### 1.3 全量结果

全量命令：

```text
codex/report7/qd 131072 32 codex/report7/full
```

实测摘要：

| 项目 | REPORT7 实测值 |
|---|---:|
| 阶数 | 131,072 |
| 块长 / 深度 | 262,144 / 18 |
| 独立模数 | 18,446,744,073,709,551,557 |
| 轨迹数 | 2 |
| 每阶目标候选格 | 2,359,296 |
| 目标候选格总数 | 309,237,645,312 |
| QD 辅助更新总数 | 34,360,000,512 |
| QD 零主元 | 0 |
| 目标格精确零 | 0 |
| 完成阶数 | 131,072 |
| 墙钟时间 | 332.53 s |

逐阶结果在 [`report7/full/comparison.tsv`](report7/full/comparison.tsv)，共 131,072 个数据行。每一行同时给出：阶数、奇数长度、REPORT6 因子数、REPORT7 因子数、因子数差、REPORT6 候选格数、REPORT7 候选格数、候选格差、REPORT7 辅助更新数和目标零主元数。

逐阶比较结果：

- `factor_mismatches=0`，131,072 个奇数长度全部相等；
- `candidate_mismatches=0`，131,072 个阶全部相等；
- REPORT7 重新生成长度 `1..262143` 的全部因子表，与 REPORT6 的 262,143 行全部相等；
- 奇数长度因子数总和为 `120258166789`；
- 顶阶 `n=131072` 的因子数为 `1834994`；
- 目标候选格总数为 `309237645312`。

代表行：

```text
n       length  REPORT6  REPORT7  delta  REPORT6_candidates  REPORT7_candidates  delta
1       1       4        4        0      2359296             2359296             0
2       3       15       15       0      2359296             2359296             0
4       7       42       42       0      2359296             2359296             0
131071  262141  1834980  1834980  0      2359296             2359296             0
131072  262143  1834994  1834994  0      2359296             2359296             0
```

因子表的独立生成器是 [`report7/factors.cpp`](report7/factors.cpp)。它用后缀自动机的状态区间累计不同子串数，不读取 REPORT6 的排序去重程序。对照脚本为 [`report7/compare.py`](report7/compare.py) 和 [`report7/join.py`](report7/join.py)。

### 1.4 可复现文件

```text
report7/qd.cpp
report7/factors.cpp
report7/blocks.py
report7/compare.py
report7/join.py
run_report7.sh
```

完整运行记录：

```text
report7/full/run.log
report7/full/timing.log
report7/full/factors.log
report7/full/factors.tsv
report7/full/qd_counts.tsv
report7/full/comparison.tsv
report7/full/exceptions.tsv
report7/full/compare.log
```

`run_report7.sh` 还包含 20 阶精确审计、常数序列零值测试、工具目录前后 SHA-256 比较和小规模复现流程。小规模复现已运行到 `n=256`，工具目录前后哈希完全相同。

## 2. 任务 B：\(\sigma^m\) 块结构与归约探索

脚本 [`report7/blocks.py`](report7/blocks.py) 直接生成固定点前缀，用有理数高斯消元计算小阶整数行列式；它没有把块结构当作证明，只记录有限数据中实际检查到的关系和反例。完整 JSON 结果在 [`report7/blocks.json`](report7/blocks.json)。

### 2.1 已验证的块分解形式

令 \(q=2^m\)，令 \(\pi_r(x)\) 表示字母 \(x\) 在 \(\sigma^m(x)\) 中偏移 \(r\) 的字母。把 Hankel 矩阵的行、列按下标模 \(q\) 分组后，程序逐项核对了下式：对行残数 \(r\)、列残数 \(s\)，相应块元素由
\[
[\text{block}_{r,s}]_{i,j}=\pi_{(c+r+s)\bmod q}\!
\left(a_{k+i+j+\lfloor (c+r+s)/q\rfloor}\right),
\]
其中行、列下标写成 \(qi+r\)、\(qj+s\)，\(r,s\in\{0,\ldots,q-1\}\) 是余数，\(i,j\) 是对应块内下标，\(c\) 是窗口起点对 \(q\) 的余数。检查范围为：

| \(m\) | \(q\) | 矩阵阶数 | 每个 \(k\) 的起点余数 | 逐项块检查数 |
|---:|---:|---:|---:|---:|
| 1 | 2 | 1..8 | 0..1 | 1,024 |
| 2 | 4 | 1..8 | 0..3 | 2,048 |
| 3 | 8 | 1..8 | 0..7 | 4,096 |
| 4 | 16 | 1..8 | 0..15 | 8,192 |

每个表行还遍历了 `k=0..127`。在 `m=1`、偶数阶的记号下，块形状具体表现为
\[
H_{2r}(2k)\sim
\begin{pmatrix}F_0&G_0\\G_0&F_1\end{pmatrix},
\qquad
H_{2r}(2k+1)\sim
\begin{pmatrix}G_0&F_1\\F_1&G_1\end{pmatrix},
\]
这里 `\(\sim\)` 只表示同一行列置换后的矩阵，行列式不变；\(F\) 和 \(G\) 是把每个固定点字母分别取 \(\sigma(x)\) 的首、尾字母得到的投影 Hankel 块。上面的逐项检查验证了这个块元素关系，但没有把它升级成全阶非零性结论。

### 2.2 直接乘积猜想的反例

在 `n=1` 已经有：

- \(H_2(0)=-2\)，而 \(H_1(0)H_1(1)=1\cdot2=2\)；
- 奇起点样本 \(H_2(3)=5\)，而 \(H_1(1)H_1(2)=2\cdot2=4\)。

因此数据不支持把 \(H_{2n}(2k)\) 或 \(H_{2n}(2k+1)\) 直接写成两个原序列 Hankel 行列式的乘积。`blocks.py` 对 `n=1..8`、`k=0..127`、偶/奇起点都做了检查；JSON 中保存了首个不相等样本。

### 2.3 Schur 补路线的有限检查结果

对偶/奇起点的块矩阵，程序分别尝试两个对角块作为主元。主元可逆时，用有理数精确计算 Schur 补，并逐例核对
\[
\det(M)=\det(A)\det(M/A)
\]
或对应的另一对角块公式。共有 3,840 个 `A` 主元检查和 3,840 个 `D` 主元检查：

- `A` 主元奇异 76 次；可逆样本中 Schur 补非 Hankel 2,686 次；
- `D` 主元奇异 76 次；可逆样本中 Schur 补非 Hankel 2,944 次；
- 两个对角主元同时奇异 20 次。

一个可逆但 Schur 补已经不是 Hankel 的精确样本是 `H_6(0)=-110`。取偶行偶列块
\[
A=\begin{pmatrix}1&2&2\\2&2&1\\2&1&2\end{pmatrix},
\]
其 Schur 补为
\[
\begin{pmatrix}
-8/5&-3&-4\\
-3&-6&-4\\
-4&-4&-6
\end{pmatrix}.
\]
例如左上到右下的反对角位置中，`-4` 与中心对应的 `-6` 不相等，所以它不是 Hankel 矩阵。

主元可逆性也不是自动成立：

- `H_3(21)=-8` 时，偶行偶列块为 \(\begin{pmatrix}2&2\\2&2\end{pmatrix}\)，奇异；
- `H_4(19)=-16` 时，另一对角块为同一个奇异矩阵；
- `H_6(20)=-640` 时，两个对角块同时奇异：
\[
A=\begin{pmatrix}1&2&1\\2&1&2\\1&2&1\end{pmatrix},\qquad
D=\begin{pmatrix}2&1&2\\1&2&1\\2&1&2\end{pmatrix}.
\]

这些数据说明：当前的“分奇偶 + 选对角块 + Schur 补”路线既没有稳定的主元，也没有保持 Hankel 类。它们是小范围计算得到的反例，不是对不存在其他归约的证明；本报告没有把 \(H_n(k)\ne0\) 归约到 \(\lceil n/2\rceil\)，也没有声称已经得到全 \(n\) 的理论证明。

## 3. 文件和完整运行摘要

- 主源：[`report7/qd.cpp`](report7/qd.cpp)
- 因子计数源：[`report7/factors.cpp`](report7/factors.cpp)
- 块结构数据：[`report7/blocks.py`](report7/blocks.py)、[`report7/blocks.json`](report7/blocks.json)
- 全阶逐行比较：[`report7/full/comparison.tsv`](report7/full/comparison.tsv)
- 全阶 QD 计数：[`report7/full/qd_counts.tsv`](report7/full/qd_counts.tsv)
- 全阶运行日志：[`report7/full/run.log`](report7/full/run.log)、[`report7/full/timing.log`](report7/full/timing.log)
- 重放脚本：[`run_report7.sh`](run_report7.sh)

源程序使用 g++ 15.2.0、OpenMP、GMP 6.3.0 和 Python 3.14.4 编译运行。`tools/` 的前后 SHA-256 清单分别是 [`report7/tools.before.sha256`](report7/tools.before.sha256) 和 [`report7/tools.after.sha256`](report7/tools.after.sha256)，二者逐字节相同。
