# 现状总表（截至 2026-12-04）

每条都标了来源和核实状态。**"讨论串报告"的条目来自之前几个 Claude 讨论串的汇报，还没有经过本项目的独立复核**，用之前先复核。

## A. 已严格成立的结论

| # | 结论 | 来源 | 核实状态 |
|---|---|---|---|
| A1 | 1 ≤ n ≤ 1000、0 ≤ k ≤ 2000 的所有 H_n(k) 非零（模 1000000007 非零） | 初版攻关包，`data/big_prime_check_n1000_k2000.txt` | 已复核（工具通过交叉测试） |
| A2 | 1 ≤ n ≤ 300、0 ≤ k ≤ 10000 的所有 H_n(k) 非零 | 同上，`data/big_prime_check_n300_k10000.txt` | 已复核 |
| A3 | 1≤n≤131072 全部 H_n(k) 非零：模 1e9+7 与模 2^61−1 各一次全量（每阶 k≤96n−145，依首现上界覆盖全部窗口）；另有高斯消元模 2^62−57 抽查 12 点 | 云端讨论串，代码/日志 shallit9_verify/（wall.c, gauss.c, full.log）；本项目另有 fastwall n≤4096 复核 | 两次均用 DJ 递推，算法独立性仅来自抽查；窗口覆盖依赖 A4 首现界 |
| A4 | 因子复杂度 p(m)=7m−7（m≥5），故长度 n 的窗口恰 14n−14（n≥3）；首次出现 f(m)≤48m−97 | 云端综合串逐行复核 + 自写代码核对 m≤513 | 复核通过（依赖有限计算，证明见 shallit9_complexity/complexity_proof.md） |
| A5 | 无指数>2 的重复；强重复（2e≥p）仅周期 2^j·{1,3,5,7} 四族 | 综合串复核（极限比 ρ 的自动机计算未重跑） | 复核通过（有一处小保留） |
| A6 | **对所有 j：H_{2^j}(2^j)、H_{2^j}(2^j+1) 非零**（反循环结构→分圆范数乘积；有限推前集 S_L 稳定） | 综合串证明+脚本 proof_pow2_family.py，并精确验证 n≤8192 | 已复核一次；第 4 步有限计算本项目待独立重跑并进 Lean |
| A7 | 周期 5·2^j、7·2^j 的窗口族在 j ≤ 11 内无零 | 讨论串报告 | 只是有限验证，不是定理 |

## B. 已发现的结构

| # | 现象 | 来源 |
|---|---|---|
| B1 | 把字母 1,2,3,4 换成其他约 6000 组整数取值做对照：约 15% 的取值在 n ≤ 48 内无零，(1,2,3,4) 是其中之一；其余取值在 n ≥ 6 后几乎只在 n = 8、16 出零 | 讨论串报告 |
| B2 | 这些零来自少数"强重复"窗口（比如平方去掉最后一个字母）。这类窗口的行列式是循环型矩阵，可以按分圆多项式完全分解。(1,2,3,4) 在这些窗口上每个因子都不为零（验证到 n = 32） | 讨论串报告 |
| B3 | 强重复窗口只有 4 个家族，周期分别是 2^j、3·2^j、5·2^j、7·2^j。周期 3·2^j 那一族在某些情形会出零，零点按 j 周期性出现 | 讨论串报告 |
| B4 | **2-adic 赋值（本版新发现）**：n ≤ 256、k ≤ 3000 范围内，远离 2 的幂时 v₂ 通常在 9–18 之间，中位数 0–1；在 n ≈ 2^j 附近、起点 k ≈ 2^j（以及 15·2^j、25·2^j 等位置）出现对称尖峰：n = 64 时 34，n = 128、129 时 63，n = 256 时 128（在 k = 257）。尖峰位置与 B3 的周期窗口族吻合 | `tools/padic.py`，`data/padic_p2_n256_k3000.txt`、`data/v2_n256_k3000.csv` |
| B5 | **3-adic 赋值（本版新发现）**：n ≤ 128、k ≤ 1500 范围内没有尖峰，最大值只有 12（在 (n,k) = (100,1420)），每行最大值缓慢增长 | `data/padic_p3_n128_k1500.txt`、`data/v3_n128_k1500.csv` |
| B6 | 模小素数（2 到 19）每个都有大量零点，几个素数的共同零点随 n 增大会重新出现 | 初版攻关包 `data/INITIAL_RESULTS.md` |
| B7 | 难点：每个 n 下绝大多数窗口的行列式（看作字母取值的多项式）是不可约的，没有周期结构 | 讨论串报告 |

## C. 已判死的方向（没有新想法不要重走）

| # | 方向 | 判死理由 | 来源 |
|---|---|---|---|
| C1 | 单个小素数"模 p 永不为零"；Apwenian 型方法 | 不管四个字母怎么赋值，模任何小素数都会出零 | 讨论串报告 + 初版数据 |
| C2 | 有限个素数的零点集合不相交 | 共同零点随 n 增大重新出现 | 初版数据 |
| C3 | 把一般窗口写成两块拼接，用结式或 Bezout 处理 | 和结式、Bezout 都没有关系 | 讨论串报告 |
| C4 | 改写成线性复杂度剖面 | 数学上等价，但没有可用的递推 | 讨论串报告 |
| C5 | 把行列式拆成固定小矩阵与指示序列的 Kronecker 积 | 没有降秩，各部分满秩 | 讨论串报告 |
| C6 | 用 a − μ 的分块差分 | 字母变成 6 个，更复杂 | 讨论串报告 |
| C7 | 表示论 | 实际算过，序列的模结构没有可化简的余地 | 讨论串报告 |
| C8 | 动力系统、算子理论、代数几何、可积系统、模型论 | 推理上被已知事实挡住，**没有做计算**，可以有新想法时重开 | 讨论串报告 |
| C9 | 符号规律（证明符号恒定） | n ≤ 22、k ≤ 160 内每行正负大约各半，没有简单规则 | 本版计算 |

## D. 尚未试过的方向

1. **p 进赋值结构**（B4、B5）：证明 v₂ 或 v₃ 满足一条有限规律或上界。
2. **Mahler 函数与 Padé 正规性**：生成函数满足 2-Mahler 方程；k = 0 时"全部非零"⟺ J-fraction 存在；尝试对 n 做翻倍归纳（参考 Bugeaud–Han–Wen–Yao，arXiv:1503.02797）。
3. **数字墙理论的整数 / p 进推广**：Lunnon 的 frame theorem 描述模 p 零窗口；研究零窗口在 p 进提升下如何"愈合"，与 B4 的尖峰联系起来。
4. **向专家求助**：见 `EMAIL_HAN.md`。

## 2026-12-04 追加（v2 开工，来自云端综合串 proven_results.md）
- C10 [N] 有界秩扰动：n=2^j 时 H=循环部分+缺陷 D，rank D 取遍 0..n−1，绝大多数窗口 rank=n−1，A6 的精确对角化不能靠有界秩扰动推广。
- C11 [N] 权重向量 c∈Z^4 无特殊性；(1,2,3,4) 不特殊；加权族无代数结构。
- C12 [N] k=0 的 Jacobi 分式系数无规律。
- C13 [N] Desnanot–Jacobi 传播无一致间隙（1−H(k+1)²/(H(k)H(k+2)) 不远离 0）。
- C14 [N] 循环块 det C(σ^j(v))≠0 对某些块失败（m=3: v=314 j≡1 mod 3，v=321 j≡2 mod 6）；m=5,7 仅 r'≤150 证据，缺 Skolem–Mahler–Lech 有效版。注意只涉及整块循环行列式，非 n<p 的窗口。
- 强重复四族 e=1 层非零（j≤12 精确）；e=m 层未证。

## 2026-12-04 本项目新增
- A8 fastwall（C++，DJ 递推）模 2^61−1：1≤n≤16384、0≤k≤1048576 无零点（runs/wall_M61_n16384_k1M.txt，SHA256SUMS）。第二素数 2^61−21 进行中。
- A9 [Lean，已编译，无 sorry] `letter_double`：a_{2i+b}=σ(a_i)_b；前 16 项 decide 检查通过（lean/ShallitOP9.lean，Mathlib v4.37.0-rc2）。
- A8 更新：第二素数 2^61−21 同范围(n≤16384,k≤2^20)亦无零点（runs/wall_p2_*）。
- A10 [Lean，已编译] `pow2_shift`：对所有 j、m<2^j，a_{2^j+m}=a_{2^{j+1}+m}（A6 的 uau 结构）。A6 余下步骤见 decision_log D2。
- B8 [本项目实验，exact_dj.py，n≤64,k≤3000 精确整数] log10|H_n(k)| 随 n 近似线性增长(均值≈0.55n，最大≈0.6n)，而非 Hadamard 的 n log n；对每个 n，min_k log10|H| 与均值相差仅约 4–5 个数量级单位(n=62: min 29.6, mean 34.4, max 38.5)，最小值所在 k 无规律。含义：行列式像 λ^n 乘有界波动，若能证 |H_n(k)|≥c·λ^n（如 J 分式系数模长一致有界下界），整题成立；目前只是数值现象，未证。
- A8 更新：M61 n≤65536,k≤2^21 无零点（runs/wall_M61_n65536_k2M.txt）；第二素数运行中。
- B9 [window_class.py, n=48, k≤3000, 628 个不同窗口] 近周期度（最优周期下错配率）与 log|H| 弱正相关 0.22：最周期的窗口(p=32,40)|H|反而偏大，最小 |H| 的窗口是中等周期度(p=32,40,44, 错配 0.35–0.47)。不存在“越近周期越接近零”。数据 data/window_class_n48.txt。

## BACKLOG（有序；每项做完追加结果→通知协调者→立刻取下一项）
工作站线：
1. [进行] min_k log10|H_n|/n 稳定性：n≤96 约 0.48–0.52；扩到 n≤192 (data/exact_logH_n192_k3000.txt 后台)
2. argmin 窗口的自相似：n 与 2n 的最小窗口关系，argmin k 复现(661…)
3. 窗口分类扩到 n=96,128，按 14n−14 个窗口全覆盖（首现界 48m−97）
4. 对最小 |H| 窗口做 Jacobi/J 分式系数分解，找 β_n 比值下界
5. 第二素数 n≤65536 完成后扩到 n≤131072,k≤2^22
6. 重新核对 A6 步骤4（独立重写推前集计算，不用 day1 脚本）
Lean 线（Codex 线程）：HK1 Hankel 引理(lean/Hank.lean) → HK2 分圆互素归约 → HK3 d_m 判据 → HK4 推前集 decide → A6 sorry-free；A5（无>2 次幂）有限检查形式化。

- B8 修正(n≤96)：mean log10|H|/n 仍在缓升(n=9:0.35 → n=89:0.60)，min/n 从 0.14 升到 ~0.5 并趋缓，max/n 0.48→0.67；故“线性增长”仅为近似，真实增速可能略超线性（n log n 的小系数？），待 n≤192 数据判定。mean−min 随 n 增大(5→8–10)，不是常数。

## Lean BACKLOG (thread-Claude, 2026-12-04)
1. DONE hankel_pow2_pow2_succ
2. DONE axiom check
3. Prove A5-type statements next (see STATUS.md A-section) — pick from list after reading
4. Formalize finite verification certificate: n<=N, all k claims (hankel det computed via exact rational/Bareiss certificate checked in Lean)
5. Lemma: window structure for non-power-of-2 periodic windows (u a u) general n — generalize circulant reduction (Circ.lean already general in n)
- B10 [BACKLOG#2 完成] 最小 |H_n(k)| 的窗口 argmin k 随 n 缓慢漂移但中心 k+n 基本固定：n=60..96 的 argmin 窗口中心≈755 (k=670@85…661@96) 与 ≈520 (k=452@69…438@80)、≈1459+n 等；中心都在 2^j 的奇倍数附近(520≈512+8, 755≈3·256−13)，且这些中心处没有回文(最长回文半径≤2)。即最小窗口是“增长中的同一个中心窗口”，对应序列在 2^j·奇数 边界附近的非周期窗口，不是 A6 的 uau 窗口。
- BACKLOG#1 结果(n≤192,k≤3000)：min/n：0.34(24) 0.45(48) 0.48(72) 0.52(96) 0.57(120) 0.58(144) 0.54(168) 0.57(192)；mean/n：0.46→0.68 仍缓升；max/n 0.55→0.74。最小值大致 ≥0.5n，未见趋零迹象；mean 增速略超线性。
- BACKLOG#3 部分：window_class n=96（k≤4500，1268 个不同窗口，覆盖约一半）corr(log|H|, 错配率)=0.34，与 n=48 一致。全覆盖(k≤48m−97≈9000)待做。
- BACKLOG 现序：#3 全覆盖 → #4 J 分式 β 比值 → #5 第二素数/131072 → #6 独立重写推前集 → #7 argmin 中心窗口的显式族(2^j·奇数边界)能否解析处理。
- BACKLOG#4 结果 (beta_ratio.py, n≤96,k≤1500)：β=H_{n+1}H_{n-1}/H_n² 的 log10|β| 取值约 −5.3…+6.9，n≥16 后下端稳定在 −3.6…−5.3（无单调趋零，也无明确下界），上端缓增。β 单点不能给整数非零的下界；与 C13 一致。数据 data/beta_ratio_n96.txt。

- A6 [Lean，2026-12-04，sorry-free，axioms 仅 propext/Classical.choice/Quot.sound] `hankel_pow2_pow2`, `hankel_pow2_pow2_succ`：对所有 j，det hankel(2^j, 2^j)≠0 且 det hankel(2^j, 2^j+1)≠0（lean/ShallitOP9/Pow2/{Circ,Coprime,Seq,Main}.lean）。第 4 步有限计算（推前集稳定）已在 Seq.lean 内形式化。
- 下一步 Lean：T6 有限验证证书（PLU 分解模素数，健全性定理 + decide 检查小范围）。
- BACKLOG#3 完成：n=96 全部 1330=14n−14 个窗口已覆盖(k≤9000)，corr(log|H|,错配率)=0.38；最小 |H| 窗口仍不是最周期的。
- BACKLOG#6 完成：tools/a6_recheck.py（从零重写）复现 A6 第4步：r=0..6 推前集稳定于 L=5,5,9,4,4,4,4，|S|=11,11,27,11…，每个 L 都存在 c·v≠0；另直接精确 gcd(w(x),x^n−1)=1 对 n=2^j, j≤9 成立。A6 数学内容独立复核通过（形式化仍待 Lean 线）。
- B11 argmin 窗口 k=661,n=96 对周期 64 的缺陷位置成长度≈16 的块(0–10,59–74,107–126)：即窗口是 σ^4 的像，底层 4-块序列近周期带少量缺陷——层级(重整化)结构，指向 H_{2n}(2k+b) 与 H_n(k) 的关系。
- C15 [N] (dbl_ratio.py, n≤32,k≤800) H_{2n}(2k+b) 与 H_n(k+da)H_n(k+db), da,db∈[−1,2] 的任何乘积比，log10 比值的标准差仍约 1.6–2.1（无常数比），无简单倍增乘积关系；单独 H_n(k) 的比 sd 约 1.4–1.7 只是平滑效应。
- A4 独立复核：tools/complexity_check.py 在前 2^20 项上 p(m)=7m−7 对 m=5..59 及 100,127–129,200,255–257,300,500,511–513,800,1000 全部成立（m=3,4 为 15,22，符合 m≥5 的限定）。
- A8 最终：两素数(2^61−1, 2^61−21)在 n≤65536,k≤2^21 均无零点（runs/wall_*_n65536_k2M.txt，SHA256SUMS）。注意覆盖口径：首现界 96n−145 ≤ 2^21 仅当 n≤21845，所以“全窗口覆盖”对 n≤21845 严格成立；更大 n 只覆盖 k≤2^21 的一部分。已启动 n≤32768、k≤3145728(≥96n−145) 的全覆盖双素数运行：runs/wall_*_n32768_k3M_full.txt。云端串另有 n≤131072 全覆盖。
- A10 [Lean，sorry-free] PLUCert 模素数检查器 + 健全性定理（Cert/Spec.lean）；`hankel_det_ne_zero_small`：n≤8, k≤64 内 H_n(k)≠0，kernel rfl 验证（93 s）。更大范围超时 → 下一步 T7：加速（Nat 模运算、分块/并行 lake 目标）。
- A11 全覆盖(模 2^61−1, DJ)：1≤n≤32768 且 k≤3145728(≥96n−145，覆盖全部窗口) 无零点 — runs/wall_M61_n32768_k3M_full.txt；第二素数(2^61−21)运行中(w6.err)。
- A11 [Lean，sorry-free，仅标准 axiom] `hankel_det_ne_zero_range`：0≤n≤24、0≤k≤200 全部 H_n(k)≠0（Packed Nat 检查器，96 个证书模块，lake build +ShallitOP9.Cert.Range 442 s）。
- Lean BACKLOG 续：T8 窗口覆盖引理（∀k 的窗口等于 k'<B 的窗口，B 由去代换归纳）→ 得到固定 n 的 ∀k 结论；T9 A5/A4 形式化（因子复杂度）；T10 把证书范围推到 n≤24 的 ∀k。
- A11 完成：第二素数 2^61−21 同范围 (n≤32768, k≤3145728 全覆盖) 亦无零点，runs/wall_p2_n32768_k3M_full.txt。两素数全覆盖 n≤32768 ⇒ 对该范围所有窗口 H_n(k)≠0（依赖 A4 首现界；同一 DJ 算法）。
- A12 [Lean，sorry-free，仅标准 axiom] `window_cover`（任意 m,k：长 m 窗口出现在 k'<B(m)，B(m)=2B(m/2+1)，B(1..15)=8,24,48,96,96,192,192,192,192,384×6）与 `hankel_det_ne_zero_all_k_le8`：**对 n≤8 的所有 k，H_n(k)≠0**（Window.lean + Cert/WindowRange*.lean）。这是第一个固定 n 的 ∀k Lean 定理。
- 下一步 T10：推到 n≤16、再 n≤24（B(31)=768，B(47)=1536，证书模块并行 lake build）。
- B10 修正(n≤192)：argmin 中心 k+n 在 n=96…192 为 757, 585–602, 3033, 1502–1513；相对 64 的余数距离 9–31，即并不固定在 2^j·奇数 上；“漂移的中心窗口”现象仅在局部 n 区间成立(同一中心 n 跨度≈10–30)。BACKLOG#7（显式族）结论：无可解析处理的显式族，判死。
- 窗口结构线小结：近周期度、argmin 位置、β 比值、倍增乘积均无可用规律(B8–B11, C15)；下一步需新数学想法，而非更多统计。
- B12 [Mahler 块分解初探] 字母函数基 {1, a, a(2·)=f∘a, a(2·+1)=g∘a} 在 Q^4 上满秩(det=−6)，故 a(4t+b) 都是 {1,a(t),a(2t),a(2t+1)} 的有理组合：序列生成 4 维 2-Mahler 模。H_{2n}(2k)=det[[U_k,V_k],[V_k,U_{k+1}]]，U,V 为 a(2t),a(2t+1) 的 n 阶 Hankel；U,V,A=Hank(a),J=Hank(1)(秩1) 线性无关，块分解本身不降维。要得到对 n 的倍增归纳需再引入 Hankel 的 Schur 补/Padé 结构（H-fraction 变换），尚无可行公式；记为 D 节方向 2 的进展，未解决。
BACKLOG 现状：#5 完成(全覆盖双素数 n≤32768)，#7 判死；剩 H-fraction 倍增归纳(需新想法)。
- C16 [N] Schur 补 S=U_{k+1}−V_kU_k^{-1}V_k 的 Hankel 位移秩恒为 2（tools/schur_test.py, n≤16, 模 1000003），随机序列同样为 2（对照），一般事实，无信息。
- C17 [N] J-fraction 2-正则性检验 (tools/kernel_rank_jfrac.py, 模 2^61−1, k=0, n≤300)：α_n、β_n 的 2-核(深度3)秩=15=满秩，同随机序列，而 a(t) 秩 4；无 2-正则迹象。外部建议(opencode, ideas/opencode.txt)想法2 判死；想法1(16 块 Hankel 状态树) 待测；想法3(F_2 Padé 互素)预计死(C1)。
- 倍增归纳线结案 (2026-12-05)：Schur(C16)、J-fraction 2-正则(C17) 死；外部想法1 描述不足，可定义的代理（固定 n 下 k↦H_n(k) 的自动性）是平凡的（自动序列的乘积和仍自动），对 n 无信息；想法3 依赖模 2，而模 2 零点遍布(C1)。结论：未找到可用的 n 倍增归纳，D 节方向 2 暂挂起，待新想法再开。
- A13 [Lean，sorry-free，仅标准 axiom] `hankel_det_ne_zero_all_k_le16`、`hankel_det_ne_zero_all_k_le24`（Window2.lean）：**n≤24 的所有 k，H_n(k)≠0**。988 个新 PLU 证书（窗口去重），全程 22 min 构建。lakefile 加了 allowNonModules。
- 下一步 T11：用去重窗口（每阶仅 14n−14 个不同窗口）推 n≤48 / 64，生成器 tools/gen_window_range2.py。
- A14 [Lean，sorry-free，仅标准 axiom] `hankel_det_ne_zero_all_k_le48/le64`（Window3.lean）：**n≤64 的所有 k，H_n(k)≠0**，24360 个新证书，构建 ~18 min。
- 下一步 T12：n≤128（B(255)=6144 窗口去重）；T13：5·2^j、7·2^j 窗口族的循环分解形式化（Pow2 方法推广，见 C14）。
- A15 [Lean，sorry-free，仅标准 axiom] `hankel_det_ne_zero_all_k_le96`（Window4.lean）：**n≤96 的所有 k，H_n(k)≠0**，35616 新证书，构建 38 min（重试）。
- Lean BACKLOG 现状：T14 _le128（后台，约 3h）；T13（5·2^j、7·2^j 族）需要先有数学证明，C14 里只有 j≤11 的有限证据，没有定理 → 阻塞于数学（需工作站线程/新想法给出有效版 Skolem–Mahler–Lech 或直接循环分解论证）。
- 想法 2/3/4 杀伤测试 → /data/projects/math/shallit9_ideas/TESTS.md：全部死或空洞。
- A16 [Lean，sorry-free，仅标准 axiom] `hankel_det_ne_zero_all_k_le128`（Window5.lean）：**n≤128 的所有 k，H_n(k)≠0**，49952 新证书，构建 81 min，峰值 RSS 120 GiB。n≤128 已是 Lean 范围上限的合理点（再翻倍约 4× 证书与内存）。
- Lean BACKLOG 现状：证书线收口于 n≤128；5·2^j/7·2^j 的 det C 全 j 引理需要 Strassmann（Mathlib 无），若族线程给出论证再做。
