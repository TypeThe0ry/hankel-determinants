# 进展日志

格式：日期 · 做了什么 · 结果 · 来源或文件

- 2026-12-03 · 项目初始化 · 工具已写好并通过交叉验证；初步数据见 `data/INITIAL_RESULTS.md`；prior art 见 `prior_art.md` · 前 2000 项内所有 Hankel 行列式非零（模 1000000007）；每个小素数下都有零点；p 进赋值很小
- 2026-12-04 · 第二版：新增 `tools/padic.py`（p 进赋值快速精确计算，已与精确值比对）；整理之前讨论串的成果进 `STATUS.md`；写 Lean 陈述草稿和给 Han 的邮件 · v₂ 在 n ≈ 2^j 的周期窗口上有对称尖峰（n = 256 时达 128），其余处很小；v₃ 在 n ≤ 128 时 ≤ 12、无尖峰 · `data/padic_p2_n256_k3000.txt`、`data/padic_p3_n128_k1500.txt`

## 2026-12-04 (v2 开工)
- 解压 v2 包到 /data/projects/shallit9_v2/shallit9；STATUS.md A4–A6 按云端综合串复核更新，C10–C14 追加。
- 新增 tools/fastwall.cpp（OpenMP，模 2^61−1，Desnanot–Jacobi，零除数退回 Gauss 行列式）；与 wall.py 在 p=7,n≤30,k≤600 零点数一致(2364)。
- 后台：fastwall M61 n≤4096,k≤262144 → runs/wall_M61_n4096_k262144.txt
- 安装 elan；lean/ 下 lake 项目 + Mathlib 后台构建中（lean/build.log）。
- 未做：Lunnon frame theorem（模 p 零窗口规则）、p 进墙理论、Mahler/Padé。
- Lean: Mathlib (cache) + toolchain per Mathlib (v4.37.0-rc2) 就绪；ShallitOP9.lean 已编译，前16项 `decide` 通过（把 well-founded `letter` 改为燃料结构递归 letterF）。仅余 `shallit_op9` 的 sorry。
- 2026-12-04: day1 文件已放入 day1/（proof_pow2_family.py 等），待独立重跑 A6 第4步。
- STATUS A3 更新（131072 全量双素数，协调者转达）
- Lean: letter_double (a_{2i+b}=σ(a_i)_b) 已证，无 sorry（主定理除外）。
- fastwall n≤16384,k≤2^20 M61 完成无零；第二素数运行中。
- 后台 fastwall n≤65536,k≤2^21 两素数启动。
- exact_dj.py 实验 → STATUS B8；n≤96 全数据后台写入 data/exact_logH_n96_k4000.txt
- window_class.py → B9
- B8 修正；n≤192 精确数据、window_class n=96 后台
- a6_recheck.py 独立复核 A6 通过
- 全覆盖 n≤32768 双素数后台启动
