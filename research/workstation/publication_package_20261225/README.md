# 论文发表包（2026-12-25）

五篇论文，每篇一个文件夹。**什么都还没有上传、存档或投稿。** 每一次 Zenodo 发布和每一次期刊投稿都要 TT 本人确认并亲手点最后一步。

用 Codex 帮忙填表：见 `CODEX_PROMPT.md`（粘贴其中 PROMPT START 到 PROMPT END 之间的内容）。

## 五篇论文

| # | 文件夹 | 题目 | 页数 | 证明了什么 | 首选期刊 | 备选期刊 |
|---|---|---|---|---|---|---|
| 1 | `01_base_b_digit_sums/` | Hankel determinants of the base-b sum of digits: vanishing, coranks and all shifts | 36 | 每个进制 b≥3：det[s_b(i+j)] 何时非零、秩亏公式、任意权重；每个平移 k：[s_b(i+j+k)] 何时奇异（Sobolewski–Ulas 问题 6.8 的数字和情形） | Linear Algebra and its Applications (Elsevier) | Journal of Number Theory (Elsevier) |
| 2 | `02_digit_counts/` | Hankel determinants of digit-counting sequences: a last-digit reduction and zero sets in every base | 34 | 数字计数序列的末位约化；若干 (b,a) 及数字 b−1、b−2 的精确零点集；2a≤b−5 或 2a≥b+3 时密度一消失；(4,1) 和 6、8 进制 b−3 的零点密度为零（SU 问题 6.9 的情形） | Advances in Applied Mathematics (Elsevier) | Monatshefte für Mathematik (Springer) |
| 3 | `03_zeros_roots_of_unity/` | Zeros of the binary-digit Hankel determinants of Sobolewski and Ulas | 22 | H(n,t) 的根在 2 以外是单位、2-adic 斜率 0, ½, 1；Schubr 猜想 6.2 对 t=−1±i 及 n≤256（一个 8 次因子除外）成立；单位根处零点集密度零且在任何进制都非自动（回答 Schubr Q6.1）；SU 猜想 5.7 的短证明 | Research in Number Theory (Springer) | J. Théorie des Nombres de Bordeaux |
| 4 | `04_rank_bound_shallit9/` | Linear rank bounds for the shifted Hankel matrices of Shallit's four-letter morphic word | 10 | Shallit 四字母词：n≤131072 全部非奇异；秩 ≥0.6143n，n≥2^48 时 ≥0.9748n；间隔与零行长度界。**Shallit 问题 9 本身未解决**（文中已写明） | Experimental Mathematics (T&F) | Theoretical Computer Science (Elsevier) |
| 5 | `05_seven_values/` | Zero-avoiding integer sequences with seven values | 9 | 证明 Shallit–Shallit 预告的七值零回避序列，并构造第二个七值序列；折半论证归功于 Lai–Sprang（不声称新颖） | Finite Fields and Their Applications (Elsevier) | Journal of Number Theory (Elsevier) |

期刊来源：1–3 由 Sobolewski–Ulas 线建议（1 的备选我把 Integers 换成了 J. Number Theory，因为 Integers 不接受 AI 写的文字）；4 由 Problem 9 线建议；5 是我选的。各线都说期刊网站拒绝自动读取，部分政策来自搜索摘要，**投稿前请在期刊官网再看一遍 aims & scope 和 AI 政策**。

不在包里（已被取代或不发表）：旧版 digitcount v1–v11、roots v1/v2、q61 v1、baseb_allk v1、两篇被 Schubr 抢先的二进制短文、problem9_status 状态说明、87 页 "third note"（TT 另行决定是否原样存档）。

## 每个文件夹里有什么

- `paper.pdf` 定稿 PDF
- `source/` LaTeX 源码（都已重新编译检查，无未定义引用）
- `supplement.zip` 补充材料（程序、日志、README；已检查无本机路径、无审稿报告、无"未验证"标记）
- `zenodo/ZENODO_FIELDS.md` Zenodo 表单逐项填写值；`zenodo/zenodo_metadata.json` 同样内容
- `COVER_LETTER.md` 投稿信草稿
- `AI_STATEMENT.md` AI 使用声明
- `SUBMISSION.md` 期刊、文件对应关系、该篇的待办

## TT 先要决定 / 填写的事（这些没做完，Codex 会按规则停下）

1. **论文 4、5 的 AI 声明还是占位符**，必须由 TT 本人写成真实内容（草稿在各自 `AI_STATEMENT.md`），再重新编译 PDF。
2. **论文 1、2、3 的日期行写着 "(draft)"**：TT 认可文本后删掉 "(draft)" 并重新编译。
3. 作者行 "Yutian Fu, UWCSEA Dover, Singapore" 是否正确；有无 ORCID；论文 5 里的邮箱 yutian_fu@icloud.com 是否公开。
4. Zenodo 许可证：建议 CC BY 4.0（Zenodo 默认；与上述期刊的预印本政策兼容）。
5. 资助：无；利益冲突：无（论文里已这样写，请确认）。
6. **期刊 AI 政策**：Elsevier 要求 AI 产出由作者审阅修改、不能取代作者自己的判断；Taylor & Francis 不接受未经严格修改的 AI 生成文字或代码；Integers 要求文字全部出自作者。按现在的写法（证明和文字由 Claude 产生），**投期刊前 TT 需要亲自核对证明并用自己的话改写正文**。Zenodo 和 arXiv 按现有声明可以接受。
7. 论文 1、3 的补充材料里有名为 `referee_check*` 的程序（论文 AI 声明里描述的 AI 复核写的检查程序），不是审稿报告；保留还是改名由 TT 定。
8. 论文 4：补充材料 README 如实写明一行证书（16384,179）的慢方法没有从干净目录重跑完（另一方法重跑两次确认）。接受或再跑。
9. 论文 5：给 Shallit 的邮件如果提到"一页证明"，发送前删掉（该论证属于 Lai–Sprang）。

## 建议的操作顺序

**第一步：Zenodo 存档（拿时间戳）**，每篇一个，TT 逐个确认发布：
1. 论文 3（与 Schubr 在同一方向且他还在发新稿，先存）
2. 论文 1
3. 论文 2
4. 论文 4（AI 声明写好后）
5. 论文 5（AI 声明写好后）

每次发布后把 DOI 填进该篇 `COVER_LETTER.md`。（可选：同时投 arXiv；新作者每月限 2 篇，可能需要 endorser。）

**第二步：期刊投稿，错开进行**（每篇只投一家，等结果再投下一家）。TT 完成第 6 条的核对和改写后再开始。建议先投 4 和 5（短、结构简单），再投 3、1、2。

## 为 Codex 准备的规则摘要

Codex 只填表，不点 Publish / Submit，不接受任何协议、声明或许可，不输入密码，不发邮件；遇到意外就停下问 TT。详见 `CODEX_PROMPT.md`。
