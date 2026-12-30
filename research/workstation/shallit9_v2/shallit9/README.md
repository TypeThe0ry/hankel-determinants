# Shallit Open Problem 9 攻关包（第二版：造工具）

## 内容

| 文件 | 用途 |
|---|---|
| `CLAUDE.md` | 给 Claude 的攻关 prompt（第二版：造工具 + Lean 地基 + 每周检查点） |
| `STATUS.md` | 现状总表：已证结论、已发现结构、已判死方向、未试方向 |
| `lean/ShallitOP9.lean` | 题目的 Lean 4 陈述草稿（尚未编译，第一周的任务之一） |
| `EMAIL_HAN.md` | 给 Hankel 行列式专家 Guo-Niu Han 的英文邮件草稿 |
| `weekly/` | 每周汇报 |
| `prior_art.md` | 所有已知相关工作、链接，以及"查过但没找到"的记录 |
| `CLAIM.md` | 怎么领 £50 奖金 |
| `data/INITIAL_RESULTS.md` | 初步计算结果（可复现） |
| `data/*.txt, *.csv` | 原始计算输出 |
| `tools/*.py` | 计算工具（只需 Python 3.9+，不依赖第三方库）；第二版新增 `padic.py` |
| `progress_log.md`、`decision_log.md` | 进展和决策日志（Claude 每次会话更新） |

## 怎么用

**Claude Code（推荐）**：把整个文件夹放到电脑上，在文件夹里启动 Claude Code。`CLAUDE.md` 会自动加载，第一句可以直接说"开始"。

**Claude 网页版或 Project**：新建一个 Project，把 `CLAUDE.md` 的内容粘贴到 Project instructions，再把其余文件上传到 Project 知识库。网页版不能直接跑 Python 工具，计算部分效果会差一些。

## 先自检

```
python3 tools/test_tools.py     # 应输出 all tests passed
python3 tools/seq.py 16         # 应输出 1 2 2 3 2 3 1 4 2 3 1 4 1 2 3 2
python3 tools/wall.py --p 1000000007 --nmax 300 --kmax 2000   # 应为 0 zeros
```
