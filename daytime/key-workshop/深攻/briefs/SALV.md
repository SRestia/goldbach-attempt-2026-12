这不是编码任务，是资料整理与数学判读任务。中文作答。不要读 `.env`、密钥、`.git`。

# 任务：抢救 neon 空返回会话里已写出的内容
背景：neon（另一家 AI）有 8 次调用空返回——它想调 python 被拦，对话停在出错的工具调用上，stdout 为空。它常在调 python 之前已经把思路写了大半。我已把 9 个相关会话的 transcript（PLANNER_RESPONSE 的 thinking/content、tool_calls 前 600 字、错误、工件 .md）汇总到：
`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/neon/抢救_空返回全部会话.md`
原始会话目录在 `~/.gemini/antigravity-cli/brain/<id>/`（`.system_generated/logs/transcript.jsonl`、`scratch/`、可能有 `implementation_plan.md`）；若汇总里字段被截断（truncated_fields），请到原始目录再看一遍是否有更完整内容（scratch 里的 .py 也看，里面的注释可能有公式）。

对应任务书（用来认出每个会话是哪一路，看开头和 tool_call 内容）：
- 白板：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/neon/N_W01_U为何存在.md`、`N_W04_守恒量正性.md`、`N_W10_自由.md`（NW04 跑了两次）；
- T3：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/briefs/T3_粗补数奇偶来源.md`（T3N 主路）、同目录 `T3N1.md`–`T3N4.md`（T3N4 已正常出字，不必抢救，但请认出它对应的会话以便排除）。

## 要做的
1. 每个会话：认出它是哪一路（给依据），列出它已写出的**实质数学内容**（具体构造、恒等式、命题、数值检验设计、预期结论），逐字摘关键公式。
2. 每路判定：A 有实质内容可直接采用（整理成该路的"抢救稿"，按入场表五项：打哪个缺口 / 奇偶性信息从哪来 / U 上哪步失效 / 阳性对照 / 首个可检验目标与失败信号，能填几项填几项，标明缺项）；B 只有零碎思路，需重跑；C 无内容。
3. 对 A 类：简评有没有落入"先标记、再对未标记取绝对值"（一律淘汰），以及与 Claude T3C（`深攻/ws/T3C/结果.md`：素数端 Vaughan → Cauchy → 中心伸缩 Möbius 对）或 T3N4 想法一（`深攻/out/T3N4_out.md`）是否同一归约。
最后给一张表：会话 id | 对应任务 | 判定 A/B/C | 一句话。
