这不是编码任务，是文献与形式化陈述的核查任务。中文作答，精确。请联网逐个打开原文。

# G0：Dirichlet GRH 形式证明声称的第二读者核查

## 背景
外部有一个声称：Alpöge 与 Claude 给出了 Dirichlet L 函数广义黎曼猜想（GRH）的证明，并已在 Lean 中形式化（2026-11-20 前后发布；remark 在 alpo.ge/remark.pdf，代码库 GitHub `lsernau/grh-lean`；MIT Sutherland 有核查页，约 11-27；Waterloo 也有核查页；goldbach.tech 在 12-08 称"数学审阅仍在进行"）。以上全是另一位读者的转述，**你要独立打开原文核实，不要沿用这些说法**；与上述不符的地方照实写出。

## 要回答的问题
1. **声称本身**：原文（remark、代码库 README、核查页）到底声称了什么？是全部 Dirichlet 特征（含非本原特征、主特征 = 黎曼 ζ 的 RH）的 GRH，还是更窄的版本？有没有附加假设、公理、`sorry`、`axiom`、`native_decide`、外部预言机或未形式化的输入？
2. **谁在审**：列出所有能查到的独立核查或评论（MIT / Waterloo 页、数学家的博客或社交媒体、arXiv 评论、新闻），每条写：谁、日期、核查到哪一层（只跑了内核检验？读了数学论证？检查了陈述是否忠实？）。
3. **已知漏洞或疑点**：有没有人指出陈述不忠实（例如把 L 函数定义成了别的东西、零点区域写错、量词弱化）、证明依赖未核的 Mathlib 补丁、编译环境被改等问题？有没有撤回、更正或作者回应？
4. **Lean 陈述对齐**：找到 grh-lean 里最终定理的**原文 Lean 陈述**（照抄），与 goldbach.tech 库里用的 GRH 形式逐项比较。库里的形式（本地快照 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/00_现状整理/repo_snapshot/goldbach-proofs/lean/Conjectures/Goldbach/FrontierGrhMediumZones.lean` 第 2759 行）是：
   ```lean
   abbrev GRH := ∀ (q : ℕ) [NeZero q] (χ : DirichletCharacter ℂ q) (s : ℂ),
     0 < s.re → s.re < 1 → LFunction χ s = 0 → s.re = 1 / 2
   ```
   库里另有几个文件各自定义了 `GRH` 或 `LocalGRH`（例如 `AlpogeRouteRatiosExplicitAffineTransfer.lean` 第 175 行、`AlpogeLiLiuFixedSmoothHighZeroTail.lean` 第 527 行），请也读一下，看它们是否彼此一致。要回答：grh-lean 的定理能否**直接**（或经过一个短的、显然的 Lean 改写）推出库里的 `GRH`？两边用的是不是同一个 Mathlib 的 `LFunction`、同一个 `DirichletCharacter`？Mathlib 版本是否兼容（库用 Lean 4.36.0、Mathlib `fc4f59e5`）？公理集是否只用 propext、Classical.choice、Quot.sound？
5. **结论**：给出一句话判断，分三档之一，并说理由：
   - A：陈述忠实、内核检验已有多方独立复现、未见实质疑点（可以暂按"已形式证明"使用，但仍标注依赖）；
   - B：陈述忠实但独立复核不足或有未解决的疑点；
   - C：陈述不忠实、或有已知漏洞、或已撤回。

## 纪律
- 每条事实带来源链接和日期，并标 `[已打开]` / `[只看到摘要]` / `[二手转述]`。不要编造引用。冲突的说法两边都列。
- 可以把 grh-lean 的源文件下载到你的工作目录里**阅读**，但**不要构建或运行**任何下载的代码（不跑 lake build、不跑脚本）。
- **禁止对外动作**：不在 GitHub 或任何网站提 issue/PR、评论、点星、fork、注册、登录或联系任何人。只读。
- 不要读取 `.env`、密钥或 `.git` 目录。

## 输出
完整结果写进你工作目录的 `结果.md`；最后一条消息里也放完整结果。≤3000 字，末尾附覆盖说明。
